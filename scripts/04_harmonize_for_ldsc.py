#!/usr/bin/env python3
"""Stream, QC, and harmonize frozen GWAS files to LDSC pre-munge tables.

Primary LDSC N is the effective case-control sample size. Total N is retained
for a prespecified sensitivity run. The h2 Z gate is evaluated on the primary
run; because N is constant within each file, using total N is expected to
rescale h2 and its SE similarly, but it is still checked explicitly.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import logging
import math
import re
import sys
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive project root")

MANIFEST = ROOT / "config/harmonization_manifest.tsv"
DOWNLOAD_MANIFEST = ROOT / "config/download_manifest.tsv"
HASH_MANIFEST = ROOT / "checksums/core_data_sha256.tsv"
REF_DIR = ROOT / "reference/eur_w_ld_chr"
OUT_DIR = ROOT / "data/processed/pre_munge"
LOCUS_DIR = ROOT / "data/processed/locus"
QC_DIR = ROOT / "data/processed/qc"
LOG_DIR = ROOT / "logs"

VALID_CODES = {10, 11, 12, 13}
VALID_BASES = {"A", "C", "G", "T"}
AMBIGUOUS = {frozenset(("A", "T")), frozenset(("C", "G"))}
CHUNK_SIZE = 500_000
REFERENCE_MAF_MIN = 0.05
SOURCE_MAF_MIN = 0.01


@dataclass(frozen=True)
class Schema:
    rsid: str
    chrom: str
    pos: str
    a1: str
    a2: str
    beta: str
    se: str
    p: str
    eaf: str | None
    info: str | None
    hm_code: str | None

    @property
    def usecols(self) -> list[str]:
        values = [
            self.rsid,
            self.chrom,
            self.pos,
            self.a1,
            self.a2,
            self.beta,
            self.se,
            self.p,
            self.eaf,
            self.info,
            self.hm_code,
        ]
        return list(dict.fromkeys(value for value in values if value))


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def file_md5(path: Path, block_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        while block := handle.read(block_size):
            digest.update(block)
    return digest.hexdigest()


def read_header(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8", errors="strict") as handle:
        return handle.readline().rstrip("\r\n").split("\t")


def choose(header: set[str], *aliases: str, optional: bool = False) -> str | None:
    for alias in aliases:
        if alias in header:
            return alias
    if optional:
        return None
    raise KeyError(f"None of the required columns are present: {aliases}")


def detect_schema(path: Path, schema_name: str) -> Schema:
    header = set(read_header(path))
    if schema_name == "gwas_catalog_legacy_h":
        schema = Schema(
            rsid="hm_rsid",
            chrom="hm_chrom",
            pos="hm_pos",
            a1="hm_effect_allele",
            a2="hm_other_allele",
            beta="hm_beta",
            se="standard_error",
            p="p_value",
            eaf=choose(
                header,
                "hm_effect_allele_frequency",
                "effect_allele_frequency",
                optional=True,
            ),
            info=choose(header, "info", "imputation_info", optional=True),
            hm_code="hm_code",
        )
    elif schema_name == "gwas_catalog_ssf_h":
        schema = Schema(
            rsid=choose(header, "rsid", "hm_rsid"),
            chrom=choose(header, "chromosome", "hm_chrom"),
            pos=choose(header, "base_pair_location", "hm_pos"),
            a1=choose(header, "effect_allele", "hm_effect_allele"),
            a2=choose(header, "other_allele", "hm_other_allele"),
            beta=choose(header, "beta", "hm_beta"),
            se=choose(header, "standard_error"),
            p=choose(header, "p_value"),
            eaf=choose(
                header,
                "effect_allele_frequency",
                "hm_effect_allele_frequency",
                optional=True,
            ),
            info=choose(header, "info", "imputation_info", optional=True),
            hm_code=choose(header, "hm_code", optional=True),
        )
    elif schema_name == "finngen_r12":
        schema = Schema(
            rsid=choose(header, "rsids", "rsid"),
            chrom=choose(header, "#chrom", "chrom", "chromosome"),
            pos=choose(header, "pos", "base_pair_location"),
            a1=choose(header, "alt", "effect_allele"),
            a2=choose(header, "ref", "other_allele"),
            beta=choose(header, "beta"),
            se=choose(header, "sebeta", "standard_error"),
            p=choose(header, "pval", "p_value"),
            eaf=choose(header, "af_alt", "effect_allele_frequency", optional=True),
            info=choose(header, "info", "INFO", optional=True),
            hm_code=None,
        )
    elif schema_name == "moksnes_mapped_hm3":
        schema = Schema(
            rsid="rsid",
            chrom="chromosome",
            pos="base_pair_location",
            a1="effect_allele",
            a2="other_allele",
            beta="beta",
            se="standard_error",
            p="p_value",
            eaf="effect_allele_frequency",
            info=None,
            hm_code=None,
        )
    else:
        raise ValueError(f"Unknown schema: {schema_name}")

    missing = [column for column in schema.usecols if column not in header]
    if missing:
        raise KeyError(f"Missing expected columns in {path}: {missing}")
    return schema


def load_reference() -> tuple[pd.DataFrame, set[str], dict]:
    frames: list[pd.DataFrame] = []
    for chrom in range(1, 23):
        path = REF_DIR / f"{chrom}.l2.ldscore.gz"
        frame = pd.read_csv(
            path,
            sep="\t",
            usecols=["CHR", "SNP", "BP", "MAF"],
            dtype={"CHR": "int16", "SNP": "string", "BP": "int32", "MAF": "float64"},
        )
        frames.append(frame)
    reference = pd.concat(frames, ignore_index=True)
    raw_count = len(reference)
    mhc_mask = (
        (reference["CHR"] == 6)
        & (reference["BP"] >= 25_000_000)
        & (reference["BP"] <= 34_000_000)
    )
    mhc_count = int(mhc_mask.sum())
    reference = reference.loc[~mhc_mask & (reference["MAF"] >= REFERENCE_MAF_MIN)].copy()
    old_chr6_path = REF_DIR / "6_old.l2.ldscore.gz"
    old_chr6_mhc_count: int | None = None
    if old_chr6_path.exists():
        old_chr6 = pd.read_csv(
            old_chr6_path,
            sep="\t",
            usecols=["CHR", "BP"],
            dtype={"CHR": "int16", "BP": "int32"},
        )
        old_chr6_mhc_count = int(
            (
                (old_chr6["CHR"] == 6)
                & (old_chr6["BP"] >= 25_000_000)
                & (old_chr6["BP"] <= 34_000_000)
            ).sum()
        )
    duplicate_mask = reference["SNP"].duplicated(keep=False)
    duplicate_count = int(duplicate_mask.sum())
    reference = reference.loc[~duplicate_mask].copy()
    snps = set(reference["SNP"].dropna().astype(str))
    audit = {
        "reference_raw_rows": raw_count,
        "reference_mhc_rows_removed": mhc_count,
        "reference_primary_chr6_mhc_preexcluded": (
            mhc_count == 0 and bool(old_chr6_mhc_count)
        ),
        "reference_6_old_mhc_rows_not_used": old_chr6_mhc_count,
        "reference_maf_min": REFERENCE_MAF_MIN,
        "reference_common_rows": len(reference),
        "reference_duplicate_rsid_rows_removed": duplicate_count,
        "reference_unique_rsid_count": len(snps),
        "reference_source": "10.5281/zenodo.8182036",
        "reference_original": "Broad/Alkes 1000G EUR LDSCORE eur_w_ld_chr",
    }
    return reference, snps, audit


def normalize_rsid(values: pd.Series, finngen: bool) -> pd.Series:
    result = values.astype("string").str.strip()
    if finngen:
        result = result.str.extract(r"(rs[0-9]+)", expand=False)
    return result


def effective_n(n_case: int, n_control: int) -> float:
    return 4.0 / ((1.0 / n_case) + (1.0 / n_control))


def safe_float_series(values: pd.Series) -> pd.Series:
    return pd.to_numeric(values, errors="coerce").astype("float64")


def write_deterministic_gzip(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as text:
                frame.to_csv(text, sep="\t", index=False, lineterminator="\n")


def load_download_provenance() -> tuple[dict[str, dict], dict[str, dict]]:
    with DOWNLOAD_MANIFEST.open(encoding="utf-8", newline="") as handle:
        downloads = {
            row["dataset_id"]: row
            for row in csv.DictReader(handle, delimiter="\t")
        }
    hashes: dict[str, dict] = {}
    if HASH_MANIFEST.exists():
        with HASH_MANIFEST.open(encoding="utf-8-sig", newline="") as handle:
            hashes = {
                row["dataset_id"]: row
                for row in csv.DictReader(handle, delimiter="\t")
            }
    return downloads, hashes


def process_dataset(
    record: dict[str, str],
    reference: pd.DataFrame,
    ref_snps: set[str],
    reference_audit: dict,
    downloads: dict[str, dict],
    hashes: dict[str, dict],
    force: bool,
) -> dict:
    dataset_id = record["dataset_id"]
    provenance_source = (ROOT / record["source_relpath"]).resolve()
    analysis_relpath = record.get("analysis_relpath", "").strip() or record["source_relpath"]
    source = (ROOT / analysis_relpath).resolve()
    for input_path in (provenance_source, source):
        if not str(input_path).lower().startswith(str(ROOT).lower() + "\\"):
            raise RuntimeError(f"Out-of-project input resolved for {dataset_id}: {input_path}")
        if not input_path.exists() or input_path.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty complete input for {dataset_id}: {input_path}")

    if dataset_id not in downloads:
        raise KeyError(f"No frozen download provenance for {dataset_id}")
    expected_md5 = downloads[dataset_id].get("expected_md5", "").strip().lower()
    if dataset_id in hashes:
        hash_row = hashes[dataset_id]
        allowed_status = "MATCH" if expected_md5 else "NO_EXPECTATION"
        if hash_row.get("md5_status") != allowed_status:
            raise RuntimeError(f"Hash manifest does not show MATCH for {dataset_id}")
        observed_md5 = hash_row["md5"].lower()
    else:
        observed_md5 = file_md5(provenance_source)
    if expected_md5 and observed_md5 != expected_md5:
        raise RuntimeError(
            f"MD5 mismatch for {dataset_id}: observed={observed_md5} expected={expected_md5}"
        )

    output = OUT_DIR / f"{dataset_id}.pre_munge.tsv.gz"
    locus_output = LOCUS_DIR / f"{dataset_id}.locus.tsv.gz"
    qc_path = QC_DIR / f"{dataset_id}.qc.json"
    if output.exists() and locus_output.exists() and qc_path.exists() and not force:
        existing = json.loads(qc_path.read_text(encoding="utf-8"))
        if existing.get("input_md5") == observed_md5:
            logging.info("SKIP_VALID_EXISTING dataset=%s output=%s", dataset_id, output)
            return existing

    schema = detect_schema(source, record["schema"])
    finngen = record["schema"] == "finngen_r12"
    n_case = int(record["n_cases"])
    n_control = int(record["n_controls"])
    n_total = int(record["n_total"])
    is_case_control = n_case > 0 and n_control > 0
    n_eff = effective_n(n_case, n_control) if is_case_control else float(n_total)

    counts = {
        "input_rows": 0,
        "after_harmonisation_code": 0,
        "after_autosomal": 0,
        "after_valid_rsid": 0,
        "after_hm3_reference": 0,
        "after_single_base_valid_alleles": 0,
        "after_nonambiguous_alleles": 0,
        "after_valid_beta_se_p": 0,
        "source_eaf_nonmissing": 0,
        "source_eaf_below_maf_0_01": 0,
        "after_source_maf_filter": 0,
        "source_info_nonmissing": 0,
        "source_info_below_0_90": 0,
        "after_source_info_filter": 0,
    }
    collected: list[pd.DataFrame] = []
    logging.info(
        "START dataset=%s bytes=%d schema=%s columns=%s",
        dataset_id,
        source.stat().st_size,
        record["schema"],
        ",".join(schema.usecols),
    )

    reader = pd.read_csv(
        source,
        sep="\t",
        usecols=schema.usecols,
        dtype="string",
        chunksize=CHUNK_SIZE,
        compression="gzip",
        na_values=["NA", "NaN", "nan", ".", ""],
        keep_default_na=True,
        low_memory=False,
    )
    for chunk_index, chunk in enumerate(reader, 1):
        counts["input_rows"] += len(chunk)

        if schema.hm_code:
            hm_code = pd.to_numeric(chunk[schema.hm_code], errors="coerce")
            chunk = chunk.loc[hm_code.isin(VALID_CODES)].copy()
        counts["after_harmonisation_code"] += len(chunk)

        chrom = pd.to_numeric(chunk[schema.chrom], errors="coerce")
        chunk = chunk.loc[chrom.between(1, 22, inclusive="both")].copy()
        counts["after_autosomal"] += len(chunk)

        rsid = normalize_rsid(chunk[schema.rsid], finngen)
        valid_rsid = rsid.str.fullmatch(r"rs[0-9]+", na=False)
        chunk = chunk.loc[valid_rsid].copy()
        rsid = rsid.loc[valid_rsid]
        counts["after_valid_rsid"] += len(chunk)

        in_ref = rsid.isin(ref_snps)
        chunk = chunk.loc[in_ref].copy()
        rsid = rsid.loc[in_ref]
        counts["after_hm3_reference"] += len(chunk)

        a1 = chunk[schema.a1].astype("string").str.upper().str.strip()
        a2 = chunk[schema.a2].astype("string").str.upper().str.strip()
        valid_alleles = (
            a1.isin(VALID_BASES)
            & a2.isin(VALID_BASES)
            & (a1 != a2)
        )
        chunk = chunk.loc[valid_alleles].copy()
        rsid = rsid.loc[valid_alleles]
        a1 = a1.loc[valid_alleles]
        a2 = a2.loc[valid_alleles]
        counts["after_single_base_valid_alleles"] += len(chunk)

        ambiguous = pd.Series(
            [frozenset((left, right)) in AMBIGUOUS for left, right in zip(a1, a2, strict=True)],
            index=chunk.index,
            dtype=bool,
        )
        chunk = chunk.loc[~ambiguous].copy()
        rsid = rsid.loc[~ambiguous]
        a1 = a1.loc[~ambiguous]
        a2 = a2.loc[~ambiguous]
        counts["after_nonambiguous_alleles"] += len(chunk)

        beta = safe_float_series(chunk[schema.beta])
        se = safe_float_series(chunk[schema.se])
        p_value = safe_float_series(chunk[schema.p])
        valid_numeric = (
            np.isfinite(beta)
            & np.isfinite(se)
            & (se > 0)
            & np.isfinite(p_value)
            & (p_value > 0)
            & (p_value <= 1)
        )
        chunk = chunk.loc[valid_numeric].copy()
        rsid = rsid.loc[valid_numeric]
        a1 = a1.loc[valid_numeric]
        a2 = a2.loc[valid_numeric]
        beta = beta.loc[valid_numeric]
        se = se.loc[valid_numeric]
        p_value = p_value.loc[valid_numeric]
        counts["after_valid_beta_se_p"] += len(chunk)

        if schema.eaf:
            eaf = safe_float_series(chunk[schema.eaf])
            nonmissing_eaf = eaf.notna() & np.isfinite(eaf)
            maf = np.minimum(eaf, 1.0 - eaf)
            below = nonmissing_eaf & (maf < SOURCE_MAF_MIN)
            invalid_frequency = nonmissing_eaf & ((eaf <= 0) | (eaf >= 1))
            keep_maf = ~(below | invalid_frequency)
            counts["source_eaf_nonmissing"] += int(nonmissing_eaf.sum())
            counts["source_eaf_below_maf_0_01"] += int((below | invalid_frequency).sum())
        else:
            keep_maf = pd.Series(True, index=chunk.index)
        chunk = chunk.loc[keep_maf].copy()
        rsid = rsid.loc[keep_maf]
        a1 = a1.loc[keep_maf]
        a2 = a2.loc[keep_maf]
        beta = beta.loc[keep_maf]
        se = se.loc[keep_maf]
        p_value = p_value.loc[keep_maf]
        if schema.eaf:
            eaf = eaf.loc[keep_maf]
        counts["after_source_maf_filter"] += len(chunk)

        if schema.info:
            info = safe_float_series(chunk[schema.info])
            nonmissing_info = info.notna() & np.isfinite(info)
            below_info = nonmissing_info & (info < 0.90)
            keep_info = ~below_info
            counts["source_info_nonmissing"] += int(nonmissing_info.sum())
            counts["source_info_below_0_90"] += int(below_info.sum())
        else:
            keep_info = pd.Series(True, index=chunk.index)
        chunk = chunk.loc[keep_info]
        rsid = rsid.loc[keep_info]
        a1 = a1.loc[keep_info]
        a2 = a2.loc[keep_info]
        beta = beta.loc[keep_info]
        se = se.loc[keep_info]
        p_value = p_value.loc[keep_info]
        if schema.eaf:
            eaf = eaf.loc[keep_info]
        counts["after_source_info_filter"] += len(chunk)

        z_score = beta / se
        valid_z = np.isfinite(z_score)
        candidate = pd.DataFrame(
            {
                "SNP": rsid.loc[valid_z].astype(str).to_numpy(),
                "A1": a1.loc[valid_z].astype(str).to_numpy(),
                "A2": a2.loc[valid_z].astype(str).to_numpy(),
                "P": p_value.loc[valid_z].astype(float).to_numpy(),
                "Z": z_score.loc[valid_z].astype(float).to_numpy(),
                "BETA": beta.loc[valid_z].astype(float).to_numpy(),
                "SE": se.loc[valid_z].astype(float).to_numpy(),
                "EAF": (
                    eaf.loc[valid_z].astype(float).to_numpy()
                    if schema.eaf
                    else np.full(int(valid_z.sum()), np.nan, dtype=float)
                ),
                "N_EFF": np.full(int(valid_z.sum()), n_eff, dtype=float),
                "N_TOTAL": np.full(int(valid_z.sum()), n_total, dtype=float),
            }
        )
        collected.append(candidate)
        if chunk_index % 10 == 0:
            logging.info(
                "PROGRESS dataset=%s chunks=%d input_rows=%d hm3_rows=%d retained_so_far=%d",
                dataset_id,
                chunk_index,
                counts["input_rows"],
                counts["after_hm3_reference"],
                sum(len(item) for item in collected),
            )

    if not collected:
        raise RuntimeError(f"No variants survived harmonization for {dataset_id}")
    combined = pd.concat(collected, ignore_index=True)
    before_duplicate_filter = len(combined)
    duplicate_mask = combined["SNP"].duplicated(keep=False)
    duplicate_rows = int(duplicate_mask.sum())
    duplicate_ids = int(combined.loc[duplicate_mask, "SNP"].nunique())
    combined = combined.loc[~duplicate_mask].copy()
    allele_duplicate_mask = combined.duplicated(subset=["SNP", "A1", "A2"], keep=False)
    if allele_duplicate_mask.any():
        raise AssertionError("Unexpected duplicate SNP/allele records after rsID duplicate removal")
    combined.sort_values("SNP", kind="stable", inplace=True)
    combined.reset_index(drop=True, inplace=True)

    chi2 = np.square(combined["Z"].to_numpy(dtype=float))
    retained = len(combined)
    output_columns = ["SNP", "A1", "A2", "P", "Z", "N_EFF", "N_TOTAL"]
    write_deterministic_gzip(combined[output_columns], output)
    output_md5 = file_md5(output)
    locus = combined.merge(
        reference[["SNP", "CHR", "BP"]],
        on="SNP",
        how="inner",
        validate="one_to_one",
    )
    locus.sort_values(["CHR", "BP", "SNP"], kind="stable", inplace=True)
    locus_columns = [
        "CHR",
        "BP",
        "SNP",
        "A1",
        "A2",
        "BETA",
        "SE",
        "P",
        "Z",
        "EAF",
        "N_EFF",
        "N_TOTAL",
    ]
    write_deterministic_gzip(locus[locus_columns], locus_output)
    locus_output_md5 = file_md5(locus_output)

    qc = {
        "dataset_id": dataset_id,
        "phenotype": record["phenotype"],
        "role": record["role"],
        "source_relpath": record["source_relpath"],
        "analysis_relpath": analysis_relpath,
        "source_schema": record["schema"],
        "source_header": read_header(source),
        "source_build": record["source_build"],
        "harmonised_build": record["harmonised_build"],
        "ancestry": record["ancestry"],
        "n_cases": n_case,
        "n_controls": n_control,
        "n_total": n_total,
        "n_eff": n_eff,
        "sample_design": "case_control" if is_case_control else "quantitative",
        "ldsc_primary_n": "N_EFF",
        "ldsc_sensitivity_n": "N_TOTAL",
        "input_bytes": provenance_source.stat().st_size,
        "analysis_input_bytes": source.stat().st_size,
        "analysis_input_sha256": hashlib.sha256(source.read_bytes()).hexdigest()
        if source.stat().st_size < 64 * 1024 * 1024
        else "",
        "input_md5": observed_md5,
        "expected_md5": expected_md5,
        "input_hash_status": "MATCH",
        "schema_columns": schema.__dict__,
        "harmonisation_valid_codes": sorted(VALID_CODES) if schema.hm_code else [],
        "ambiguous_allele_policy": "drop all A/T and C/G pairs",
        "source_maf_policy": "MAF>=0.01 when EAF supplied; missing EAF retained",
        "source_info_policy": "INFO>=0.90 when supplied; no synthetic INFO values",
        "reference_policy": "1000G EUR LDSCORE SNPs with reference MAF>=0.05; extended MHC excluded",
        "reference_audit": reference_audit,
        "counts": counts,
        "candidate_rows_before_duplicate_filter": before_duplicate_filter,
        "duplicate_rsid_rows_removed": duplicate_rows,
        "duplicate_rsid_ids_removed": duplicate_ids,
        "retained_unique_snps": retained,
        "retention_fraction_of_input": retained / counts["input_rows"],
        "mean_chi2_pre_munge": float(np.mean(chi2)),
        "median_chi2_pre_munge": float(np.median(chi2)),
        "lambda_gc_pre_munge": float(np.median(chi2) / 0.4549364231195727),
        "max_abs_z_pre_munge": float(np.max(np.abs(combined["Z"]))),
        "output_relpath": str(output.relative_to(ROOT)).replace("\\", "/"),
        "output_bytes": output.stat().st_size,
        "output_md5": output_md5,
        "locus_output_relpath": str(locus_output.relative_to(ROOT)).replace("\\", "/"),
        "locus_output_bytes": locus_output.stat().st_size,
        "locus_output_md5": locus_output_md5,
        "completed_utc": utc_now(),
    }
    qc_path.parent.mkdir(parents=True, exist_ok=True)
    qc_path.write_text(
        json.dumps(qc, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    logging.info(
        "COMPLETE dataset=%s input_rows=%d retained=%d duplicates_removed=%d output=%s",
        dataset_id,
        counts["input_rows"],
        retained,
        duplicate_rows,
        output,
    )
    return qc


def write_combined_qc(results: list[dict]) -> None:
    rows: list[dict] = []
    for qc in results:
        counts = qc["counts"]
        rows.append(
            {
                "dataset_id": qc["dataset_id"],
                "phenotype": qc["phenotype"],
                "role": qc["role"],
                "input_rows": counts["input_rows"],
                "after_harmonisation_code": counts["after_harmonisation_code"],
                "after_autosomal": counts["after_autosomal"],
                "after_valid_rsid": counts["after_valid_rsid"],
                "after_hm3_reference": counts["after_hm3_reference"],
                "after_single_base_valid_alleles": counts["after_single_base_valid_alleles"],
                "after_nonambiguous_alleles": counts["after_nonambiguous_alleles"],
                "after_valid_beta_se_p": counts["after_valid_beta_se_p"],
                "source_eaf_nonmissing": counts["source_eaf_nonmissing"],
                "source_eaf_below_maf_0_01": counts["source_eaf_below_maf_0_01"],
                "source_info_nonmissing": counts["source_info_nonmissing"],
                "source_info_below_0_90": counts["source_info_below_0_90"],
                "duplicate_rsid_rows_removed": qc["duplicate_rsid_rows_removed"],
                "retained_unique_snps": qc["retained_unique_snps"],
                "retention_fraction_of_input": qc["retention_fraction_of_input"],
                "mean_chi2_pre_munge": qc["mean_chi2_pre_munge"],
                "lambda_gc_pre_munge": qc["lambda_gc_pre_munge"],
                "n_cases": qc["n_cases"],
                "n_controls": qc["n_controls"],
                "n_total": qc["n_total"],
                "n_eff": qc["n_eff"],
                "source_eaf_available": qc["schema_columns"]["eaf"] is not None,
                "source_info_available": qc["schema_columns"]["info"] is not None,
                "input_md5": qc["input_md5"],
                "output_md5": qc["output_md5"],
                "output_relpath": qc["output_relpath"],
                "locus_output_md5": qc.get("locus_output_md5", ""),
                "locus_output_relpath": qc.get("locus_output_relpath", ""),
                "completed_utc": qc["completed_utc"],
            }
        )
    frame = pd.DataFrame(rows).sort_values("dataset_id")
    target = ROOT / "data/processed/qc_counts.tsv"
    target.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(target, sep="\t", index=False, lineterminator="\n")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--dataset",
        action="append",
        help="Dataset ID to process; repeatable. Omit to process all manifest rows.",
    )
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    LOG_DIR.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    log_path = LOG_DIR / f"04_harmonize_for_ldsc_{stamp}.log"
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)sZ\t%(levelname)s\t%(message)s",
        handlers=[
            logging.FileHandler(log_path, encoding="utf-8"),
            logging.StreamHandler(sys.stdout),
        ],
    )
    logging.Formatter.converter = __import__("time").gmtime

    with MANIFEST.open(encoding="utf-8", newline="") as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))
    selected = set(args.dataset or [])
    if selected:
        known = {record["dataset_id"] for record in records}
        unknown = selected - known
        if unknown:
            raise KeyError(f"Unknown dataset IDs: {sorted(unknown)}")
        records = [record for record in records if record["dataset_id"] in selected]

    reference, ref_snps, reference_audit = load_reference()
    logging.info("REFERENCE %s", json.dumps(reference_audit, sort_keys=True))
    downloads, hashes = load_download_provenance()
    results: list[dict] = []
    for record in records:
        results.append(
            process_dataset(
                record,
                reference,
                ref_snps,
                reference_audit,
                downloads,
                hashes,
                args.force,
            )
        )
        write_combined_qc(results)

    all_qc: list[dict] = []
    for path in sorted(QC_DIR.glob("*.qc.json")):
        qc_record = json.loads(path.read_text(encoding="utf-8"))
        if "phenotype" not in qc_record or "counts" not in qc_record:
            logging.info("SKIP_NON_HARMONIZATION_QC path=%s", path)
            continue
        all_qc.append(qc_record)
    if all_qc:
        write_combined_qc(all_qc)
    logging.info("ALL_COMPLETE datasets=%d combined_qc=%s", len(results), ROOT / "data/processed/qc_counts.tsv")
    print(f"HARMONIZATION_COMPLETE datasets={len(results)} log={log_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
