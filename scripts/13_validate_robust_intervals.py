#!/usr/bin/env python3
"""Validate the four strict core intervals across prespecified outcomes.

No new loci are discovered here. The interval registry is frozen from the
strict core screen before CRSsNP, source-specific, UKB, or asthma results are
examined.
"""

from __future__ import annotations

import csv
import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive project root")

RESULTS = ROOT / "results"
LOCUS_DIR = ROOT / "data/processed/locus"
CORE = RESULTS / "local_coloc_results.tsv"
SENSITIVITY = RESULTS / "local_coloc_prior_sensitivity.tsv"
OUT_REGISTRY = RESULTS / "robust_interval_registry.tsv"
OUT_VALIDATION = RESULTS / "robust_interval_validation.tsv"
OUT_TOP_VARIANTS = RESULTS / "robust_top_variant_validation.tsv"
OUT_SUMMARY = RESULTS / "robust_interval_validation_summary.json"

P1 = 1e-4
P2 = 1e-4
P12 = 1e-5
W = 0.04
MIN_COMMON_SNPS = 50
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
USECOLS = ["CHR", "BP", "SNP", "A1", "A2", "BETA", "SE", "P"]
EXPOSURES = ("IBD_GCST004131", "CD_GCST004132", "UC_GCST004133")
OUTCOMES = (
    {
        "dataset_id": "CRS_FINNGEN_R12_J10_CHRONSINUSITIS",
        "label": "broad_CRS_FinnGen",
        "role": "core",
        "overlap": "FinnGen; overlaps FinnGen nasal-polyp source",
    },
    {
        "dataset_id": "CRSWNP_META_GCST90652531",
        "label": "CRSwNP_meta",
        "role": "core",
        "overlap": "FinnGen R9 plus UKB; overlaps validation outcomes",
    },
    {
        "dataset_id": "CRSSNP_META_GCST90652532",
        "label": "CRSsNP_meta",
        "role": "subtype_validation",
        "overlap": "FinnGen R9 plus UKB; shares controls/cohorts with CRSwNP",
    },
    {
        "dataset_id": "CRSWNP_FINNGEN_R12_J10_NASALPOLYP",
        "label": "nasal_polyp_FinnGen",
        "role": "source_direction_validation",
        "overlap": "FinnGen source; not independent of CRSwNP meta",
    },
    {
        "dataset_id": "CRS_UKB_GCST90018823",
        "label": "broad_CRS_UKB",
        "role": "source_direction_validation",
        "overlap": "UKB; overlaps sinonasal meta-analysis",
    },
    {
        "dataset_id": "ASTHMA_META_GCST90652530",
        "label": "asthma_meta",
        "role": "atopy_comparator",
        "overlap": "Same FinnGen R9 plus UKB cohorts and shared controls",
    },
)


def read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


def true_mask(series: pd.Series) -> pd.Series:
    """Parse bool-like TSV values without treating the string 'False' as true."""
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)
    return series.astype("string").str.strip().str.lower().eq("true")


def strict_core_rows() -> pd.DataFrame:
    core = read_tsv(CORE)
    sensitivity = read_tsv(SENSITIVITY)
    grid = (
        sensitivity.groupby(["pair_id", "region_id"], as_index=False)
        .agg(
            grid_strong=("strong_screen", "sum"),
            grid_total=("strong_screen", "size"),
            min_grid_pp4=("PP.H4.abf", "min"),
            min_grid_conditional=("PP4_over_PP3_plus_PP4", "min"),
        )
    )
    merged = core.merge(grid, on=["pair_id", "region_id"], how="left")
    return merged.loc[
        merged["classification"].eq("STRONG_SINGLE_CAUSAL_COLOC_SCREEN")
        & merged["grid_strong"].eq(9)
        & merged["grid_total"].eq(9)
        & (merged["min_p_trait1"] < 1e-5)
        & (merged["min_p_trait2"] < 1e-5)
        & true_mask(merged["top_shared_direction_concordant"])
        & ~true_mask(merged["overlaps_FUT2_plus_1Mb"])
    ].copy()


def merge_registry(rows: pd.DataFrame) -> list[dict[str, object]]:
    raw = sorted(
        [
            {
                "chrom": int(row["chrom"]),
                "start": int(row["start"]),
                "end": int(row["end"]),
                "supports": [row],
            }
            for row in rows.to_dict("records")
        ],
        key=lambda item: (item["chrom"], item["start"], item["end"]),
    )
    merged: list[dict[str, object]] = []
    for interval in raw:
        if (
            merged
            and merged[-1]["chrom"] == interval["chrom"]
            and interval["start"] <= merged[-1]["end"]
        ):
            merged[-1]["end"] = max(int(merged[-1]["end"]), int(interval["end"]))
            merged[-1]["supports"].extend(interval["supports"])
        else:
            merged.append(interval)
    for index, interval in enumerate(merged, start=1):
        interval["interval_id"] = (
            f"L{index}_chr{interval['chrom']}_{interval['start']}_{interval['end']}"
        )
    return merged


def write_registry(intervals: list[dict[str, object]]) -> None:
    rows: list[dict[str, object]] = []
    for interval in intervals:
        supports = list(interval["supports"])
        support_pairs = sorted({str(row["pair_id"]) for row in supports})
        top_record = max(
            (
                {
                    "pair_id": str(row["pair_id"]),
                    "pp4": float(row["PP.H4.abf"]),
                    "snp": str(row["top_shared_snp"]),
                    "bp": int(row["top_shared_snp_bp"]),
                }
                for row in supports
            ),
            key=lambda item: item["pp4"],
        )
        rows.append(
            {
                "interval_id": interval["interval_id"],
                "chrom": interval["chrom"],
                "start": interval["start"],
                "end": interval["end"],
                "n_supporting_pair_regions": len(supports),
                "supporting_core_pairs": ";".join(support_pairs),
                "core_top_snp": top_record["snp"],
                "core_top_snp_bp": top_record["bp"],
                "maximum_core_PP4": top_record["pp4"],
                "freeze_rule": (
                    "all9_prior_strong; both_traits_P_lt_1e-5; "
                    "direction_concordant; non_FUT2; overlapping_windows_merged"
                ),
            }
        )
    with OUT_REGISTRY.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def interval_mask(
    chunk: pd.DataFrame, intervals: list[dict[str, object]]
) -> pd.Series:
    keep = pd.Series(False, index=chunk.index)
    for interval in intervals:
        keep |= (
            chunk["CHR"].eq(int(interval["chrom"]))
            & chunk["BP"].between(
                int(interval["start"]), int(interval["end"]), inclusive="both"
            )
        )
    return keep


def read_interval_subset(
    dataset_id: str, intervals: list[dict[str, object]]
) -> pd.DataFrame | None:
    path = LOCUS_DIR / f"{dataset_id}.locus.tsv.gz"
    if not path.exists() or path.stat().st_size == 0:
        return None
    retained: list[pd.DataFrame] = []
    for chunk in pd.read_csv(
        path,
        sep="\t",
        usecols=USECOLS,
        chunksize=250_000,
        dtype={
            "CHR": "int16",
            "BP": "int32",
            "SNP": "string",
            "A1": "string",
            "A2": "string",
            "BETA": "float64",
            "SE": "float64",
            "P": "float64",
        },
    ):
        selected = chunk.loc[interval_mask(chunk, intervals)]
        if len(selected):
            retained.append(selected)
    if not retained:
        return pd.DataFrame(columns=USECOLS)
    return pd.concat(retained, ignore_index=True)


def allele_orientation(common: pd.DataFrame) -> np.ndarray:
    output = np.zeros(len(common), dtype=np.int8)
    a1l = common["A1_1"].to_numpy(dtype=str)
    a2l = common["A2_1"].to_numpy(dtype=str)
    a1r = common["A1_2"].to_numpy(dtype=str)
    a2r = common["A2_2"].to_numpy(dtype=str)
    same = (a1l == a1r) & (a2l == a2r)
    swapped = (a1l == a2r) & (a2l == a1r)
    comp_a1 = np.array([COMPLEMENT.get(value, "") for value in a1l])
    comp_a2 = np.array([COMPLEMENT.get(value, "") for value in a2l])
    comp_same = (comp_a1 == a1r) & (comp_a2 == a2r)
    comp_swapped = (comp_a1 == a2r) & (comp_a2 == a1r)
    output[same | comp_same] = 1
    output[swapped | comp_swapped] = -1
    return output


def log_abf(beta: np.ndarray, se: np.ndarray) -> np.ndarray:
    variance = np.square(se)
    z2 = np.square(beta / se)
    return (
        0.5 * (np.log(variance) - np.log(variance + W))
        + 0.5 * z2 * W / (variance + W)
    )


def logdiffexp(log_a: float, log_b: float) -> float:
    if log_b >= log_a:
        return -math.inf
    return log_a + math.log1p(-math.exp(log_b - log_a))


def coloc(
    beta1: np.ndarray, se1: np.ndarray, beta2: np.ndarray, se2: np.ndarray
) -> tuple[dict[str, float], np.ndarray]:
    lbf1 = log_abf(beta1, se1)
    lbf2 = log_abf(beta2, se2)
    s1 = float(logsumexp(lbf1))
    s2 = float(logsumexp(lbf2))
    s12 = float(logsumexp(lbf1 + lbf2))
    log_h = np.array(
        [
            0.0,
            math.log(P1) + s1,
            math.log(P2) + s2,
            math.log(P1) + math.log(P2) + logdiffexp(s1 + s2, s12),
            math.log(P12) + s12,
        ]
    )
    posterior = np.exp(log_h - logsumexp(log_h))
    variant = np.exp((lbf1 + lbf2) - s12)
    result = {f"PP.H{i}.abf": float(posterior[i]) for i in range(5)}
    result["PP4_over_PP3_plus_PP4"] = float(
        posterior[4] / (posterior[3] + posterior[4])
    )
    return result, variant


def classify(posterior: dict[str, float]) -> str:
    if (
        posterior["PP.H4.abf"] >= 0.8
        and posterior["PP4_over_PP3_plus_PP4"] >= 0.8
    ):
        return "STRONG"
    if (
        posterior["PP.H4.abf"] >= 0.5
        and posterior["PP4_over_PP3_plus_PP4"] >= 0.8
    ):
        return "SUGGESTIVE"
    return "NO_SUPPORT"


strict = strict_core_rows()
intervals = merge_registry(strict)
write_registry(intervals)

subsets: dict[str, pd.DataFrame | None] = {}
for dataset_id in EXPOSURES:
    subsets[dataset_id] = read_interval_subset(dataset_id, intervals)
for outcome in OUTCOMES:
    subsets[outcome["dataset_id"]] = read_interval_subset(
        outcome["dataset_id"], intervals
    )

validation_rows: list[dict[str, object]] = []
top_rows: list[dict[str, object]] = []
registry_frame = pd.read_csv(OUT_REGISTRY, sep="\t")

for exposure_id in EXPOSURES:
    left_all = subsets[exposure_id]
    if left_all is None:
        raise FileNotFoundError(f"Missing frozen exposure locus table: {exposure_id}")
    for outcome in OUTCOMES:
        outcome_id = str(outcome["dataset_id"])
        right_all = subsets[outcome_id]
        for interval in intervals:
            interval_id = str(interval["interval_id"])
            chrom = int(interval["chrom"])
            start = int(interval["start"])
            end = int(interval["end"])
            if right_all is None:
                validation_rows.append(
                    {
                        "interval_id": interval_id,
                        "exposure_id": exposure_id,
                        "outcome_id": outcome_id,
                        "outcome_label": outcome["label"],
                        "outcome_role": outcome["role"],
                        "availability": "MISSING_OR_PENDING_LOCUS_TABLE",
                        "n_common_snps": "",
                        "min_p_exposure": "",
                        "min_p_outcome": "",
                        "PP.H3.abf": "",
                        "PP.H4.abf": "",
                        "PP4_over_PP3_plus_PP4": "",
                        "top_shared_snp": "",
                        "top_shared_snp_posterior": "",
                        "direction_concordant": "",
                        "classification": "PENDING",
                        "overlap_note": outcome["overlap"],
                    }
                )
                continue
            left = left_all.loc[
                left_all["CHR"].eq(chrom)
                & left_all["BP"].between(start, end, inclusive="both")
            ]
            right = right_all.loc[
                right_all["CHR"].eq(chrom)
                & right_all["BP"].between(start, end, inclusive="both")
            ]
            common = left.merge(right, on="SNP", suffixes=("_1", "_2"))
            orientation = allele_orientation(common)
            common = common.loc[orientation != 0].copy()
            orientation = orientation[orientation != 0]
            if len(common) < MIN_COMMON_SNPS:
                validation_rows.append(
                    {
                        "interval_id": interval_id,
                        "exposure_id": exposure_id,
                        "outcome_id": outcome_id,
                        "outcome_label": outcome["label"],
                        "outcome_role": outcome["role"],
                        "availability": "READY",
                        "n_common_snps": len(common),
                        "min_p_exposure": left["P"].min() if len(left) else "",
                        "min_p_outcome": right["P"].min() if len(right) else "",
                        "PP.H3.abf": "",
                        "PP.H4.abf": "",
                        "PP4_over_PP3_plus_PP4": "",
                        "top_shared_snp": "",
                        "top_shared_snp_posterior": "",
                        "direction_concordant": "",
                        "classification": "INSUFFICIENT_COMMON_SNPS",
                        "overlap_note": outcome["overlap"],
                    }
                )
                continue
            beta1 = common["BETA_1"].to_numpy(float)
            beta2 = common["BETA_2"].to_numpy(float) * orientation
            posterior, variant = coloc(
                beta1,
                common["SE_1"].to_numpy(float),
                beta2,
                common["SE_2"].to_numpy(float),
            )
            top_index = int(np.argmax(variant))
            top = common.iloc[top_index]
            validation_rows.append(
                {
                    "interval_id": interval_id,
                    "exposure_id": exposure_id,
                    "outcome_id": outcome_id,
                    "outcome_label": outcome["label"],
                    "outcome_role": outcome["role"],
                    "availability": "READY",
                    "n_common_snps": len(common),
                    "min_p_exposure": float(common["P_1"].min()),
                    "min_p_outcome": float(common["P_2"].min()),
                    "PP.H3.abf": posterior["PP.H3.abf"],
                    "PP.H4.abf": posterior["PP.H4.abf"],
                    "PP4_over_PP3_plus_PP4": posterior[
                        "PP4_over_PP3_plus_PP4"
                    ],
                    "top_shared_snp": str(top["SNP"]),
                    "top_shared_snp_posterior": float(variant[top_index]),
                    "direction_concordant": bool(
                        beta1[top_index] * beta2[top_index] > 0
                    ),
                    "classification": classify(posterior),
                    "overlap_note": outcome["overlap"],
                }
            )

            registry_record = registry_frame.loc[
                registry_frame["interval_id"].eq(interval_id)
            ].iloc[0]
            core_top_snp = str(registry_record["core_top_snp"])
            core_match = common.loc[common["SNP"].eq(core_top_snp)]
            if len(core_match):
                row = core_match.iloc[0]
                idx = int(common.index.get_loc(core_match.index[0]))
                top_rows.append(
                    {
                        "interval_id": interval_id,
                        "core_top_snp": core_top_snp,
                        "exposure_id": exposure_id,
                        "outcome_id": outcome_id,
                        "outcome_label": outcome["label"],
                        "exposure_A1": row["A1_1"],
                        "exposure_A2": row["A2_1"],
                        "exposure_beta": row["BETA_1"],
                        "exposure_se": row["SE_1"],
                        "exposure_p": row["P_1"],
                        "outcome_beta_aligned": row["BETA_2"] * orientation[idx],
                        "outcome_se": row["SE_2"],
                        "outcome_p": row["P_2"],
                        "direction_concordant": bool(
                            row["BETA_1"] * row["BETA_2"] * orientation[idx] > 0
                        ),
                    }
                )

validation_fields = list(validation_rows[0])
with OUT_VALIDATION.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=validation_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(validation_rows)

top_fields = list(top_rows[0]) if top_rows else [
    "interval_id", "core_top_snp", "exposure_id", "outcome_id",
    "outcome_label", "exposure_A1", "exposure_A2", "exposure_beta",
    "exposure_se", "exposure_p", "outcome_beta_aligned", "outcome_se",
    "outcome_p", "direction_concordant",
]
with OUT_TOP_VARIANTS.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=top_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(top_rows)

ready = [row for row in validation_rows if row["availability"] == "READY"]
summary = {
    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    "n_frozen_intervals": len(intervals),
    "n_exposures": len(EXPOSURES),
    "n_outcomes_declared": len(OUTCOMES),
    "n_ready_tests": len(ready),
    "n_pending_tests": len(validation_rows) - len(ready),
    "strong_by_outcome": {
        str(outcome["label"]): sum(
            row["outcome_label"] == outcome["label"]
            and row["classification"] == "STRONG"
            for row in ready
        )
        for outcome in OUTCOMES
    },
    "interpretation": (
        "All tests reuse the four intervals frozen from the strict core screen. "
        "FinnGen and UKB source results are overlapping direction/heterogeneity "
        "checks, not independent replication."
    ),
}
OUT_SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
print(json.dumps(summary, indent=2))
