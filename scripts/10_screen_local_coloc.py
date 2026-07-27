#!/usr/bin/env python3
"""Screen frozen core pairs for shared physical loci and ABF colocalization.

This is a transparent single-causal-variant coloc.abf-style screen on common
HapMap3 SNPs. It does not substitute for LD-aware fine-mapping or SuSiE coloc.
Candidate regions are the union of genome-wide-significant physical lead
windows in either trait, fixed at +/-500 kb before results are inspected.
"""

from __future__ import annotations

import csv
import gzip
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

PAIR_MANIFEST = ROOT / "config/rg_pair_manifest.tsv"
LOCUS_DIR = ROOT / "data/processed/locus"
RESULTS = ROOT / "results"
OUT_CANDIDATES = RESULTS / "local_candidate_loci.tsv"
OUT_COLOC = RESULTS / "local_coloc_results.tsv"
OUT_SENSITIVITY = RESULTS / "local_coloc_prior_sensitivity.tsv"
OUT_SUMMARY = RESULTS / "local_coloc_summary.json"

GWS_P = 5e-8
LEAD_DISTANCE_BP = 1_000_000
HALF_WINDOW_BP = 500_000
MIN_COMMON_SNPS = 50
P1 = 1e-4
P2 = 1e-4
BASE_P12 = 1e-5
BASE_W = 0.04
P12_GRID = (1e-6, 1e-5, 5e-5)
W_GRID = (0.02, 0.04, 0.08)
FUT2_CHR = 19
FUT2_START = 48_199_228
FUT2_END = 50_209_208
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
USECOLS = [
    "CHR", "BP", "SNP", "A1", "A2", "BETA", "SE", "P", "Z", "EAF",
    "N_EFF", "N_TOTAL",
]


def read_pairs() -> list[dict[str, str]]:
    with PAIR_MANIFEST.open(encoding="utf-8", newline="") as handle:
        return [
            row
            for row in csv.DictReader(handle, delimiter="\t")
            if row["family"] == "core_global_six"
        ]


def read_locus(dataset_id: str) -> pd.DataFrame:
    path = LOCUS_DIR / f"{dataset_id}.locus.tsv.gz"
    if not path.exists() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing locus table for {dataset_id}: {path}")
    frame = pd.read_csv(
        path,
        sep="\t",
        usecols=USECOLS,
        dtype={
            "CHR": "int16",
            "BP": "int32",
            "SNP": "string",
            "A1": "string",
            "A2": "string",
            "BETA": "float64",
            "SE": "float64",
            "P": "float64",
            "Z": "float64",
            "EAF": "float64",
            "N_EFF": "float64",
            "N_TOTAL": "float64",
        },
    )
    if frame["SNP"].duplicated().any():
        raise ValueError(f"Duplicate rsIDs in locus table {dataset_id}")
    return frame


def physical_leads(frame: pd.DataFrame, trait_id: str) -> list[dict[str, object]]:
    significant = frame.loc[frame["P"] < GWS_P, ["CHR", "BP", "SNP", "P"]]
    significant = significant.sort_values("P", kind="stable")
    kept: list[dict[str, object]] = []
    by_chrom: dict[int, list[int]] = {}
    for row in significant.itertuples(index=False):
        chrom = int(row.CHR)
        bp = int(row.BP)
        if any(abs(bp - other) <= LEAD_DISTANCE_BP for other in by_chrom.get(chrom, [])):
            continue
        by_chrom.setdefault(chrom, []).append(bp)
        kept.append(
            {
                "trait_id": trait_id,
                "chrom": chrom,
                "bp": bp,
                "snp": str(row.SNP),
                "p": float(row.P),
            }
        )
    return kept


def chromosome_ranges(frame: pd.DataFrame) -> dict[int, tuple[int, int]]:
    chrom_values = frame["CHR"].to_numpy(dtype=np.int16)
    return {
        chrom: (
            int(np.searchsorted(chrom_values, chrom, side="left")),
            int(np.searchsorted(chrom_values, chrom, side="right")),
        )
        for chrom in range(1, 23)
    }


def region_slice(
    frame: pd.DataFrame,
    ranges: dict[int, tuple[int, int]],
    chrom: int,
    start: int,
    end: int,
) -> pd.DataFrame:
    chrom_start, chrom_end = ranges[chrom]
    sub = frame.iloc[chrom_start:chrom_end]
    bp_values = sub["BP"].to_numpy(dtype=np.int32)
    left = int(np.searchsorted(bp_values, start, side="left"))
    right = int(np.searchsorted(bp_values, end, side="right"))
    return sub.iloc[left:right].copy()


def merge_lead_windows(
    leads: list[dict[str, object]],
) -> list[dict[str, object]]:
    windows = sorted(
        [
            {
                "chrom": int(lead["chrom"]),
                "start": max(1, int(lead["bp"]) - HALF_WINDOW_BP),
                "end": int(lead["bp"]) + HALF_WINDOW_BP,
                "leads": [lead],
            }
            for lead in leads
        ],
        key=lambda item: (item["chrom"], item["start"], item["end"]),
    )
    merged: list[dict[str, object]] = []
    for window in windows:
        if (
            merged
            and merged[-1]["chrom"] == window["chrom"]
            and int(window["start"]) <= int(merged[-1]["end"])
        ):
            merged[-1]["end"] = max(int(merged[-1]["end"]), int(window["end"]))
            merged[-1]["leads"].extend(window["leads"])
        else:
            merged.append(window)
    return merged


def allele_orientation(
    a1_left: str, a2_left: str, a1_right: str, a2_right: str
) -> int:
    left = (a1_left, a2_left)
    right = (a1_right, a2_right)
    if left == right:
        return 1
    if left == right[::-1]:
        return -1
    complemented = (COMPLEMENT.get(a1_left, ""), COMPLEMENT.get(a2_left, ""))
    if complemented == right:
        return 1
    if complemented == right[::-1]:
        return -1
    return 0


def log_abf(beta: np.ndarray, se: np.ndarray, prior_variance: float) -> np.ndarray:
    variance = np.square(se)
    z2 = np.square(beta / se)
    return (
        0.5 * (np.log(variance) - np.log(variance + prior_variance))
        + 0.5 * z2 * prior_variance / (variance + prior_variance)
    )


def logdiffexp(log_a: float, log_b: float) -> float:
    if not math.isfinite(log_a) or log_b >= log_a:
        return -math.inf
    return log_a + math.log1p(-math.exp(log_b - log_a))


def coloc_posteriors(
    beta1: np.ndarray,
    se1: np.ndarray,
    beta2: np.ndarray,
    se2: np.ndarray,
    p12: float,
    prior_variance: float,
) -> tuple[dict[str, float], np.ndarray]:
    lbf1 = log_abf(beta1, se1, prior_variance)
    lbf2 = log_abf(beta2, se2, prior_variance)
    lsum1 = float(logsumexp(lbf1))
    lsum2 = float(logsumexp(lbf2))
    lsum12 = float(logsumexp(lbf1 + lbf2))
    log_h = np.array(
        [
            0.0,
            math.log(P1) + lsum1,
            math.log(P2) + lsum2,
            math.log(P1) + math.log(P2) + logdiffexp(lsum1 + lsum2, lsum12),
            math.log(p12) + lsum12,
        ],
        dtype=float,
    )
    log_denom = float(logsumexp(log_h))
    posterior = np.exp(log_h - log_denom)
    variant_h4 = np.exp((lbf1 + lbf2) - lsum12)
    result = {f"PP.H{index}.abf": float(value) for index, value in enumerate(posterior)}
    result["PP4_over_PP3_plus_PP4"] = (
        result["PP.H4.abf"] / (result["PP.H3.abf"] + result["PP.H4.abf"])
        if result["PP.H3.abf"] + result["PP.H4.abf"] > 0
        else math.nan
    )
    return result, variant_h4


def classify(base: dict[str, float]) -> str:
    pp4 = base["PP.H4.abf"]
    conditional = base["PP4_over_PP3_plus_PP4"]
    if pp4 >= 0.80 and conditional >= 0.80:
        return "STRONG_SINGLE_CAUSAL_COLOC_SCREEN"
    if pp4 >= 0.50 and conditional >= 0.80:
        return "SUGGESTIVE_SINGLE_CAUSAL_COLOC_SCREEN"
    return "NO_COLOC_SUPPORT"


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


pairs = read_pairs()
candidate_rows: list[dict[str, object]] = []
coloc_rows: list[dict[str, object]] = []
sensitivity_rows: list[dict[str, object]] = []

for pair in pairs:
    trait1_id = pair["trait1_id"]
    trait2_id = pair["trait2_id"]
    left = read_locus(trait1_id)
    right = read_locus(trait2_id)
    left_ranges = chromosome_ranges(left)
    right_ranges = chromosome_ranges(right)
    leads = physical_leads(left, trait1_id) + physical_leads(right, trait2_id)
    windows = merge_lead_windows(leads)

    for region_index, window in enumerate(windows, start=1):
        chrom = int(window["chrom"])
        start = int(window["start"])
        end = int(window["end"])
        region_id = f"{pair['pair_id']}__chr{chrom}_{start}_{end}"
        lead_records = list(window["leads"])
        lead_text = ";".join(
            f"{lead['trait_id']}:{lead['snp']}:{lead['bp']}:{float(lead['p']):.6g}"
            for lead in lead_records
        )
        overlaps_fut2 = chrom == FUT2_CHR and start <= FUT2_END and end >= FUT2_START
        candidate_rows.append(
            {
                "pair_id": pair["pair_id"],
                "region_id": region_id,
                "chrom": chrom,
                "start": start,
                "end": end,
                "n_physical_leads": len(lead_records),
                "lead_sources": lead_text,
                "overlaps_FUT2_plus_1Mb": overlaps_fut2,
                "candidate_rule": "union_GWS_leads_physical_1Mb_clump_then_plus_minus_500kb",
            }
        )

        lreg = region_slice(left, left_ranges, chrom, start, end)
        rreg = region_slice(right, right_ranges, chrom, start, end)
        common = lreg.merge(rreg, on="SNP", suffixes=("_1", "_2"), how="inner")
        if common.empty:
            orientation = np.array([], dtype=np.int8)
        else:
            orientation = np.fromiter(
                (
                    allele_orientation(a1l, a2l, a1r, a2r)
                    for a1l, a2l, a1r, a2r in zip(
                        common["A1_1"],
                        common["A2_1"],
                        common["A1_2"],
                        common["A2_2"],
                        strict=True,
                    )
                ),
                dtype=np.int8,
                count=len(common),
            )
        incompatible = int((orientation == 0).sum())
        common = common.loc[orientation != 0].copy()
        orientation = orientation[orientation != 0]
        if len(common) < MIN_COMMON_SNPS:
            coloc_rows.append(
                {
                    "pair_id": pair["pair_id"],
                    "region_id": region_id,
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "n_common_snps": len(common),
                    "n_incompatible_alleles": incompatible,
                    "min_p_trait1": float(lreg["P"].min()) if len(lreg) else "",
                    "min_p_trait2": float(rreg["P"].min()) if len(rreg) else "",
                    "PP.H0.abf": "",
                    "PP.H1.abf": "",
                    "PP.H2.abf": "",
                    "PP.H3.abf": "",
                    "PP.H4.abf": "",
                    "PP4_over_PP3_plus_PP4": "",
                    "top_shared_snp": "",
                    "top_shared_snp_posterior": "",
                    "top_shared_snp_bp": "",
                    "top_shared_direction_concordant": "",
                    "overlaps_FUT2_plus_1Mb": overlaps_fut2,
                    "classification": "INSUFFICIENT_COMMON_SNPS",
                    "evidence_status": "Verified_numeric",
                    "claim_status": "Technical_only",
                }
            )
            continue

        beta1 = common["BETA_1"].to_numpy(dtype=float)
        se1 = common["SE_1"].to_numpy(dtype=float)
        beta2_aligned = common["BETA_2"].to_numpy(dtype=float) * orientation
        se2 = common["SE_2"].to_numpy(dtype=float)
        base, variant_h4 = coloc_posteriors(
            beta1, se1, beta2_aligned, se2, BASE_P12, BASE_W
        )
        top_index = int(np.argmax(variant_h4))
        top = common.iloc[top_index]
        classification = classify(base)
        coloc_rows.append(
            {
                "pair_id": pair["pair_id"],
                "region_id": region_id,
                "chrom": chrom,
                "start": start,
                "end": end,
                "n_common_snps": len(common),
                "n_incompatible_alleles": incompatible,
                "min_p_trait1": float(common["P_1"].min()),
                "min_p_trait2": float(common["P_2"].min()),
                **base,
                "top_shared_snp": str(top["SNP"]),
                "top_shared_snp_posterior": float(variant_h4[top_index]),
                "top_shared_snp_bp": int(top["BP_1"]),
                "top_shared_direction_concordant": bool(
                    beta1[top_index] * beta2_aligned[top_index] > 0
                ),
                "overlaps_FUT2_plus_1Mb": overlaps_fut2,
                "classification": classification,
                "evidence_status": "Verified_numeric",
                "claim_status": (
                    "Plausible_colocalization_not_LD_aware_fine_mapping"
                    if classification != "NO_COLOC_SUPPORT"
                    else "No_support"
                ),
            }
        )

        for p12 in P12_GRID:
            for prior_variance in W_GRID:
                posterior, _ = coloc_posteriors(
                    beta1, se1, beta2_aligned, se2, p12, prior_variance
                )
                sensitivity_rows.append(
                    {
                        "pair_id": pair["pair_id"],
                        "region_id": region_id,
                        "p1": P1,
                        "p2": P2,
                        "p12": p12,
                        "prior_variance_W": prior_variance,
                        "PP.H3.abf": posterior["PP.H3.abf"],
                        "PP.H4.abf": posterior["PP.H4.abf"],
                        "PP4_over_PP3_plus_PP4": posterior[
                            "PP4_over_PP3_plus_PP4"
                        ],
                        "strong_screen": classify(posterior).startswith("STRONG"),
                    }
                )

    del left, right

candidate_fields = [
    "pair_id", "region_id", "chrom", "start", "end", "n_physical_leads",
    "lead_sources", "overlaps_FUT2_plus_1Mb", "candidate_rule",
]
coloc_fields = [
    "pair_id", "region_id", "chrom", "start", "end", "n_common_snps",
    "n_incompatible_alleles", "min_p_trait1", "min_p_trait2", "PP.H0.abf",
    "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf",
    "PP4_over_PP3_plus_PP4", "top_shared_snp",
    "top_shared_snp_posterior", "top_shared_snp_bp",
    "top_shared_direction_concordant", "overlaps_FUT2_plus_1Mb",
    "classification", "evidence_status", "claim_status",
]
sensitivity_fields = [
    "pair_id", "region_id", "p1", "p2", "p12", "prior_variance_W",
    "PP.H3.abf", "PP.H4.abf", "PP4_over_PP3_plus_PP4", "strong_screen",
]
write_tsv(OUT_CANDIDATES, candidate_rows, candidate_fields)
write_tsv(OUT_COLOC, coloc_rows, coloc_fields)
write_tsv(OUT_SENSITIVITY, sensitivity_rows, sensitivity_fields)

strong = [
    row for row in coloc_rows
    if row["classification"] == "STRONG_SINGLE_CAUSAL_COLOC_SCREEN"
]
suggestive = [
    row for row in coloc_rows
    if row["classification"] == "SUGGESTIVE_SINGLE_CAUSAL_COLOC_SCREEN"
]
strong_non_fut2 = [row for row in strong if not row["overlaps_FUT2_plus_1Mb"]]
by_pair: dict[str, dict[str, int]] = {}
for pair in pairs:
    pair_id = pair["pair_id"]
    pair_rows = [row for row in coloc_rows if row["pair_id"] == pair_id]
    by_pair[pair_id] = {
        "candidate_regions": len(pair_rows),
        "strong_screens": sum(
            row["classification"] == "STRONG_SINGLE_CAUSAL_COLOC_SCREEN"
            for row in pair_rows
        ),
        "suggestive_screens": sum(
            row["classification"]
            == "SUGGESTIVE_SINGLE_CAUSAL_COLOC_SCREEN"
            for row in pair_rows
        ),
        "strong_non_FUT2": sum(
            row["classification"] == "STRONG_SINGLE_CAUSAL_COLOC_SCREEN"
            and not row["overlaps_FUT2_plus_1Mb"]
            for row in pair_rows
        ),
    }

summary = {
    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    "method": "coloc.abf_style_single_causal_screen_on_common_HapMap3_SNPs",
    "candidate_rule": {
        "gws_p": GWS_P,
        "physical_lead_distance_bp": LEAD_DISTANCE_BP,
        "half_window_bp": HALF_WINDOW_BP,
        "union_of_traits": True,
    },
    "base_priors": {"p1": P1, "p2": P2, "p12": BASE_P12, "W": BASE_W},
    "sensitivity_grid": {"p12": P12_GRID, "W": W_GRID},
    "minimum_common_snps": MIN_COMMON_SNPS,
    "n_core_pairs": len(pairs),
    "n_candidate_regions": len(coloc_rows),
    "n_strong_single_causal_screens": len(strong),
    "n_suggestive_single_causal_screens": len(suggestive),
    "n_strong_non_FUT2": len(strong_non_fut2),
    "by_pair": by_pair,
    "claim_boundary": (
        "Numerical posteriors are reproducible. Biological colocalization is "
        "Plausible until LD-aware fine-mapping or orthogonal evidence confirms "
        "the signal; physical windows and a single causal variant are assumed."
    ),
    "hla_policy": "Extended MHC absent from the primary LDSC/HapMap3 reference.",
    "fut2_policy": "FUT2 plus/minus 1 Mb flagged and excluded from non-FUT2 counts.",
}
OUT_SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
print(json.dumps(summary, indent=2))
