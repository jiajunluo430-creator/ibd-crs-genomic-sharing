#!/usr/bin/env python3
"""Evaluate asthma sharing inside the four frozen IBD-sinonasal intervals.

The intervals are never rediscovered here. Pairwise single-causal coloc is
used as a specificity context test, not as proof of conditional independence.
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

REGISTRY = ROOT / "results/robust_interval_registry.tsv"
LOCUS_DIR = ROOT / "data/processed/locus"
OUT = ROOT / "results/atopy_locus_specificity.tsv"
SUMMARY = ROOT / "results/atopy_locus_specificity_summary.json"
ASTHMA = "ASTHMA_META_GCST90652530"
SINONASAL = (
    ("CRS_FINNGEN_R12_J10_CHRONSINUSITIS", "broad_CRS_FinnGen"),
    ("CRSWNP_META_GCST90652531", "CRSwNP_meta"),
    ("CRSSNP_META_GCST90652532", "CRSsNP_meta"),
    ("CRSWNP_FINNGEN_R12_J10_NASALPOLYP", "nasal_polyp_FinnGen"),
)
USECOLS = ["CHR", "BP", "SNP", "A1", "A2", "BETA", "SE", "P"]
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
P1 = 1e-4
P2 = 1e-4
P12 = 1e-5
W = 0.04
MIN_COMMON_SNPS = 50


def read_subsets(dataset_id: str, intervals: pd.DataFrame) -> pd.DataFrame:
    path = LOCUS_DIR / f"{dataset_id}.locus.tsv.gz"
    if not path.exists() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing locus table: {path}")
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
        keep = pd.Series(False, index=chunk.index)
        for interval in intervals.itertuples(index=False):
            keep |= chunk["CHR"].eq(int(interval.chrom)) & chunk["BP"].between(
                int(interval.start), int(interval.end), inclusive="both"
            )
        selected = chunk.loc[keep]
        if len(selected):
            retained.append(selected)
    if not retained:
        return pd.DataFrame(columns=USECOLS)
    return pd.concat(retained, ignore_index=True)


def orientations(frame: pd.DataFrame) -> np.ndarray:
    output = np.zeros(len(frame), dtype=np.int8)
    a1l = frame["A1_1"].to_numpy(dtype=str)
    a2l = frame["A2_1"].to_numpy(dtype=str)
    a1r = frame["A1_2"].to_numpy(dtype=str)
    a2r = frame["A2_2"].to_numpy(dtype=str)
    same = (a1l == a1r) & (a2l == a2r)
    swapped = (a1l == a2r) & (a2l == a1r)
    comp1 = np.array([COMPLEMENT.get(value, "") for value in a1l])
    comp2 = np.array([COMPLEMENT.get(value, "") for value in a2l])
    output[same | ((comp1 == a1r) & (comp2 == a2r))] = 1
    output[swapped | ((comp1 == a2r) & (comp2 == a1r))] = -1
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
) -> tuple[np.ndarray, np.ndarray]:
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
    return posterior, variant


def classification(pp4: float, conditional: float) -> str:
    if pp4 >= 0.8 and conditional >= 0.8:
        return "STRONG_ATOPY_SHARING"
    if pp4 >= 0.5 and conditional >= 0.8:
        return "SUGGESTIVE_ATOPY_SHARING"
    return "NO_SINGLE_CAUSAL_ATOPY_SUPPORT"


intervals = pd.read_csv(REGISTRY, sep="\t")
asthma = read_subsets(ASTHMA, intervals)
sinonasal = {
    dataset_id: read_subsets(dataset_id, intervals)
    for dataset_id, _ in SINONASAL
}

rows: list[dict[str, object]] = []
for interval in intervals.itertuples(index=False):
    chrom = int(interval.chrom)
    start = int(interval.start)
    end = int(interval.end)
    asthma_interval = asthma.loc[
        asthma["CHR"].eq(chrom)
        & asthma["BP"].between(start, end, inclusive="both")
    ]
    for dataset_id, label in SINONASAL:
        source_interval = sinonasal[dataset_id].loc[
            sinonasal[dataset_id]["CHR"].eq(chrom)
            & sinonasal[dataset_id]["BP"].between(start, end, inclusive="both")
        ]
        common = source_interval.merge(
            asthma_interval, on="SNP", suffixes=("_1", "_2")
        )
        orientation = orientations(common)
        common = common.loc[orientation != 0].copy()
        orientation = orientation[orientation != 0]
        base = {
            "interval_id": interval.interval_id,
            "sinonasal_id": dataset_id,
            "sinonasal_label": label,
            "asthma_id": ASTHMA,
            "n_common_snps": len(common),
            "min_p_sinonasal": (
                float(common["P_1"].min()) if len(common) else ""
            ),
            "min_p_asthma": float(common["P_2"].min()) if len(common) else "",
        }
        if len(common) < MIN_COMMON_SNPS:
            rows.append(
                {
                    **base,
                    "PP.H3.abf": "",
                    "PP.H4.abf": "",
                    "PP4_over_PP3_plus_PP4": "",
                    "top_shared_snp": "",
                    "top_shared_snp_posterior": "",
                    "direction_concordant": "",
                    "classification": "INSUFFICIENT_COMMON_SNPS",
                    "claim_boundary": (
                        "No atopy-specificity inference from insufficient data."
                    ),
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
        pp4 = float(posterior[4])
        conditional = float(posterior[4] / (posterior[3] + posterior[4]))
        top_index = int(np.argmax(variant))
        top = common.iloc[top_index]
        label_class = classification(pp4, conditional)
        rows.append(
            {
                **base,
                "PP.H3.abf": float(posterior[3]),
                "PP.H4.abf": pp4,
                "PP4_over_PP3_plus_PP4": conditional,
                "top_shared_snp": str(top["SNP"]),
                "top_shared_snp_posterior": float(variant[top_index]),
                "direction_concordant": bool(
                    beta1[top_index] * beta2[top_index] > 0
                ),
                "classification": label_class,
                "claim_boundary": (
                    "Strong sharing is compatible with a general asthma/atopy "
                    "component; absent pairwise sharing does not establish "
                    "conditional independence."
                    if label_class == "STRONG_ATOPY_SHARING"
                    else "Pairwise context only; not a formal conditional GWAS."
                ),
            }
        )

with OUT.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

summary = {
    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    "n_frozen_intervals": len(intervals),
    "n_tests": len(rows),
    "strong_atopy_sharing_by_sinonasal": {
        label: sum(
            row["sinonasal_label"] == label
            and row["classification"] == "STRONG_ATOPY_SHARING"
            for row in rows
        )
        for _, label in SINONASAL
    },
    "method": (
        "Pairwise single-causal ABF coloc in intervals frozen before asthma "
        "inspection; same priors as the core screen."
    ),
    "claim_boundary": (
        "This is an asthma specificity context analysis, not a formal "
        "conditional GWAS and not proof of atopy independence."
    ),
}
SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
print(json.dumps(summary, indent=2))
