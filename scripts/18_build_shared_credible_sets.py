#!/usr/bin/env python3
"""Build single-signal Wakefield-ABF credible sets for strict core intervals.

These credible sets localize association probability within each tested
window. They are not LD-aware multi-signal fine-mapping and are labelled
accordingly.
"""

from __future__ import annotations

import csv
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive project root")

CORE = ROOT / "results/local_coloc_results.tsv"
SENSITIVITY = ROOT / "results/local_coloc_prior_sensitivity.tsv"
PAIR_MANIFEST = ROOT / "config/rg_pair_manifest.tsv"
LOCUS_DIR = ROOT / "data/processed/locus"
OUT = ROOT / "results/approximate_shared_credible_sets.tsv"
SUMMARY = ROOT / "results/approximate_shared_credible_sets_summary.json"
W = 0.04
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
USECOLS = ["CHR", "BP", "SNP", "A1", "A2", "BETA", "SE", "P"]


def true_mask(series: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)
    return series.astype("string").str.strip().str.lower().eq("true")


def strict_rows() -> pd.DataFrame:
    core = pd.read_csv(CORE, sep="\t")
    sensitivity = pd.read_csv(SENSITIVITY, sep="\t")
    grid = (
        sensitivity.groupby(["pair_id", "region_id"], as_index=False)
        .agg(grid_strong=("strong_screen", "sum"), grid_total=("strong_screen", "size"))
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


def read_window(dataset_id: str, chrom: int, start: int, end: int) -> pd.DataFrame:
    path = LOCUS_DIR / f"{dataset_id}.locus.tsv.gz"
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
        selected = chunk.loc[
            chunk["CHR"].eq(chrom)
            & chunk["BP"].between(start, end, inclusive="both")
        ]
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


def posterior(log_values: np.ndarray) -> np.ndarray:
    return np.exp(log_values - logsumexp(log_values))


def credible_flags(probability: np.ndarray, threshold: float = 0.95) -> tuple[np.ndarray, np.ndarray]:
    order = np.argsort(-probability)
    cumulative = np.cumsum(probability[order])
    n_include = int(np.searchsorted(cumulative, threshold, side="left")) + 1
    flags = np.zeros(len(probability), dtype=bool)
    flags[order[:n_include]] = True
    ranks = np.empty(len(probability), dtype=int)
    ranks[order] = np.arange(1, len(probability) + 1)
    return flags, ranks


with PAIR_MANIFEST.open("r", encoding="utf-8", newline="") as handle:
    pair_map = {
        row["pair_id"]: row for row in csv.DictReader(handle, delimiter="\t")
    }

output_rows: list[dict[str, object]] = []
set_summaries: list[dict[str, object]] = []
for record in strict_rows().to_dict("records"):
    pair = pair_map[str(record["pair_id"])]
    chrom = int(record["chrom"])
    start = int(record["start"])
    end = int(record["end"])
    left = read_window(pair["trait1_id"], chrom, start, end)
    right = read_window(pair["trait2_id"], chrom, start, end)
    common = left.merge(right, on="SNP", suffixes=("_1", "_2"))
    orientation = orientations(common)
    common = common.loc[orientation != 0].copy()
    orientation = orientation[orientation != 0]
    beta1 = common["BETA_1"].to_numpy(float)
    beta2 = common["BETA_2"].to_numpy(float) * orientation
    p1 = posterior(log_abf(beta1, common["SE_1"].to_numpy(float)))
    p2 = posterior(log_abf(beta2, common["SE_2"].to_numpy(float)))
    shared = posterior(
        log_abf(beta1, common["SE_1"].to_numpy(float))
        + log_abf(beta2, common["SE_2"].to_numpy(float))
    )
    in1, rank1 = credible_flags(p1)
    in2, rank2 = credible_flags(p2)
    in_shared, rank_shared = credible_flags(shared)
    set_summaries.append(
        {
            "pair_id": record["pair_id"],
            "region_id": record["region_id"],
            "trait1_cs95_size": int(in1.sum()),
            "trait2_cs95_size": int(in2.sum()),
            "shared_cs95_size": int(in_shared.sum()),
            "shared_top_snp": str(common.iloc[int(np.argmax(shared))]["SNP"]),
            "shared_top_posterior": float(shared.max()),
        }
    )
    for index, row in common.reset_index(drop=True).iterrows():
        if not (in1[index] or in2[index] or in_shared[index]):
            continue
        output_rows.append(
            {
                "pair_id": record["pair_id"],
                "region_id": record["region_id"],
                "trait1_id": pair["trait1_id"],
                "trait2_id": pair["trait2_id"],
                "chrom": chrom,
                "start": start,
                "end": end,
                "snp": row["SNP"],
                "bp": int(row["BP_1"]),
                "a1_trait1": row["A1_1"],
                "a2_trait1": row["A2_1"],
                "beta_trait1": float(row["BETA_1"]),
                "se_trait1": float(row["SE_1"]),
                "p_trait1": float(row["P_1"]),
                "beta_trait2_aligned": float(row["BETA_2"]) * int(orientation[index]),
                "se_trait2": float(row["SE_2"]),
                "p_trait2": float(row["P_2"]),
                "trait1_abf_posterior": float(p1[index]),
                "trait2_abf_posterior": float(p2[index]),
                "shared_abf_posterior": float(shared[index]),
                "trait1_rank": int(rank1[index]),
                "trait2_rank": int(rank2[index]),
                "shared_rank": int(rank_shared[index]),
                "in_trait1_cs95": bool(in1[index]),
                "in_trait2_cs95": bool(in2[index]),
                "in_shared_cs95": bool(in_shared[index]),
                "method": "single_signal_Wakefield_ABF_W0.04",
                "claim_boundary": "approximate_not_LD_aware_multisignal_finemapping",
            }
        )

output_rows.sort(
    key=lambda row: (
        str(row["pair_id"]),
        int(row["shared_rank"]),
        str(row["snp"]),
    )
)
with OUT.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(output_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(output_rows)

summary = {
    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    "n_strict_pair_regions": len(set_summaries),
    "credible_sets": set_summaries,
    "method": (
        "Single-signal Wakefield ABF probability within each frozen region, "
        "W=0.04; 95% cumulative sets for each trait and the shared signal."
    ),
    "limitation": (
        "No external LD matrix was available; these are not LD-aware "
        "multi-signal fine-mapping credible sets."
    ),
}
SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
print(json.dumps(summary, indent=2))
