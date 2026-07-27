#!/usr/bin/env python
"""Combine pair-specific LAVA outputs and apply the declared six-pair test family."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
PAIR_FILE = ROOT / "data" / "processed" / "lava" / "lava_core_pairs.tsv"
RESULT_DIR = ROOT / "results" / "lava"
INTERVAL_FILE = ROOT / "results" / "robust_interval_registry.tsv"
TABLE_DIR = ROOT / "tables"


def atomic_tsv(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + ".tmp")
    frame.to_csv(temp, sep="\t", index=False, na_rep="NA")
    temp.replace(path)


def atomic_json(payload: dict, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    temp.replace(path)


def bh_adjust(values: pd.Series) -> pd.Series:
    p = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    out = np.full(len(p), np.nan)
    valid = np.isfinite(p)
    if not valid.any():
        return pd.Series(out, index=values.index)
    x = p[valid]
    order = np.argsort(x)
    ranked = x[order]
    adjusted = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)
    restored = np.empty_like(adjusted)
    restored[order] = adjusted
    out[np.where(valid)[0]] = restored
    return pd.Series(out, index=values.index)


def exact_two_sided_sign_p(positive: int, total: int) -> float:
    """Exact two-sided binomial sign test under P(positive)=0.5."""
    if total <= 0 or positive < 0 or positive > total:
        return math.nan
    tail_limit = min(positive, total - positive)
    tail = sum(math.comb(total, index) for index in range(tail_limit + 1))
    return min(1.0, 2.0 * tail / (2**total))


def read_required(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Missing required LAVA output: {path}")
    return pd.read_csv(path, sep="\t")


def load_pair_outputs(pair_id: str) -> dict[str, pd.DataFrame]:
    return {
        "univ": read_required(RESULT_DIR / f"{pair_id}.univ.tsv"),
        "registry": read_required(RESULT_DIR / f"{pair_id}.locus_registry.tsv"),
        "bivar": read_required(RESULT_DIR / f"{pair_id}.bivar.tsv"),
        "failures": read_required(RESULT_DIR / f"{pair_id}.failures.tsv"),
        "metadata": read_required(RESULT_DIR / f"{pair_id}.metadata.tsv"),
    }


def add_candidate_interval_labels(
    frame: pd.DataFrame, intervals: pd.DataFrame
) -> pd.DataFrame:
    labels: list[str] = []
    support_flags: list[bool] = []
    for row in frame.itertuples(index=False):
        hits = intervals[
            (intervals["chrom"] == int(row.chr))
            & (intervals["start"] <= int(row.stop))
            & (intervals["end"] >= int(row.start))
        ]
        labels.append(";".join(hits["interval_id"].astype(str)))
        support_flags.append(
            any(
                str(row.pair_id) in str(supporting).split(";")
                for supporting in hits["supporting_core_pairs"]
            )
        )
    out = frame.copy()
    out["candidate_interval_ids"] = labels
    out["candidate_supporting_pair"] = support_flags
    return out


def main() -> None:
    pairs = pd.read_csv(PAIR_FILE, sep="\t")
    expected = set(pairs["pair_id"])
    if len(expected) != 6:
        raise ValueError(f"Expected six core pairs, found {len(expected)}")

    buckets: dict[str, list[pd.DataFrame]] = {
        "univ": [],
        "registry": [],
        "bivar": [],
        "failures": [],
        "metadata": [],
    }
    for pair_id in pairs["pair_id"]:
        outputs = load_pair_outputs(pair_id)
        for key, frame in outputs.items():
            if "pair_id" not in frame.columns and key != "metadata":
                frame.insert(0, "pair_id", pair_id)
            if key == "metadata":
                frame.insert(0, "pair_id", pair_id)
            buckets[key].append(frame)

    univ = pd.concat(buckets["univ"], ignore_index=True, sort=False)
    registry = pd.concat(buckets["registry"], ignore_index=True, sort=False)
    bivar = pd.concat(buckets["bivar"], ignore_index=True, sort=False)
    failures = pd.concat(buckets["failures"], ignore_index=True, sort=False)
    metadata = pd.concat(buckets["metadata"], ignore_index=True, sort=False)

    for col in (
        "bh_q_all_attempted_placeholder",
        "bonferroni_p_all_attempted_placeholder",
    ):
        if col in bivar.columns:
            bivar = bivar.drop(columns=col)

    for col in ("p", "rho"):
        bivar[col] = pd.to_numeric(bivar[col], errors="coerce")
    nonfinite_mask = (
        ~np.isfinite(bivar["p"].to_numpy(dtype=float))
        | ~np.isfinite(bivar["rho"].to_numpy(dtype=float))
    )
    nonfinite_bivariate_rows_excluded = int(nonfinite_mask.sum())
    if nonfinite_bivariate_rows_excluded:
        bad = bivar.loc[nonfinite_mask, ["pair_id", "locus", "chr", "start", "stop"]].copy()
        bad["stage"] = "run_bivar_nonfinite"
        bad["detail"] = (
            "LAVA returned non-finite rho or P; excluded from all test families"
        )
        failures = pd.concat([failures, bad], ignore_index=True, sort=False)
        bad_keys = set(zip(bad["pair_id"], bad["locus"]))
        registry_bad_mask = pd.Series(
            [
                (pair_id, locus) in bad_keys
                for pair_id, locus in zip(registry["pair_id"], registry["locus"])
            ],
            index=registry.index,
        )
        registry.loc[
            registry_bad_mask, "process_status"
        ] = "bivariate_failed_nonfinite"
        bivar = bivar.loc[~nonfinite_mask].copy()

    if set(registry["pair_id"]) != expected:
        raise ValueError("Locus registry does not cover all six core pairs.")
    registry_counts = registry.groupby("pair_id").size()
    if registry_counts.nunique() != 1 or int(registry_counts.iloc[0]) < 2000:
        raise ValueError(f"Inconsistent pair-specific locus counts: {registry_counts}")
    if len(bivar) == 0:
        raise ValueError("No bivariate tests passed the nominal univariate filter.")

    if (
        ~np.isfinite(bivar["p"].to_numpy(dtype=float))
        | ~np.isfinite(bivar["rho"].to_numpy(dtype=float))
    ).any():
        raise ValueError("A non-finite bivariate result remained after sanitation.")
    bivar["q_bh_core_family"] = bh_adjust(bivar["p"])
    bivar["p_bonferroni_core_family"] = np.minimum(
        bivar["p"] * len(bivar), 1.0
    )
    bivar["significant_bh_core_family"] = bivar["q_bh_core_family"] < 0.05
    bivar["significant_bonferroni_core_family"] = (
        bivar["p_bonferroni_core_family"] < 0.05
    )
    bivar["q_bh_within_pair"] = bivar.groupby("pair_id")["p"].transform(
        bh_adjust
    )

    strict = bivar[
        bivar["eligible_strict_1e4"].astype(str).str.lower().eq("true")
    ].copy()
    if len(strict):
        strict["q_bh_strict_subset"] = bh_adjust(strict["p"])
        strict["p_bonferroni_strict_subset"] = np.minimum(
            strict["p"] * len(strict), 1.0
        )
        strict["significant_bh_strict_subset"] = (
            strict["q_bh_strict_subset"] < 0.05
        )
        strict["significant_bonferroni_strict_subset"] = (
            strict["p_bonferroni_strict_subset"] < 0.05
        )
    strict_q = strict.set_index(["pair_id", "locus"])[
        [
            "q_bh_strict_subset",
            "p_bonferroni_strict_subset",
            "significant_bh_strict_subset",
            "significant_bonferroni_strict_subset",
        ]
    ] if len(strict) else pd.DataFrame()
    if len(strict):
        bivar = bivar.merge(
            strict_q.reset_index(), on=["pair_id", "locus"], how="left"
        )
    else:
        bivar["q_bh_strict_subset"] = np.nan
        bivar["p_bonferroni_strict_subset"] = np.nan
        bivar["significant_bh_strict_subset"] = False
        bivar["significant_bonferroni_strict_subset"] = False
    bivar["significant_bh_strict_subset"] = (
        bivar["significant_bh_strict_subset"].fillna(False).astype(bool)
    )
    bivar["significant_bonferroni_strict_subset"] = (
        bivar["significant_bonferroni_strict_subset"]
        .fillna(False)
        .astype(bool)
    )

    intervals = pd.read_csv(INTERVAL_FILE, sep="\t")
    bivar = add_candidate_interval_labels(bivar, intervals)
    candidate_targeted_mask = (
        bivar["candidate_supporting_pair"].fillna(False).astype(bool)
    )
    if int(candidate_targeted_mask.sum()) != 10:
        raise ValueError(
            "Expected 10 tested candidate-supporting LAVA rows, found "
            f"{int(candidate_targeted_mask.sum())}"
        )
    bivar["q_bh_candidate_targeted_family"] = np.nan
    bivar["p_bonferroni_candidate_targeted_family"] = np.nan
    bivar["significant_bh_candidate_targeted_family"] = False
    bivar["significant_bonferroni_candidate_targeted_family"] = False
    candidate_targeted = bivar.loc[candidate_targeted_mask].copy()
    candidate_targeted["q_bh_candidate_targeted_family"] = bh_adjust(
        candidate_targeted["p"]
    )
    candidate_targeted["p_bonferroni_candidate_targeted_family"] = np.minimum(
        candidate_targeted["p"] * len(candidate_targeted), 1.0
    )
    candidate_targeted["significant_bh_candidate_targeted_family"] = (
        candidate_targeted["q_bh_candidate_targeted_family"] < 0.05
    )
    candidate_targeted[
        "significant_bonferroni_candidate_targeted_family"
    ] = (
        candidate_targeted["p_bonferroni_candidate_targeted_family"] < 0.05
    )
    targeted_columns = [
        "q_bh_candidate_targeted_family",
        "p_bonferroni_candidate_targeted_family",
        "significant_bh_candidate_targeted_family",
        "significant_bonferroni_candidate_targeted_family",
    ]
    bivar.loc[candidate_targeted.index, targeted_columns] = (
        candidate_targeted[targeted_columns]
    )
    bivar["significant_bh_candidate_targeted_family"] = (
        bivar["significant_bh_candidate_targeted_family"].astype(bool)
    )
    bivar["significant_bonferroni_candidate_targeted_family"] = (
        bivar["significant_bonferroni_candidate_targeted_family"].astype(bool)
    )
    bivar["candidate_targeted_family_scope"] = np.where(
        candidate_targeted_mask,
        (
            "Selected before LAVA but from the same GWAS resources; "
            "secondary targeted family, not independent confirmation"
        ),
        "",
    )

    bivar_key = [
        "pair_id",
        "locus",
        "rho",
        "rho.lower",
        "rho.upper",
        "p",
        "q_bh_core_family",
        "p_bonferroni_core_family",
        "significant_bh_core_family",
        "significant_bonferroni_core_family",
        "q_bh_within_pair",
        "q_bh_strict_subset",
        "p_bonferroni_strict_subset",
        "significant_bh_strict_subset",
        "significant_bonferroni_strict_subset",
        "candidate_interval_ids",
        "candidate_supporting_pair",
        "q_bh_candidate_targeted_family",
        "p_bonferroni_candidate_targeted_family",
        "significant_bh_candidate_targeted_family",
        "significant_bonferroni_candidate_targeted_family",
        "candidate_targeted_family_scope",
    ]
    registry_annotated = registry.merge(
        bivar[bivar_key], on=["pair_id", "locus"], how="left"
    )
    registry_annotated = add_candidate_interval_labels(
        registry_annotated.drop(
            columns=["candidate_interval_ids", "candidate_supporting_pair"],
            errors="ignore",
        ),
        intervals,
    )

    candidate_rows = registry_annotated[
        registry_annotated["candidate_interval_ids"].fillna("").ne("")
    ].copy()
    candidate_rows["evidence_status"] = (
        "Verified: insufficient paired local h2 for bivariate LAVA"
    )
    tested_candidate = (
        candidate_rows["bivar_attempted"].astype(str).str.lower().eq("true")
        & candidate_rows["process_status"].eq("processed")
    )
    candidate_rows.loc[tested_candidate, "evidence_status"] = (
        "Verified: bivariate LAVA tested; not core-family FDR-significant"
    )
    candidate_rows.loc[
        candidate_rows["process_status"].astype(str).str.contains(
            "bivariate_failed", na=False
        ),
        "evidence_status",
    ] = "Verified: bivariate LAVA attempted; numerical result unavailable"
    candidate_rows.loc[
        candidate_rows["significant_bh_core_family"].fillna(False),
        "evidence_status",
    ] = "Verified: core-family FDR-significant local genetic correlation"
    candidate_rows.loc[
        candidate_rows[
            "significant_bh_candidate_targeted_family"
        ].fillna(False)
        & ~candidate_rows["significant_bh_core_family"].fillna(False),
        "evidence_status",
    ] = (
        "Verified: candidate-targeted family FDR-significant; "
        "not core-family FDR-significant"
    )

    pair_summary_rows = []
    for row in pairs.itertuples(index=False):
        pair_id = row.pair_id
        reg = registry_annotated[registry_annotated["pair_id"] == pair_id]
        biv = bivar[bivar["pair_id"] == pair_id]
        pair_summary_rows.append(
            {
                "pair_id": pair_id,
                "phenotype_1": row.phenotype_1,
                "phenotype_2": row.phenotype_2,
                "standard_loci": len(reg),
                "processed_loci": int(
                    reg["process_status"].eq("processed").sum()
                ),
                "nominal_filter_bivariate_tests": len(biv),
                "strict_1e4_filter_tests": int(
                    biv["eligible_strict_1e4"]
                    .astype(str)
                    .str.lower()
                    .eq("true")
                    .sum()
                ),
                "strict_subset_bh_significant": int(
                    biv["significant_bh_strict_subset"].sum()
                ),
                "strict_subset_bonferroni_significant": int(
                    biv["significant_bonferroni_strict_subset"].sum()
                ),
                "bh_significant_core_family": int(
                    biv["significant_bh_core_family"].sum()
                ),
                "bonferroni_significant_core_family": int(
                    biv["significant_bonferroni_core_family"].sum()
                ),
                "minimum_bivariate_p": (
                    float(biv["p"].min()) if len(biv) else math.nan
                ),
                "rho_at_minimum_p": (
                    float(biv.loc[biv["p"].idxmin(), "rho"])
                    if len(biv)
                    else math.nan
                ),
            }
        )
    pair_summary = pd.DataFrame(pair_summary_rows)

    bivar["evidence_status"] = np.where(
        bivar["significant_bh_core_family"],
        "Verified: core-family FDR-significant",
        "Verified: tested; not core-family FDR-significant",
    )
    bivar["claim_boundary"] = (
        "Local correlation under LAVA; not causal direction or replication"
    )
    bivar.loc[candidate_targeted_mask, "claim_boundary"] = (
        "Targeted secondary-family result at a data-selected region; "
        "not independent confirmation, causal direction, or replication"
    )
    candidate_targeted = bivar.loc[candidate_targeted_mask].copy()
    block_direction = (
        candidate_targeted.groupby(["chr", "start", "stop"], dropna=False)[
            "rho"
        ]
        .agg(
            rows="size",
            positive=lambda values: int((values > 0).sum()),
            negative=lambda values: int((values < 0).sum()),
        )
        .reset_index()
    )
    if ((block_direction["positive"] > 0) & (block_direction["negative"] > 0)).any():
        raise ValueError("Candidate-targeted rows have mixed signs within a block.")
    positive_rows = int((candidate_targeted["rho"] > 0).sum())
    positive_blocks = int((block_direction["positive"] > 0).sum())
    row_sign_p = exact_two_sided_sign_p(positive_rows, len(candidate_targeted))
    block_sign_p = exact_two_sided_sign_p(positive_blocks, len(block_direction))

    atomic_tsv(univ, RESULT_DIR / "lava_univariate_all.tsv")
    atomic_tsv(registry_annotated, RESULT_DIR / "lava_locus_registry_all.tsv")
    atomic_tsv(bivar, RESULT_DIR / "lava_bivariate_all.tsv")
    atomic_tsv(failures, RESULT_DIR / "lava_technical_outcomes_all.tsv")
    atomic_tsv(metadata, RESULT_DIR / "lava_run_metadata_all.tsv")
    atomic_tsv(pair_summary, RESULT_DIR / "lava_pair_summary.tsv")
    atomic_tsv(candidate_rows, RESULT_DIR / "lava_candidate_interval_results.tsv")
    atomic_tsv(
        bivar[bivar["significant_bh_core_family"]].copy(),
        RESULT_DIR / "lava_fdr_significant_results.tsv",
    )
    atomic_tsv(
        bivar,
        TABLE_DIR / "Table_S16_lava_local_genetic_correlations.tsv",
    )
    atomic_tsv(
        candidate_targeted,
        TABLE_DIR / "Table_S16b_lava_candidate_targeted_family.tsv",
    )
    atomic_tsv(
        candidate_targeted,
        RESULT_DIR / "lava_candidate_targeted_family.tsv",
    )

    status_counts = registry_annotated["process_status"].value_counts().to_dict()
    significant = bivar[bivar["significant_bh_core_family"]].copy()
    candidate_supporting = candidate_rows[
        candidate_rows["candidate_supporting_pair"].fillna(False)
    ].copy()
    candidate_supporting_tested = (
        candidate_supporting["bivar_attempted"]
        .astype(str)
        .str.lower()
        .eq("true")
        & candidate_supporting["process_status"].eq("processed")
    )
    summary = {
        "analysis": "pair-specific LAVA local genetic correlation",
        "lava_version": "0.1.5",
        "lava_repository_commit": "4738b097bf929ec8af40225c196c57d46d3d8a22",
        "reference": (
            "UK Biobank v1.1 binary LD; 100,000 unrelated "
            "European-ancestry participants"
        ),
        "standard_loci_per_pair": int(registry_counts.iloc[0]),
        "core_pairs": 6,
        "nominal_univariate_filter": "both phenotype P<0.05",
        "strict_univariate_sensitivity": "both phenotype P<1e-4",
        "bivariate_tests_core_family": int(len(bivar)),
        "strict_subset_bivariate_tests": int(len(strict)),
        "strict_subset_fdr_significant": int(
            strict["significant_bh_strict_subset"].sum()
        ) if len(strict) else 0,
        "strict_subset_bonferroni_significant": int(
            strict["significant_bonferroni_strict_subset"].sum()
        ) if len(strict) else 0,
        "fdr_significant_core_family": int(
            bivar["significant_bh_core_family"].sum()
        ),
        "fdr_significant_distinct_blocks": int(
            len(significant[["chr", "start", "stop"]].drop_duplicates())
        ),
        "fdr_significant_crswnp_pair_tests": int(
            significant["pair_id"].str.contains("CRSWNP").sum()
        ),
        "fdr_significant_broad_crs_pair_tests": int(
            significant["pair_id"].str.contains("CRS_FINNGEN").sum()
        ),
        "fdr_significant_negative_rho": int((significant["rho"] < 0).sum()),
        "fdr_significant_positive_rho": int((significant["rho"] > 0).sum()),
        "bonferroni_significant_core_family": int(
            bivar["significant_bonferroni_core_family"].sum()
        ),
        "candidate_interval_registry_rows": int(len(candidate_rows)),
        "candidate_supporting_pair_rows": int(
            candidate_rows["candidate_supporting_pair"].sum()
        ),
        "candidate_supporting_pair_bivariate_tests": int(
            candidate_supporting_tested.sum()
        ),
        "candidate_supporting_pair_fdr_significant": int(
            candidate_supporting["significant_bh_core_family"]
            .fillna(False)
            .sum()
        ),
        "candidate_targeted_family_tests": int(len(candidate_targeted)),
        "candidate_targeted_family_fdr_significant": int(
            candidate_targeted[
                "significant_bh_candidate_targeted_family"
            ].sum()
        ),
        "candidate_targeted_family_bonferroni_significant": int(
            candidate_targeted[
                "significant_bonferroni_candidate_targeted_family"
            ].sum()
        ),
        "candidate_targeted_positive_rows": positive_rows,
        "candidate_targeted_row_sign_test_two_sided_p": row_sign_p,
        "candidate_targeted_distinct_standard_blocks": int(
            len(block_direction)
        ),
        "candidate_targeted_positive_standard_blocks": positive_blocks,
        "candidate_targeted_block_sign_test_two_sided_p": block_sign_p,
        "candidate_targeted_family_interpretation": (
            "Selected before LAVA but using the same underlying GWAS "
            "resources; secondary targeted evidence, not independent "
            "confirmation or replication."
        ),
        "nonfinite_bivariate_rows_excluded": nonfinite_bivariate_rows_excluded,
        "technical_outcome_rows": int(len(failures)),
        "process_status_counts": {str(k): int(v) for k, v in status_counts.items()},
        "sample_overlap": (
            "No cross-organ participant overlap assumed for the six core pairs; "
            "no sample-overlap file supplied."
        ),
        "primary_multiple_testing": (
            "Benjamini-Hochberg across all nominal-filter bivariate tests "
            "from the six bounded core pairs."
        ),
        "verified": True,
    }
    atomic_json(summary, RESULT_DIR / "lava_summary.json")

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
