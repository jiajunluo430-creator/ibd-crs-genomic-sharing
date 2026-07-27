#!/usr/bin/env python3
"""Validate and summarize the selected LAVA sensitivity analyses."""

from __future__ import annotations

import csv
import json
import math
import os
import tempfile
from pathlib import Path


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the designated F-drive root")

INPUT = ROOT / "results/lava/lava_targeted_overlap_asthma_sensitivity.tsv"
QC_INPUT = ROOT / "results/lava/lava_targeted_overlap_asthma_qc.tsv"
OUT_TABLE = ROOT / "tables/Table_S18_lava_overlap_asthma_sensitivity.tsv"
OUT_MAIN_TABLE = ROOT / "tables/Table_5_asthma_conditioning_contrast.tsv"
OUT_SUMMARY = ROOT / "results/lava/lava_targeted_sensitivity_summary.json"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def number(value: str) -> float:
    if value in {"", "NA", "NaN", "nan"}:
        return math.nan
    return float(value)


def truth(value: str) -> bool:
    return value.strip().lower() == "true"


def absolute_rho_change_pct(primary_rho: float, partial_rho: float) -> float:
    """Percentage change in absolute rho after asthma conditioning."""

    if (
        not math.isfinite(primary_rho)
        or not math.isfinite(partial_rho)
        or primary_rho == 0
    ):
        return math.nan
    return 100.0 * (abs(partial_rho) - abs(primary_rho)) / abs(primary_rho)


def atomic_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temp_name = tempfile.mkstemp(
        prefix=f"{path.name}.", suffix=".tmp", dir=path.parent
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
            handle.write(text)
        os.replace(temp_name, path)
    except Exception:
        try:
            os.unlink(temp_name)
        except FileNotFoundError:
            pass
        raise


rows = read_tsv(INPUT)
qc_rows = read_tsv(QC_INPUT)
if len(rows) != 15:
    raise RuntimeError(f"Expected 15 selected sensitivity rows, observed {len(rows)}")
keys = {(r["analysis_family"], r["pair_id"], r["locus"]) for r in rows}
if len(keys) != len(rows):
    raise RuntimeError("Selected sensitivity rows are not unique")
if {r["status"] for r in qc_rows} != {"PASS"}:
    raise RuntimeError("LAVA targeted sensitivity QC did not pass")
if sum(int(r["planned_rows"]) for r in qc_rows) != 15:
    raise RuntimeError("LAVA targeted sensitivity QC does not cover 15 rows")
if any(r["pair_status"] != "completed" for r in rows):
    raise RuntimeError("One or more overlap-aware bivariate analyses failed")
allowed_conditional_status = {"completed", "unavailable_or_unstable"}
observed_conditional_status = {r["conditional_status"] for r in rows}
if not observed_conditional_status.issubset(allowed_conditional_status):
    raise RuntimeError(
        "Unexpected asthma-conditioned status: "
        f"{sorted(observed_conditional_status)}"
    )
unavailable_conditional = [
    r for r in rows if r["conditional_status"] != "completed"
]
if any(math.isfinite(number(r["asthma_conditioned_pcor"]))
       for r in unavailable_conditional):
    raise RuntimeError(
        "A row labeled conditionally unavailable contains a finite partial "
        "correlation"
    )

families = {
    "genomewide_discovery_selected_rows": 5,
    "candidate_targeted_secondary_family": 10,
}
for family, expected_n in families.items():
    observed = sum(r["analysis_family"] == family for r in rows)
    if observed != expected_n:
        raise RuntimeError(f"{family}: expected {expected_n}, observed {observed}")

candidate = [
    r for r in rows
    if r["analysis_family"] == "candidate_targeted_secondary_family"
]
discovery = [
    r for r in rows
    if r["analysis_family"] == "genomewide_discovery_selected_rows"
]
candidate_positive = sum(number(r["primary_rho"]) > 0 for r in candidate)
candidate_target_fdr = sum(
    number(r["q_bh_candidate_targeted_family"]) < 0.05 for r in candidate
)
candidate_conditional_fdr = sum(
    truth(r["significant_asthma_conditioned_within_family"]) for r in candidate
)
discovery_conditional_fdr = sum(
    truth(r["significant_asthma_conditioned_within_family"]) for r in discovery
)

max_overlap_delta = max(
    abs(number(r["overlap_rho"]) - number(r["primary_rho"])) for r in rows
)
all_overlap_direction_concordant = all(
    truth(r["overlap_direction_concordant"]) for r in rows
)

smad3_rows = [
    r for r in candidate
    if int(r["locus"]) == 2071
]
if len(smad3_rows) != 3:
    raise RuntimeError(f"Expected three SMAD3-block rows, observed {len(smad3_rows)}")

for row in rows:
    change = absolute_rho_change_pct(
        number(row["primary_rho"]),
        number(row["asthma_conditioned_pcor"]),
    )
    row["asthma_conditioned_abs_rho_change_pct_vs_primary"] = (
        "" if not math.isfinite(change) else f"{change:.6f}"
    )

output_columns = [
    "analysis_family",
    "pair_id",
    "locus",
    "chr",
    "start",
    "stop",
    "primary_n_snps",
    "primary_n_pcs",
    "primary_rho",
    "primary_ci_lower",
    "primary_ci_upper",
    "primary_p",
    "q_bh_core_family",
    "q_bh_candidate_targeted_family",
    "sampling_cor_phen1_phen2",
    "sampling_cor_phen1_asthma",
    "sampling_cor_phen2_asthma",
    "pair_h2_phen1",
    "pair_h2_p_phen1",
    "pair_h2_phen2",
    "pair_h2_p_phen2",
    "triad_h2_asthma",
    "triad_h2_p_asthma",
    "overlap_rho",
    "overlap_ci_lower",
    "overlap_ci_upper",
    "overlap_p",
    "asthma_conditioned_pcor",
    "asthma_conditioned_ci_lower",
    "asthma_conditioned_ci_upper",
    "asthma_conditioned_p",
    "q_bh_asthma_conditioned_within_family",
    "significant_asthma_conditioned_within_family",
    "asthma_conditioned_abs_rho_change_pct_vs_primary",
    "all_triad_local_h2_p_lt_0_05",
    "overlap_direction_concordant",
    "interpretation",
    "seed",
]

with tempfile.TemporaryFile(mode="w+", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(
        handle, fieldnames=output_columns, delimiter="\t", extrasaction="ignore"
    )
    writer.writeheader()
    writer.writerows(rows)
    handle.seek(0)
    table_text = handle.read()
atomic_text(OUT_TABLE, table_text)

main_order = [
    ("candidate_targeted_secondary_family", "UC__CRSWNP_META", "2071"),
    ("candidate_targeted_secondary_family", "IBD__CRSWNP_META", "2071"),
    ("candidate_targeted_secondary_family", "CD__CRSWNP_META", "2071"),
    ("genomewide_discovery_selected_rows", "CD__CRSWNP_META", "1545"),
    ("genomewide_discovery_selected_rows", "IBD__CRSWNP_META", "1545"),
]
row_by_key = {
    (row["analysis_family"], row["pair_id"], row["locus"]): row
    for row in rows
}
if any(key not in row_by_key for key in main_order):
    missing = [key for key in main_order if key not in row_by_key]
    raise RuntimeError(f"Missing Table 5 contrast rows: {missing}")

pair_labels = {
    "IBD__CRSWNP_META": "IBD–CRSwNP",
    "CD__CRSWNP_META": "CD–CRSwNP",
    "UC__CRSWNP_META": "UC–CRSwNP",
}
main_rows: list[dict[str, str]] = []
for family, pair_id, locus in main_order:
    row = row_by_key[(family, pair_id, locus)]
    main_rows.append(
        {
            "evidence_family": (
                "Candidate-targeted"
                if family == "candidate_targeted_secondary_family"
                else "Genome-wide discovery"
            ),
            "region": (
                "SMAD3 candidate block"
                if locus == "2071"
                else "chr10 discovery block"
            ),
            "phenotype_pair": pair_labels[pair_id],
            "primary_rho": row["primary_rho"],
            "overlap_adjusted_rho": row["overlap_rho"],
            "asthma_conditioned_partial_rho": row[
                "asthma_conditioned_pcor"
            ],
            "abs_rho_change_pct_vs_primary": row[
                "asthma_conditioned_abs_rho_change_pct_vs_primary"
            ],
            "conditional_q": row[
                "q_bh_asthma_conditioned_within_family"
            ],
            "conditional_fdr_retained": row[
                "significant_asthma_conditioned_within_family"
            ],
        }
    )

main_columns = list(main_rows[0])
with tempfile.TemporaryFile(mode="w+", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(
        handle, fieldnames=main_columns, delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(main_rows)
    handle.seek(0)
    main_table_text = handle.read()
atomic_text(OUT_MAIN_TABLE, main_table_text)

summary = {
    "analysis_scope": (
        "Selected sensitivity analyses only: five genome-wide-discovery "
        "significant rows and ten candidate-targeted secondary-family rows."
    ),
    "total_rows": len(rows),
    "candidate_targeted_rows": len(candidate),
    "candidate_primary_rho_positive": candidate_positive,
    "candidate_primary_bh_significant": candidate_target_fdr,
    "candidate_primary_sign_test_two_sided_naive_10_rows": (
        2 * (0.5 ** len(candidate))
        if candidate_positive in {0, len(candidate)}
        else None
    ),
    "overlap_bivariate_completed": sum(
        r["pair_status"] == "completed" for r in rows
    ),
    "overlap_all_direction_concordant": all_overlap_direction_concordant,
    "overlap_max_absolute_rho_change": max_overlap_delta,
    "asthma_conditioned_completed": sum(
        r["conditional_status"] == "completed" for r in rows
    ),
    "asthma_conditioned_unavailable_or_unstable": len(
        unavailable_conditional
    ),
    "asthma_conditioned_unavailable_rows": [
        {
            "pair_id": r["pair_id"],
            "locus": int(r["locus"]),
            "interpretation": r["interpretation"],
        }
        for r in unavailable_conditional
    ],
    "asthma_conditioned_candidate_fdr_significant": candidate_conditional_fdr,
    "asthma_conditioned_discovery_selected_fdr_significant": (
        discovery_conditional_fdr
    ),
    "asthma_conditioning_contrast": [
        {
            "evidence_family": row["evidence_family"],
            "region": row["region"],
            "phenotype_pair": row["phenotype_pair"],
            "primary_rho": number(row["primary_rho"]),
            "asthma_conditioned_partial_rho": number(
                row["asthma_conditioned_partial_rho"]
            ),
            "abs_rho_change_pct_vs_primary": number(
                row["abs_rho_change_pct_vs_primary"]
            ),
            "conditional_q": number(row["conditional_q"]),
            "conditional_fdr_retained": truth(
                row["conditional_fdr_retained"]
            ),
        }
        for row in main_rows
    ],
    "smad3_block": [
        {
            "pair_id": r["pair_id"],
            "primary_rho": number(r["primary_rho"]),
            "targeted_q": number(r["q_bh_candidate_targeted_family"]),
            "overlap_rho": number(r["overlap_rho"]),
            "asthma_conditioned_pcor": number(r["asthma_conditioned_pcor"]),
            "asthma_conditioned_p": number(r["asthma_conditioned_p"]),
            "asthma_conditioned_q_within_candidate_family": number(
                r["q_bh_asthma_conditioned_within_family"]
            ),
        }
        for r in sorted(smad3_rows, key=lambda item: item["pair_id"])
    ],
    "claim_boundary": (
        "The candidate-targeted family was selected before LAVA was added but "
        "from the same GWAS resources. Results are secondary, selected, and "
        "not preregistered or independent confirmation. Asthma-conditioned "
        "partial correlations do not condition on all atopic traits."
    ),
}
atomic_text(OUT_SUMMARY, json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
