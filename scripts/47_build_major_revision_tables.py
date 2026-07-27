"""Build manuscript-facing tables for the Human Genomics major revision.

This script only summarizes already completed analyses. It does not download
data or rerun differential-expression or gene-set models.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP")
if ROOT != EXPECTED_ROOT:
    raise RuntimeError(f"Refusing to write outside {EXPECTED_ROOT}: {ROOT}")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise RuntimeError(f"No rows generated for {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


family_rows = read_tsv(
    ROOT / "results" / "revision_gene_set_family_summary.tsv"
)
detailed_rows = read_tsv(
    ROOT
    / "tables"
    / "Table_S13_correlation_aware_transcriptomic_robustness.tsv"
)

allowed_definitions = {
    "strict_two_celltype_consensus",
    "non_gut_psoriasis_size_matched_control",
}

grouped: dict[tuple[str, str, str, str], list[dict[str, str]]] = defaultdict(
    list
)
for row in family_rows:
    if row["signature_definition"] not in allowed_definitions:
        continue
    key = (
        row["gene_set_method"],
        row["signature_definition"],
        row["ibd_state"],
        row["modality"],
    )
    grouped[key].append(row)

detailed_grouped: dict[
    tuple[str, str, str, str], list[dict[str, str]]
] = defaultdict(list)
for row in detailed_rows:
    if row["signature_definition"] not in allowed_definitions:
        continue
    key = (
        row["gene_set_method"],
        row["signature_definition"],
        row["ibd_state"],
        row["modality"],
    )
    detailed_grouped[key].append(row)

method_label = {
    "fry_self_contained_rotation": "fry self-contained rotation",
    "camera_competitive": "camera competitive",
}
signature_label = {
    "strict_two_celltype_consensus": "IBDverse two-cell-type consensus",
    "non_gut_psoriasis_size_matched_control": (
        "GSE13355 paired psoriasis size-matched control"
    ),
}
state_label = {
    "inflamed_CD": "Active CD",
    "uninflamed_CD": "Uninflamed CD",
    "psoriasis_active": "Active psoriasis control",
}
modality_label = {
    "nasal_bulk": "Nasal bulk",
    "nasal_single_cell_pseudobulk": "Nasal single-cell pseudobulk",
}

order = {
    "fry_self_contained_rotation": 0,
    "camera_competitive": 1,
}
state_order = {
    "inflamed_CD": 0,
    "uninflamed_CD": 1,
    "psoriasis_active": 2,
}
modality_order = {
    "nasal_bulk": 0,
    "nasal_single_cell_pseudobulk": 1,
}

output_rows: list[dict[str, object]] = []
for key in sorted(
    grouped,
    key=lambda item: (
        order[item[0]],
        state_order[item[2]],
        modality_order[item[3]],
    ),
):
    method, signature_definition, state, modality = key
    rows = grouped[key]
    n_tests = sum(int(row["n_tests"]) for row in rows)
    n_direction = sum(int(row["n_direction_concordant"]) for row in rows)
    n_pass = sum(int(row["n_family_fdr_concordant"]) for row in rows)
    concordant_rows = [
        row
        for row in detailed_grouped[key]
        if row["direction_concordant"].upper() == "TRUE"
    ]
    min_p = min(float(row["p_value"]) for row in concordant_rows)
    min_q = min(
        float(row["q_value_bh_analysis_family"]) for row in concordant_rows
    )
    if method == "fry_self_contained_rotation":
        estimand = (
            "Self-contained sample-level rotation; primary recurrence test"
        )
    else:
        estimand = (
            "Competitive intergene-correlation-adjusted sensitivity; "
            "distinct null"
        )
    output_rows.append(
        {
            "method": method_label[method],
            "signature_source": signature_label[signature_definition],
            "state_or_control": state_label[state],
            "modality": modality_label[modality],
            "n_completed_tests": n_tests,
            "n_direction_concordant": n_direction,
            "n_family_fdr_concordant": n_pass,
            "family_fdr_pass_fraction": n_pass / n_tests,
            "minimum_direction_concordant_p": min_p,
            "minimum_direction_concordant_family_q": min_q,
            "estimand_and_role": estimand,
        }
    )

expected_counts = {
    ("fry self-contained rotation", "Active CD", "Nasal bulk"): (16, 1),
    ("fry self-contained rotation", "Active CD", "Nasal single-cell pseudobulk"): (
        86,
        0,
    ),
    ("fry self-contained rotation", "Uninflamed CD", "Nasal bulk"): (16, 0),
    (
        "fry self-contained rotation",
        "Uninflamed CD",
        "Nasal single-cell pseudobulk",
    ): (59, 0),
    (
        "fry self-contained rotation",
        "Active psoriasis control",
        "Nasal bulk",
    ): (8, 2),
    (
        "fry self-contained rotation",
        "Active psoriasis control",
        "Nasal single-cell pseudobulk",
    ): (86, 0),
}
for row in output_rows:
    key = (row["method"], row["state_or_control"], row["modality"])
    if key in expected_counts:
        expected_tests, expected_passes = expected_counts[key]
        observed = (
            int(row["n_completed_tests"]),
            int(row["n_family_fdr_concordant"]),
        )
        if observed != (expected_tests, expected_passes):
            raise RuntimeError(
                f"Unexpected primary summary for {key}: "
                f"{observed} != {(expected_tests, expected_passes)}"
            )

main_output = (
    ROOT
    / "tables"
    / "Table_4_correlation_aware_transcriptomic_robustness.tsv"
)
write_tsv(main_output, output_rows)

# Retain the historical filename because the submission builder and earlier
# manifests refer to it. Its contents are now the correlation-aware summary.
compatibility_output = (
    ROOT
    / "tables"
    / "Table_4_primary_cross_organ_signature_evidence.tsv"
)
write_tsv(compatibility_output, output_rows)

print(
    f"Wrote {len(output_rows)} rows to {main_output.name} "
    f"and compatibility copy {compatibility_output.name}"
)
