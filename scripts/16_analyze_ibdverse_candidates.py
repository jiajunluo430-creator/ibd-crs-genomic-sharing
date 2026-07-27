#!/usr/bin/env python3
"""Query the four frozen positional genes in official IBDverse CD DGE results."""

from __future__ import annotations

import csv
import gzip
import io
import json
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive project root")

ARCHIVE = ROOT / "data/orthogonal/ibdverse/S-BSST2944_DGE.zip"
OUT = ROOT / "results/ibdverse_candidate_dge.tsv"
SUMMARY = ROOT / "results/ibdverse_candidate_dge_summary.json"
CANDIDATES = {"BACH2", "SH2B3", "SMAD3", "ZFP90"}
TARGET_SUFFIX = "disease_status_merged-de_results.tsv.gz"
USECOLS = [
    "gene",
    "gene_symbol",
    "log2fc",
    "pvalue",
    "test_statistic",
    "cell_label",
    "mean_counts",
    "mean_cp10k",
    "pct_1cp10k",
    "n_cells",
    "qvalue_bh_percelltype",
    "qvalue_bh_allcelltypes",
]


def member_metadata(name: str) -> tuple[str, str]:
    first = name.split("/", 1)[0]
    if "cohort_Discovery" in first:
        cohort = "Discovery"
    elif "cohort_Replication" in first:
        cohort = "Replication"
    elif "cohort_Full" in first:
        cohort = "Full"
    else:
        raise ValueError(f"Unrecognized cohort in {name}")
    if "exclude_CD-uninflamed" in first:
        contrast = "CD_inflamed_vs_healthy"
    elif "exclude_CD-inflamed" in first:
        contrast = "CD_uninflamed_vs_healthy"
    else:
        raise ValueError(f"Unrecognized inflammation exclusion in {name}")
    return cohort, contrast


all_rows: list[pd.DataFrame] = []
with zipfile.ZipFile(ARCHIVE) as archive:
    members = sorted(
        name for name in archive.namelist() if name.endswith(TARGET_SUFFIX)
    )
    if len(members) != 6:
        raise ValueError(f"Expected six disease-status tables, found {len(members)}")
    for member in members:
        cohort, contrast = member_metadata(member)
        raw = archive.read(member)
        with gzip.GzipFile(fileobj=io.BytesIO(raw)) as handle:
            frame = pd.read_csv(handle, sep="\t", usecols=USECOLS)
        frame = frame.loc[frame["gene_symbol"].isin(CANDIDATES)].copy()
        frame.insert(0, "source_member", member)
        frame.insert(1, "cohort", cohort)
        frame.insert(2, "contrast", contrast)
        all_rows.append(frame)

combined = pd.concat(all_rows, ignore_index=True)
combined["significant_q_all_lt_0.05"] = (
    combined["qvalue_bh_allcelltypes"] < 0.05
)
combined["significant_q_cell_lt_0.05"] = (
    combined["qvalue_bh_percelltype"] < 0.05
)
combined["direction"] = combined["log2fc"].map(
    lambda value: "up_in_CD" if value > 0 else "down_in_CD"
)
combined["evidence_status"] = "Verified_numeric_IBDverse"
combined["causal_status"] = "NOT_ESTABLISHED"
combined.sort_values(
    ["gene_symbol", "contrast", "cohort", "qvalue_bh_allcelltypes", "pvalue"],
    inplace=True,
)
combined.to_csv(OUT, sep="\t", index=False, quoting=csv.QUOTE_MINIMAL)

full = combined.loc[combined["cohort"].eq("Full")]
replication_pairs: list[dict[str, object]] = []
for (gene, contrast, cell_label), group in combined.groupby(
    ["gene_symbol", "contrast", "cell_label"], sort=True
):
    by_cohort = {row.cohort: row for row in group.itertuples(index=False)}
    if "Discovery" not in by_cohort or "Replication" not in by_cohort:
        continue
    discovery = by_cohort["Discovery"]
    replication = by_cohort["Replication"]
    replication_pairs.append(
        {
            "gene": gene,
            "contrast": contrast,
            "cell_label": cell_label,
            "direction_concordant": (
                float(discovery.log2fc) * float(replication.log2fc) > 0
            ),
            "discovery_q_cell": float(discovery.qvalue_bh_percelltype),
            "replication_q_cell": float(replication.qvalue_bh_percelltype),
            "both_q_cell_lt_0.05": (
                float(discovery.qvalue_bh_percelltype) < 0.05
                and float(replication.qvalue_bh_percelltype) < 0.05
            ),
        }
    )

summary = {
    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    "source": "EBI BioStudies S-BSST2944 IBDverse DGE.zip",
    "candidate_gene_basis": (
        "Protein-coding genes containing the frozen lead SNPs; proximity "
        "annotation only."
    ),
    "n_candidate_rows": len(combined),
    "candidate_presence": {
        gene: {
            "n_rows_all_tables": int(combined["gene_symbol"].eq(gene).sum()),
            "n_rows_full_cohort": int(full["gene_symbol"].eq(gene).sum()),
            "status": (
                "TESTED"
                if full["gene_symbol"].eq(gene).any()
                else "NOT_PRESENT_OR_PRE_FILTERED"
            ),
        }
        for gene in sorted(CANDIDATES)
    },
    "full_cohort": {
        gene: {
            contrast: {
                "n_tested_cell_types": int(len(group)),
                "n_q_all_lt_0.05": int(
                    group["significant_q_all_lt_0.05"].sum()
                ),
                "n_q_cell_lt_0.05": int(
                    group["significant_q_cell_lt_0.05"].sum()
                ),
                "top_cell_label": (
                    str(group.sort_values("pvalue").iloc[0]["cell_label"])
                    if len(group)
                    else ""
                ),
                "top_log2fc": (
                    float(group.sort_values("pvalue").iloc[0]["log2fc"])
                    if len(group)
                    else None
                ),
                "top_p": (
                    float(group["pvalue"].min()) if len(group) else None
                ),
            }
            for contrast, group in full.loc[
                full["gene_symbol"].eq(gene)
            ].groupby("contrast")
        }
        for gene in sorted(CANDIDATES)
    },
    "exact_cell_label_discovery_replication": {
        "n_pairs": len(replication_pairs),
        "n_direction_concordant": sum(
            bool(row["direction_concordant"]) for row in replication_pairs
        ),
        "n_both_q_cell_lt_0.05": sum(
            bool(row["both_q_cell_lt_0.05"]) for row in replication_pairs
        ),
        "pairs_both_q_cell_lt_0.05": [
            row for row in replication_pairs if row["both_q_cell_lt_0.05"]
        ],
    },
    "claim_boundary": (
        "Differential expression is orthogonal localization evidence and "
        "does not identify the causal gene at a GWAS interval."
    ),
}
SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
print(json.dumps(summary, indent=2))
