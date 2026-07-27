#!/usr/bin/env python3
"""Build manuscript tables and figure-source files for transcriptomic additions."""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to read or write outside the frozen F-drive root")

RESULTS = ROOT / "results"
TABLES = ROOT / "tables"
FIGURE_SOURCES = TABLES / "figure_sources"
TABLES.mkdir(parents=True, exist_ok=True)
FIGURE_SOURCES.mkdir(parents=True, exist_ok=True)


def read_tsv(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(path)
    return pd.read_csv(path, sep="\t")


candidate = read_tsv(RESULTS / "nasal_bulk_frozen_candidate_tests.tsv")
signature_summary = read_tsv(
    RESULTS / "ibdverse_consensus_signature_summary.tsv"
)
enrichment = read_tsv(
    RESULTS / "cross_organ_transcriptomic_enrichment.tsv"
)
epithelial_registry = read_tsv(
    RESULTS / "nasal_epithelial_genomewide_pseudobulk_test_registry.tsv"
)
immune_registry = read_tsv(
    RESULTS / "nasal_immune_genomewide_pseudobulk_test_registry.tsv"
)

primary = enrichment.loc[
    enrichment["primary_signature_pass"].fillna(False).astype(bool)
].copy()
if primary.empty:
    raise RuntimeError("No primary transcriptomic signature passed the frozen gate")


def strongest_row(group: pd.DataFrame) -> pd.Series:
    ordered = group.assign(
        _global_q=pd.to_numeric(
            group["q_value_bh_all_cross_organ_tests"],
            errors="coerce",
        ),
        _family_q=pd.to_numeric(
            group["q_value_bh_analysis_family"],
            errors="coerce",
        ),
        _abs_nes=pd.to_numeric(group["NES"], errors="coerce").abs(),
    ).sort_values(
        ["_global_q", "_family_q", "_abs_nes"],
        ascending=[True, True, False],
        na_position="last",
    )
    return ordered.iloc[0]


summary_rows: list[dict[str, object]] = []
group_columns = [
    "modality",
    "compartment",
    "dataset",
    "contrast",
    "signature_name",
]
for keys, group in primary.groupby(group_columns, dropna=False, sort=True):
    best = strongest_row(group)
    modality, compartment, dataset, contrast, signature_name = keys
    celltypes = sorted(
        {
            str(value)
            for value in group["celltype"].dropna()
            if str(value) != "bulk_tissue"
        }
    )
    summary_rows.append(
        {
            "modality": modality,
            "compartment": compartment,
            "dataset": dataset,
            "contrast": contrast,
            "signature_name": signature_name,
            "n_primary_pass_rows": int(len(group)),
            "passing_celltypes": (
                ";".join(celltypes) if celltypes else "bulk_tissue"
            ),
            "strongest_celltype": best["celltype"],
            "strongest_NES": float(best["NES"]),
            "strongest_p_value": float(best["pval"]),
            "strongest_family_q": float(
                best["q_value_bh_analysis_family"]
            ),
            "strongest_global_q": float(
                best["q_value_bh_all_cross_organ_tests"]
            ),
            "evidence_label": "Verified_primary_same_site_active_CD_signature",
            "claim_boundary": (
                "Shared active transcriptional state; not causal mediation, "
                "cell trafficking, or atopy independence"
            ),
        }
    )

main_transcriptomic = pd.DataFrame(summary_rows).sort_values(
    [
        "modality",
        "contrast",
        "compartment",
        "strongest_global_q",
    ]
)
main_transcriptomic.to_csv(
    TABLES / "Table_4_primary_cross_organ_signature_evidence.tsv",
    sep="\t",
    index=False,
)

candidate.to_csv(
    TABLES / "Table_S6_nasal_bulk_frozen_candidate_tests.tsv",
    sep="\t",
    index=False,
)
signature_summary.to_csv(
    TABLES / "Table_S7_ibdverse_consensus_signatures.tsv",
    sep="\t",
    index=False,
)
enrichment.to_csv(
    TABLES / "Table_S8_cross_organ_enrichment_all.tsv",
    sep="\t",
    index=False,
)
sc_registry = pd.concat(
    [epithelial_registry, immune_registry],
    ignore_index=True,
)
sc_registry.to_csv(
    TABLES / "Table_S9_nasal_sc_genomewide_test_registry.tsv",
    sep="\t",
    index=False,
)

leading_edge_rows: list[dict[str, object]] = []
for signature_name, group in primary.groupby("signature_name", sort=True):
    counts: Counter[str] = Counter()
    modalities: dict[str, set[str]] = defaultdict(set)
    contrasts: dict[str, set[str]] = defaultdict(set)
    celltypes_by_gene: dict[str, set[str]] = defaultdict(set)
    for _, row in group.iterrows():
        genes = [
            gene
            for gene in str(row.get("leadingEdge", "")).split(";")
            if gene and gene.lower() != "nan"
        ]
        for gene in set(genes):
            counts[gene] += 1
            modalities[gene].add(str(row["modality"]))
            contrasts[gene].add(str(row["contrast"]))
            celltypes_by_gene[gene].add(str(row["celltype"]))
    for gene, count in counts.most_common():
        leading_edge_rows.append(
            {
                "signature_name": signature_name,
                "gene": gene,
                "n_primary_pass_rows": count,
                "proportion_primary_pass_rows": count / len(group),
                "modalities": ";".join(sorted(modalities[gene])),
                "contrasts": ";".join(sorted(contrasts[gene])),
                "celltypes_or_bulk": ";".join(
                    sorted(celltypes_by_gene[gene])
                ),
            }
        )
leading_edge = pd.DataFrame(leading_edge_rows)
leading_edge.to_csv(
    TABLES / "Table_S10_recurrent_primary_leading_edge_genes.tsv",
    sep="\t",
    index=False,
)
leading_edge.to_csv(
    RESULTS / "cross_organ_recurrent_primary_leading_edge_genes.tsv",
    sep="\t",
    index=False,
)

# Add the targeted nasal-bulk validation without converting it into a
# causal-gene claim.
locus_table_path = TABLES / "Table_3_integrated_robust_loci.tsv"
locus_table = read_tsv(locus_table_path)
bulk_columns = {
    "nasal_bulk_frozen_family_fdr_lt_0_05": [],
    "nasal_bulk_same_site_fdr_lt_0_05": [],
    "nasal_bulk_best_result": [],
}
for gene in locus_table["gene"]:
    gene_rows = candidate.loc[candidate["gene"] == gene].copy()
    numeric_q = pd.to_numeric(
        gene_rows[
            "q_value_bh_frozen_4_gene_x_9_contrast_family"
        ],
        errors="coerce",
    )
    gene_rows["_candidate_q"] = numeric_q
    significant = gene_rows.loc[numeric_q < 0.05]
    same_site = gene_rows.loc[
        gene_rows["same_anatomical_site"].astype(str).str.lower() == "true"
    ]
    same_site_q = pd.to_numeric(
        same_site[
            "q_value_bh_frozen_4_gene_x_9_contrast_family"
        ],
        errors="coerce",
    )
    best = gene_rows.sort_values(
        ["_candidate_q", "p_value"],
        na_position="last",
    ).iloc[0]
    site_label = (
        "same_site"
        if str(best["same_anatomical_site"]).lower() == "true"
        else "site_confounded_or_tissue_state"
    )
    best_text = (
        f"{best['dataset']} | {best['contrast']} | "
        f"log2FC={float(best['log2_fold_change']):.3g}; "
        f"q_candidate={float(best['_candidate_q']):.3g}; "
        f"{site_label}"
    )
    bulk_columns[
        "nasal_bulk_frozen_family_fdr_lt_0_05"
    ].append(int(len(significant)))
    bulk_columns[
        "nasal_bulk_same_site_fdr_lt_0_05"
    ].append(int((same_site_q < 0.05).sum()))
    bulk_columns["nasal_bulk_best_result"].append(best_text)

for column, values in bulk_columns.items():
    locus_table[column] = values
locus_table.to_csv(locus_table_path, sep="\t", index=False)

# Figure 6 source A: every same-site active epithelial-up result, including
# null rows, so the plot does not select only positive findings.
figure_a = enrichment.loc[
    enrichment["same_anatomical_site"].fillna(False).astype(bool)
    & (enrichment["signature_name"] == "inflamed_CD__epithelial__up")
].copy()
figure_a["display_label"] = np.where(
    figure_a["modality"] == "nasal_bulk",
    figure_a["dataset"].astype(str)
    + " | "
    + figure_a["contrast"].astype(str),
    figure_a["celltype"].astype(str)
    + " | "
    + figure_a["contrast"].astype(str),
)
figure_a.to_csv(
    FIGURE_SOURCES / "Figure_6A_epithelial_up_same_site.tsv",
    sep="\t",
    index=False,
)

# Figure 6 source B: pass counts from the complete same-site active family.
active_same_site = enrichment.loc[
    enrichment["same_anatomical_site"].fillna(False).astype(bool)
    & (enrichment["ibd_state"] == "inflamed_CD")
].copy()
figure_b = (
    active_same_site.groupby(
        ["modality", "compartment", "contrast", "signature_name"],
        dropna=False,
    )
    .agg(
        n_tests=("pval", "size"),
        n_direction_concordant=("direction_concordant", "sum"),
        n_primary_pass=("primary_signature_pass", "sum"),
        best_family_q=("q_value_bh_analysis_family", "min"),
        best_global_q=("q_value_bh_all_cross_organ_tests", "min"),
    )
    .reset_index()
)
figure_b.to_csv(
    FIGURE_SOURCES / "Figure_6B_active_signature_pass_counts.tsv",
    sep="\t",
    index=False,
)

# Figure 6 source C: all SH2B3 bulk tests, not only significant tests.
figure_c = candidate.loc[candidate["gene"] == "SH2B3"].copy()
figure_c.to_csv(
    FIGURE_SOURCES / "Figure_6C_SH2B3_bulk_tests.tsv",
    sep="\t",
    index=False,
)

# Figure 6 source D: recurrent leading edges. Restricting the displayed plot
# to the most recurrent genes is presentation only; the full table is saved.
figure_d = leading_edge.loc[
    leading_edge["signature_name"]
    == "inflamed_CD__epithelial__up"
].copy()
figure_d = figure_d.sort_values(
    ["n_primary_pass_rows", "gene"],
    ascending=[False, True],
).head(15)
figure_d.to_csv(
    FIGURE_SOURCES / "Figure_6D_recurrent_epithelial_leading_edge.tsv",
    sep="\t",
    index=False,
)

epithelial_qc = json.loads(
    (
        RESULTS
        / "nasal_epithelial_genomewide_pseudobulk_qc.json"
    ).read_text(encoding="utf-8")
)
immune_qc = json.loads(
    (
        RESULTS
        / "nasal_immune_genomewide_pseudobulk_qc.json"
    ).read_text(encoding="utf-8")
)
cross_qc = json.loads(
    (
        RESULTS / "cross_organ_transcriptomic_qc.json"
    ).read_text(encoding="utf-8")
)

significant_candidate = candidate.loc[
    candidate["frozen_family_fdr_lt_0_05"].fillna(False).astype(bool)
]
gate_summary = {
    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    "project_root": str(ROOT),
    "bulk": {
        "datasets": ["GSE36830", "GSE136825", "GSE179265"],
        "n_prespecified_contrasts": int(
            candidate[["dataset", "contrast"]].drop_duplicates().shape[0]
        ),
        "n_frozen_candidate_tests": int(len(candidate)),
        "n_frozen_family_fdr_lt_0_05": int(
            len(significant_candidate)
        ),
        "significant_rows": significant_candidate[
            [
                "dataset",
                "contrast",
                "gene",
                "log2_fold_change",
                "p_value",
                "q_value_bh_frozen_4_gene_x_9_contrast_family",
                "same_anatomical_site",
            ]
        ].to_dict(orient="records"),
        "same_site_candidate_fdr_hits": int(
            significant_candidate[
                "same_anatomical_site"
            ].fillna(False).astype(bool).sum()
        ),
    },
    "single_cell_genomewide": {
        "epithelial_completed_celltype_contrasts": int(
            epithelial_qc["n_completed_celltype_contrasts"]
        ),
        "immune_completed_celltype_contrasts": int(
            immune_qc["n_completed_celltype_contrasts"]
        ),
        "epithelial_failures": int(epithelial_qc["n_failures"]),
        "immune_failures": int(immune_qc["n_failures"]),
        "candidate_reproduction_tolerance_1e_10": bool(
            epithelial_qc["candidate_only_reproduction"][
                "all_match_tolerance_1e_10"
            ]
            and immune_qc["candidate_only_reproduction"][
                "all_match_tolerance_1e_10"
            ]
        ),
    },
    "cross_organ_signatures": {
        "n_defined": int(len(signature_summary)),
        "n_testable": int(
            signature_summary["fgsea_testable"].astype(bool).sum()
        ),
        "n_enrichment_tests": int(cross_qc["n_enrichment_tests"]),
        "n_primary_signature_pass": int(
            cross_qc["n_primary_signature_pass"]
        ),
        "n_global_fdr_concordant": int(
            cross_qc["n_global_fdr_concordant"]
        ),
        "active_same_site_primary_pass_by_modality": (
            primary.groupby("modality").size().astype(int).to_dict()
        ),
        "uninflamed_same_site_family_fdr_hits": int(
            enrichment.loc[
                enrichment["analysis_family"].str.contains(
                    "uninflamed_same_site_specificity",
                    na=False,
                )
                & enrichment["family_fdr_concordant"]
                .fillna(False)
                .astype(bool)
            ].shape[0]
        ),
    },
    "decision": {
        "main_text_bulk_candidate": (
            "SH2B3 polyp-context upregulation is reportable as "
            "site-confounded directional replication; same-site candidate "
            "tests remain null."
        ),
        "main_text_cross_organ": (
            "Active-CD consensus signatures pass in anatomically matched "
            "nasal bulk and donor-level pseudobulk; uninflamed-CD "
            "specificity families do not pass."
        ),
        "biological_interpretation": (
            "Supports a shared active mucosal inflammatory state, broader "
            "in CRSsNP than CRSwNP; not a proven causal or "
            "atopy-independent gut-to-nose axis."
        ),
        "tier": "B2_enhanced_not_A",
    },
}
(RESULTS / "transcriptomic_gate_summary.json").write_text(
    json.dumps(gate_summary, indent=2),
    encoding="utf-8",
)

print(
    "Transcriptomic deliverables complete:",
    len(main_transcriptomic),
    "main Table 4 rows;",
    len(enrichment),
    "Table S8 rows;",
    len(leading_edge),
    "leading-edge rows.",
)
