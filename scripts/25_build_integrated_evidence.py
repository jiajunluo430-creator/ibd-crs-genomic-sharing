#!/usr/bin/env python3
"""Build frozen-locus evidence matrices and manuscript tables."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd


PROJECT_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if str(PROJECT_ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive project root")

RESULTS = PROJECT_ROOT / "results"
TABLES = PROJECT_ROOT / "tables"
TABLES.mkdir(parents=True, exist_ok=True)

INTERVAL_TO_GENE = {
    "L1_chr6_90441289_91511673": "BACH2",
    "L2_chr12_111384608_112384608": "SH2B3",
    "L3_chr15_66942596_67942596": "SMAD3",
    "L4_chr16_68069645_69091230": "ZFP90",
}
OUTCOME_COLUMNS = {
    "broad_CRS_FinnGen": "n_strong_broad_crs_finngen",
    "CRSwNP_meta": "n_strong_crswnp_meta",
    "CRSsNP_meta": "n_strong_crssnp_meta",
    "nasal_polyp_FinnGen": "n_strong_nasal_polyp_finngen",
    "broad_CRS_UKB": "n_strong_broad_crs_ukb",
    "asthma_meta": "n_strong_ibd_asthma",
}


def read_tsv(name: str) -> pd.DataFrame:
    return pd.read_csv(RESULTS / name, sep="\t")


def bool_series(series: pd.Series) -> pd.Series:
    if series.dtype == bool:
        return series
    return series.astype(str).str.lower().isin({"true", "1", "yes"})


registry = read_tsv("robust_interval_registry.tsv")
variants = read_tsv("frozen_lead_variant_annotation.tsv")
validation = read_tsv("robust_interval_validation.tsv")
atopy = read_tsv("atopy_locus_specificity.tsv")
credible = read_tsv("approximate_shared_credible_sets.tsv")
dge = read_tsv("ibdverse_candidate_dge.tsv")
sceqtl = read_tsv("ibdverse_candidate_sceqtl_coloc.tsv")
h2 = read_tsv("ldsc_h2_results.tsv")
rg = read_tsv("ldsc_rg_results.tsv")

registry["gene"] = registry["interval_id"].map(INTERVAL_TO_GENE)
matrix = registry.merge(
    variants[
        [
            "interval_id",
            "most_severe_consequence",
            "protein_coding_consequence_terms",
            "amino_acid_changes_all_vep_alleles",
            "regulatory_biotypes",
            "annotation_status",
        ]
    ],
    on="interval_id",
    how="left",
)

strong_counts = (
    validation.assign(is_strong=validation["classification"].eq("STRONG"))
    .groupby(["interval_id", "outcome_label"], as_index=False)["is_strong"]
    .sum()
)
strong_wide = strong_counts.pivot(
    index="interval_id", columns="outcome_label", values="is_strong"
).fillna(0)
strong_wide = strong_wide.rename(columns=OUTCOME_COLUMNS)
matrix = matrix.merge(
    strong_wide.reset_index(),
    on="interval_id",
    how="left",
)
for column in OUTCOME_COLUMNS.values():
    if column not in matrix:
        matrix[column] = 0
    matrix[column] = matrix[column].fillna(0).astype(int)

atopy_sub = atopy[
    atopy["sinonasal_label"].isin(
        ["broad_CRS_FinnGen", "CRSwNP_meta", "CRSsNP_meta", "nasal_polyp_FinnGen"]
    )
].copy()
for label, prefix in {
    "broad_CRS_FinnGen": "broad_crs_asthma",
    "CRSwNP_meta": "crswnp_asthma",
    "CRSsNP_meta": "crssnp_asthma",
    "nasal_polyp_FinnGen": "nasal_polyp_asthma",
}.items():
    subset = atopy_sub[atopy_sub["sinonasal_label"].eq(label)][
        [
            "interval_id",
            "n_common_snps",
            "PP.H4.abf",
            "PP4_over_PP3_plus_PP4",
            "direction_concordant",
            "classification",
        ]
    ].rename(
        columns={
            "n_common_snps": f"{prefix}_n_common_snps",
            "PP.H4.abf": f"{prefix}_pp4",
            "PP4_over_PP3_plus_PP4": f"{prefix}_conditional_pp4",
            "direction_concordant": f"{prefix}_direction_concordant",
            "classification": f"{prefix}_classification",
        }
    )
    matrix = matrix.merge(subset, on="interval_id", how="left")

matrix["matched_sinonasal_asthma_label"] = np.where(
    matrix["gene"].eq("SH2B3"),
    "broad_CRS_FinnGen",
    "CRSwNP_meta",
)
for output_suffix, broad_column, polyp_column in [
    (
        "n_common_snps",
        "broad_crs_asthma_n_common_snps",
        "crswnp_asthma_n_common_snps",
    ),
    ("pp4", "broad_crs_asthma_pp4", "crswnp_asthma_pp4"),
    (
        "pp4_over_pp3_plus_pp4",
        "broad_crs_asthma_conditional_pp4",
        "crswnp_asthma_conditional_pp4",
    ),
    (
        "direction_concordant",
        "broad_crs_asthma_direction_concordant",
        "crswnp_asthma_direction_concordant",
    ),
    (
        "classification",
        "broad_crs_asthma_classification",
        "crswnp_asthma_classification",
    ),
]:
    matrix[f"matched_sinonasal_asthma_{output_suffix}"] = np.where(
        matrix["gene"].eq("SH2B3"),
        matrix[broad_column],
        matrix[polyp_column],
    )

credible["interval_id"] = credible["chrom"].map(
    {
        6: "L1_chr6_90441289_91511673",
        12: "L2_chr12_111384608_112384608",
        15: "L3_chr15_66942596_67942596",
        16: "L4_chr16_68069645_69091230",
    }
)
credible_in_cs = credible[bool_series(credible["in_shared_cs95"])].copy()
credible_summary = (
    credible_in_cs.groupby("interval_id", as_index=False)
    .agg(
        approximate_shared_cs95_size_min=("shared_rank", "count"),
        approximate_shared_cs95_top_snp=("snp", "first"),
    )
)
# Multiple core phenotype pairs can exist at one physical interval. Derive the
# pair-specific credible-set sizes before taking their range.
pair_cs = (
    credible_in_cs.groupby(["interval_id", "pair_id", "region_id"], as_index=False)
    .agg(
        approximate_shared_cs95_size=("snp", "nunique"),
        approximate_shared_top_posterior=("shared_abf_posterior", "max"),
    )
)
pair_cs_summary = pair_cs.groupby("interval_id", as_index=False).agg(
    approximate_shared_cs95_size_min=("approximate_shared_cs95_size", "min"),
    approximate_shared_cs95_size_max=("approximate_shared_cs95_size", "max"),
    approximate_shared_top_posterior_max=(
        "approximate_shared_top_posterior",
        "max",
    ),
)
matrix = matrix.merge(pair_cs_summary, on="interval_id", how="left")

dge_full = dge[dge["cohort"].eq("Full")].copy()
dge_full_sig = dge_full[
    pd.to_numeric(dge_full["qvalue_bh_allcelltypes"], errors="coerce") < 0.05
]
dge_rows: list[dict[str, object]] = []
for gene in INTERVAL_TO_GENE.values():
    gene_all = dge_full[dge_full["gene_symbol"].eq(gene)].copy()
    gene_sig = dge_full_sig[dge_full_sig["gene_symbol"].eq(gene)].copy()
    if len(gene_all):
        top = gene_all.sort_values("pvalue").iloc[0]
        top_text = (
            f"{top['contrast']} | {top['cell_label']} | "
            f"log2FC={top['log2fc']:.3g}; P={top['pvalue']:.3g}"
        )
    else:
        top_text = "not present or pre-filtered"
    dge_rows.append(
        {
            "gene": gene,
            "ibdverse_dge_full_rows": len(gene_all),
            "ibdverse_dge_q_all_lt_0_05": len(gene_sig),
            "ibdverse_dge_top_result": top_text,
        }
    )
matrix = matrix.merge(pd.DataFrame(dge_rows), on="gene", how="left")

sceqtl["orthogonal_frozen_interval_support"] = bool_series(
    sceqtl["orthogonal_frozen_interval_support"]
)
sceqtl_strong = sceqtl[sceqtl["orthogonal_frozen_interval_support"]].copy()
sceqtl_rows: list[dict[str, object]] = []
for interval_id, gene in INTERVAL_TO_GENE.items():
    subset = sceqtl_strong[sceqtl_strong["interval_id"].eq(interval_id)]
    sceqtl_rows.append(
        {
            "interval_id": interval_id,
            "ibdverse_sceqtl_strong_rows": len(subset),
            "ibdverse_sceqtl_unique_gwas_leads": subset["gwas_lead"].nunique(),
            "ibdverse_sceqtl_unique_eqtl_leads": subset["qtl_lead"].nunique(),
            "ibdverse_sceqtl_tissues": ";".join(
                sorted(subset["tissue"].dropna().astype(str).unique())
            ),
            "ibdverse_sceqtl_celltypes_n": subset["cell_type"].nunique(),
            "ibdverse_sceqtl_max_pp4": (
                subset["PP.H4.abf"].max() if len(subset) else np.nan
            ),
        }
    )
matrix = matrix.merge(pd.DataFrame(sceqtl_rows), on="interval_id", how="left")


def attach_nasal(compartment: str, frame: pd.DataFrame) -> pd.DataFrame:
    tests_path = RESULTS / f"nasal_{compartment}_candidate_pseudobulk_tests.tsv"
    if not tests_path.exists() or tests_path.stat().st_size == 0:
        for suffix in [
            "tested_rows",
            "same_site_fdr_lt_0_05",
            "all_fdr_lt_0_05",
            "best_same_site_result",
        ]:
            frame[f"nasal_{compartment}_{suffix}"] = (
                0 if suffix != "best_same_site_result" else "pending"
            )
        return frame
    tests = pd.read_csv(tests_path, sep="\t")
    if tests.empty:
        return frame
    tests["same_anatomical_site"] = bool_series(tests["same_anatomical_site"])
    q_column = "q_value_bh_all_candidate_tests"
    rows: list[dict[str, object]] = []
    for gene in INTERVAL_TO_GENE.values():
        subset = tests[tests["gene"].eq(gene)].copy()
        numeric_q = pd.to_numeric(subset[q_column], errors="coerce")
        same = subset[subset["same_anatomical_site"]].copy()
        same_q = pd.to_numeric(same[q_column], errors="coerce")
        if same_q.notna().any():
            top = same.loc[same_q.idxmin()]
            top_text = (
                f"{top['contrast']} | {top['celltype']} | "
                f"log2FC={top['log2_fold_change']:.3g}; "
                f"q={top[q_column]:.3g}"
            )
        else:
            top_text = "not testable"
        rows.append(
            {
                "gene": gene,
                f"nasal_{compartment}_tested_rows": int(numeric_q.notna().sum()),
                f"nasal_{compartment}_same_site_fdr_lt_0_05": int(
                    (same_q < 0.05).sum()
                ),
                f"nasal_{compartment}_all_fdr_lt_0_05": int(
                    (numeric_q < 0.05).sum()
                ),
                f"nasal_{compartment}_best_same_site_result": top_text,
            }
        )
    return frame.merge(pd.DataFrame(rows), on="gene", how="left")


matrix = attach_nasal("epithelial", matrix)
matrix = attach_nasal("immune", matrix)

matrix["atopy_context_interpretation"] = np.select(
    [
        matrix["crswnp_asthma_classification"].eq("STRONG_ATOPY_SHARING"),
        matrix["crssnp_asthma_classification"].eq("STRONG_ATOPY_SHARING"),
    ],
    [
        "Plausible: CRSwNP signal is compatible with general asthma/atopy sharing",
        "Plausible: CRSsNP signal is compatible with general asthma/atopy sharing",
    ],
    default=(
        "Plausible: no single-causal asthma sharing detected; "
        "formal atopy independence is unproven"
    ),
)
matrix["source_validation_interpretation"] = np.where(
    matrix["n_strong_broad_crs_ukb"].gt(0),
    "Verified numeric: UKB local support; overlapping source, not independent",
    (
        "Verified numeric: no strong UKB support; low h2/power and phenotype "
        "heterogeneity prevent a biological-failure interpretation"
    ),
)
matrix["manuscript_role"] = matrix["gene"].map(
    {
        "BACH2": (
            "Plausible context locus: CRSwNP-weighted immune signal, but strongly "
            "asthma-compatible"
        ),
        "SH2B3": (
            "Plausible subtype contrast: broad CRS/CRSsNP sharing without "
            "single-causal asthma support"
        ),
        "SMAD3": (
            "Plausible context locus: sharply localized CRSwNP signal, but "
            "strongly asthma-compatible"
        ),
        "ZFP90": (
            "Plausible lead locus: UC/CRSwNP-weighted, no strong asthma sharing, "
            "and IBDverse sc-eQTL triangulation"
        ),
    }
)
matrix["claim_boundary"] = (
    "Verified numeric local sharing under a single-causal ABF model; gene and "
    "mechanism assignments remain plausible, not causal."
)

ordered_columns = [
    "interval_id",
    "gene",
    "chrom",
    "start",
    "end",
    "core_top_snp",
    "core_top_snp_bp",
    "most_severe_consequence",
    "regulatory_biotypes",
    "supporting_core_pairs",
    "n_supporting_pair_regions",
    "maximum_core_PP4",
    "n_strong_broad_crs_finngen",
    "n_strong_crswnp_meta",
    "n_strong_crssnp_meta",
    "n_strong_nasal_polyp_finngen",
    "n_strong_broad_crs_ukb",
    "n_strong_ibd_asthma",
    "broad_crs_asthma_pp4",
    "broad_crs_asthma_conditional_pp4",
    "broad_crs_asthma_classification",
    "crswnp_asthma_pp4",
    "crswnp_asthma_conditional_pp4",
    "crswnp_asthma_classification",
    "crssnp_asthma_pp4",
    "crssnp_asthma_conditional_pp4",
    "crssnp_asthma_classification",
    "matched_sinonasal_asthma_label",
    "matched_sinonasal_asthma_n_common_snps",
    "matched_sinonasal_asthma_pp4",
    "matched_sinonasal_asthma_pp4_over_pp3_plus_pp4",
    "matched_sinonasal_asthma_direction_concordant",
    "matched_sinonasal_asthma_classification",
    "approximate_shared_cs95_size_min",
    "approximate_shared_cs95_size_max",
    "approximate_shared_top_posterior_max",
    "ibdverse_dge_q_all_lt_0_05",
    "ibdverse_dge_top_result",
    "ibdverse_sceqtl_strong_rows",
    "ibdverse_sceqtl_unique_gwas_leads",
    "ibdverse_sceqtl_unique_eqtl_leads",
    "ibdverse_sceqtl_tissues",
    "ibdverse_sceqtl_celltypes_n",
    "ibdverse_sceqtl_max_pp4",
    "nasal_epithelial_same_site_fdr_lt_0_05",
    "nasal_epithelial_best_same_site_result",
    "nasal_immune_same_site_fdr_lt_0_05",
    "nasal_immune_best_same_site_result",
    "atopy_context_interpretation",
    "source_validation_interpretation",
    "manuscript_role",
    "claim_boundary",
]
for column in ordered_columns:
    if column not in matrix:
        matrix[column] = np.nan
matrix = matrix[ordered_columns].sort_values(["chrom", "start"])

matrix.to_csv(
    RESULTS / "interval_evidence_matrix.tsv",
    sep="\t",
    index=False,
    na_rep="NA",
)
matrix.to_csv(
    TABLES / "Table_3_integrated_robust_loci.tsv",
    sep="\t",
    index=False,
    na_rep="NA",
)

primary_h2 = h2[h2["mode"].eq("n_eff_primary")].copy()
primary_h2[
    [
        "dataset_id",
        "phenotype",
        "role",
        "ancestry",
        "n_cases",
        "n_controls",
        "n_ldsc_snps",
        "h2_observed",
        "h2_se",
        "h2_z",
        "intercept",
        "h2_z_ge_4",
        "evidence_use",
    ]
].to_csv(
    TABLES / "Table_1_dataset_qc_and_heritability.tsv",
    sep="\t",
    index=False,
    na_rep="NA",
)

primary_rg = rg[rg["mode"].eq("n_eff_primary")].copy()
rg_columns = [
    "pair_id",
    "family",
    "trait1_id",
    "trait2_id",
    "role",
    "rg",
    "se",
    "p",
    "q_bh_family",
    "fdr_significant",
    "cross_trait_intercept",
    "cross_trait_intercept_se",
    "overlap_assumption",
]
primary_rg[primary_rg["family"].eq("core_global_six")][rg_columns].to_csv(
    TABLES / "Table_2_frozen_global_genetic_correlations.tsv",
    sep="\t",
    index=False,
    na_rep="NA",
)
primary_rg[rg_columns].to_csv(
    TABLES / "Table_S1_all_global_genetic_correlations.tsv",
    sep="\t",
    index=False,
    na_rep="NA",
)
validation.to_csv(
    TABLES / "Table_S2_frozen_interval_source_subtype_tests.tsv",
    sep="\t",
    index=False,
    na_rep="NA",
)
atopy.to_csv(
    TABLES / "Table_S3_frozen_interval_asthma_context.tsv",
    sep="\t",
    index=False,
    na_rep="NA",
)
pair_cs.to_csv(
    TABLES / "Table_S4_approximate_shared_credible_sets.tsv",
    sep="\t",
    index=False,
    na_rep="NA",
)
for compartment in ("epithelial", "immune"):
    nasal_path = RESULTS / f"nasal_{compartment}_candidate_pseudobulk_tests.tsv"
    if nasal_path.exists() and nasal_path.stat().st_size:
        pd.read_csv(nasal_path, sep="\t").to_csv(
            TABLES / f"Table_S5_nasal_{compartment}_candidate_tests.tsv",
            sep="\t",
            index=False,
            na_rep="NA",
        )

summary = {
    "n_intervals": int(len(matrix)),
    "intervals": matrix[
        [
            "interval_id",
            "gene",
            "n_strong_broad_crs_finngen",
            "n_strong_crswnp_meta",
            "n_strong_crssnp_meta",
            "n_strong_nasal_polyp_finngen",
            "n_strong_broad_crs_ukb",
            "crswnp_asthma_classification",
            "ibdverse_sceqtl_strong_rows",
            "nasal_epithelial_same_site_fdr_lt_0_05",
            "nasal_immune_same_site_fdr_lt_0_05",
        ]
    ].to_dict(orient="records"),
    "interpretation": (
        "The matrix integrates prespecified data layers without converting "
        "overlapping cohorts, related IBD phenotypes, or repeated cell strata "
        "into independent replication."
    ),
    "claim_boundary": (
        "Locus evidence supports tier B2. It does not establish causality, "
        "atopy independence, or a directional gut-to-nose axis."
    ),
}
(RESULTS / "interval_evidence_matrix_summary.json").write_text(
    json.dumps(summary, indent=2),
    encoding="utf-8",
)

print(f"WROTE {RESULTS / 'interval_evidence_matrix.tsv'}")
print(f"WROTE manuscript tables under {TABLES}")
