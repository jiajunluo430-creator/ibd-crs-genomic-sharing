#!/usr/bin/env python3
"""Fail-fast consistency audit for the major-revision IBD–CRS QDP."""

from __future__ import annotations

import csv
import json
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to audit or write outside the designated F-drive root")


def read_tsv(relative_path: str) -> list[dict[str, str]]:
    with (ROOT / relative_path).open(
        "r", encoding="utf-8-sig", newline=""
    ) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


expected_files = [
    "00_DATA_MANIFEST.md",
    "00_DATA_MANIFEST.tsv",
    "01_COLLISION_AUDIT.md",
    "02_PHASE0_RESULTS.md",
    "03_TIER_DECISION.md",
    "MANUSCRIPT_BLUEPRINT.md",
    "MANUSCRIPT_DRAFT.md",
    "CLAIM_BOUNDARY.md",
    "TARGET_JOURNALS.md",
    "HUMAN_GENOMICS_SUBMISSION_CHECKLIST.md",
    "COVER_LETTER_HUMAN_GENOMICS.md",
    "TITLE_PAGE_HUMAN_GENOMICS.md",
    "FIGURE_LEGENDS.md",
    "FIGURE_QC.md",
    "TABLE_INDEX.md",
    "FINAL_QDP_REPORT.md",
    "ENVIRONMENT.md",
    "requirements.txt",
    "tables/Table_1_dataset_qc_and_heritability.tsv",
    "tables/Table_2_frozen_global_genetic_correlations.tsv",
    "tables/Table_3_integrated_robust_loci.tsv",
    "tables/Table_4_correlation_aware_transcriptomic_robustness.tsv",
    "tables/Table_5_asthma_conditioning_contrast.tsv",
    "tables/Table_S1_all_global_genetic_correlations.tsv",
    "tables/Table_S2_frozen_interval_source_subtype_tests.tsv",
    "tables/Table_S3_frozen_interval_asthma_context.tsv",
    "tables/Table_S4_approximate_shared_credible_sets.tsv",
    "tables/Table_S5_nasal_epithelial_candidate_tests.tsv",
    "tables/Table_S5_nasal_immune_candidate_tests.tsv",
    "tables/Table_S6_nasal_bulk_frozen_candidate_tests.tsv",
    "tables/Table_S7_ibdverse_consensus_signatures.tsv",
    "tables/Table_S8_cross_organ_enrichment_all.tsv",
    "tables/Table_S9_nasal_sc_genomewide_test_registry.tsv",
    "tables/Table_S10_recurrent_primary_leading_edge_genes.tsv",
    "tables/Table_S11_global_rg_precision.tsv",
    "tables/Table_S12_full_interval_genes_grch37.tsv",
    "tables/Table_S13_correlation_aware_transcriptomic_robustness.tsv",
    "tables/Table_S14_size_matched_signature_resampling.tsv",
    "tables/Table_S16_lava_local_genetic_correlations.tsv",
    "tables/Table_S18_lava_overlap_asthma_sensitivity.tsv",
    "results/revision_transcriptomic_robustness_qc.json",
    "results/revision_genetic_precision_audit.json",
    "results/lava/lava_summary.json",
    "results/lava/lava_pair_summary.tsv",
    "results/lava/lava_candidate_interval_results.tsv",
    "data/reference/lava_ukb_v1.1/lava_reference_archive_manifest.tsv",
    "data/reference/lava_ukb_v1.1/lava_reference_entry_manifest.tsv",
    "figures/Figure_1_study_design_and_gate.pdf",
    "figures/Figure_2_global_genetic_correlations.pdf",
    "figures/Figure_3_subtype_and_atopy_locus_context.pdf",
    "figures/Figure_4_representative_local_intervals.pdf",
    "figures/Figure_5_intestinal_functional_triangulation.pdf",
    "figures/Figure_5_intestinal_functional_triangulation.svg",
    "figures/Figure_6_nasal_bulk_and_signature_robustness.pdf",
    "figures/Figure_6_nasal_bulk_and_signature_robustness.svg",
    "figures/graphical_abstract/Graphical_Abstract_Human_Genomics_920x300_v5_vector.svg",
    "figures/supplementary/Figure_S1_heritability_audit.pdf",
    "figures/supplementary/Figure_S2_coloc_prior_robustness.pdf",
    "figures/supplementary/Figure_S3_lava_local_genetic_correlation.pdf",
    "figures/supplementary/Figure_S3_lava_local_genetic_correlation.svg",
    "figures/supplementary/Figure_S4_nasal_bulk_landscapes.pdf",
    "figures/supplementary/Figure_S4_nasal_bulk_landscapes.svg",
    "figures/supplementary/Figure_S5_nasal_single_cell_atlas.pdf",
    "figures/supplementary/Figure_S5_nasal_single_cell_atlas.svg",
    "figures/qc/submission_visual_v2/illustrator_open_qc.json",
    "outputs/revision_audit/FIGURE_REVISION_AUDIT.tsv",
    "outputs/revision_audit/MAIN_FIGURES_CONTACT_SHEET.png",
    "outputs/revision_audit/SUPPLEMENTARY_FIGURES_CONTACT_SHEET.png",
]
missing_or_empty = [
    relative
    for relative in expected_files
    if not (ROOT / relative).is_file() or (ROOT / relative).stat().st_size == 0
]
require(not missing_or_empty, f"Missing/empty deliverables: {missing_or_empty}")

manifest = read_tsv("00_DATA_MANIFEST.tsv")
local_rows = [row for row in manifest if row["record_type"] == "local_file"]
require(len(local_rows) == 30, f"Expected 30 verified local files, found {len(local_rows)}")
require(
    all(row["access_status"].startswith("VERIFIED_") for row in local_rows),
    "Every local-file manifest row must have a VERIFIED_* status",
)
require(
    all(row["local_relpath"] and not Path(row["local_relpath"]).is_absolute()
        for row in local_rows),
    "Manifest local paths must be non-empty project-relative paths",
)
psoriasis_rows = [
    row for row in local_rows if row["resource_id"] == "GSE13355_SERIES_MATRIX"
]
require(
    len(psoriasis_rows) == 1
    and psoriasis_rows[0]["sha256"].upper()
    == "087043C4A620828D65F3055840BE9DE25BD31306D5CAF018AE28CE5D18DE6194",
    "Paired psoriasis control provenance changed",
)

h2_rows = [
    row for row in read_tsv("results/ldsc_h2_results.tsv")
    if row["mode"] == "n_eff_primary"
]
core_h2_ids = {
    "IBD_GCST004131",
    "CD_GCST004132",
    "UC_GCST004133",
    "CRS_FINNGEN_R12_J10_CHRONSINUSITIS",
    "CRSWNP_META_GCST90652531",
}
core_h2 = [row for row in h2_rows if row["dataset_id"] in core_h2_ids]
require(len(core_h2) == 5, "The five core h2 rows are incomplete")
require(all(float(row["h2_z"]) > 8 for row in core_h2), "Core h2 Z must remain >8")

rg_rows = [
    row for row in read_tsv("results/ldsc_rg_results.tsv")
    if row["mode"] == "n_eff_primary" and row["family"] == "core_global_six"
]
require(len(rg_rows) == 6, f"Expected six core global rg rows, found {len(rg_rows)}")
require(all(row["analysis_status"] == "OK" for row in rg_rows), "Core rg contains failure")
require(
    all(row["fdr_significant"].lower() == "false" for row in rg_rows),
    "A core rg unexpectedly became FDR-significant",
)

intervals = read_tsv("results/robust_interval_registry.tsv")
require(len(intervals) == 4, f"Expected four distinct robust intervals, found {len(intervals)}")
require(
    {row["core_top_snp"] for row in intervals}
    == {"rs1847472", "rs3184504", "rs17293632", "rs1170445"},
    "Core candidate lead set changed",
)

r_validation = read_tsv("results/coloc_r_validation.tsv")
require(len(r_validation) == 7, "Expected seven R coloc validation rows")
require(
    all(row["numeric_match"].lower() == "true" for row in r_validation),
    "At least one R coloc result no longer matches",
)
require(
    max(float(row["absolute_PP4_difference"]) for row in r_validation) <= 1e-6,
    "R/Python PP4 difference exceeds tolerance",
)

source_rows = read_tsv("results/robust_interval_validation.tsv")
require(len(source_rows) == 72, f"Expected 72 source/subtype tests, found {len(source_rows)}")
require(all(row["availability"] == "READY" for row in source_rows), "Source test is incomplete")

nasal_counts: dict[str, dict[str, int]] = {}
for compartment in ("epithelial", "immune"):
    rows = read_tsv(f"results/nasal_{compartment}_candidate_pseudobulk_tests.tsv")
    numeric_q = [
        float(row["q_value_bh_all_candidate_tests"])
        for row in rows
        if row["q_value_bh_all_candidate_tests"] not in {"", "NA"}
    ]
    nasal_counts[compartment] = {
        "rows": len(rows),
        "numeric_tests": len(numeric_q),
        "fdr_significant": sum(value < 0.05 for value in numeric_q),
    }
require(nasal_counts["epithelial"] == {"rows": 56, "numeric_tests": 26, "fdr_significant": 0},
        "Epithelial candidate-test registry changed")
require(nasal_counts["immune"] == {"rows": 40, "numeric_tests": 12, "fdr_significant": 0},
        "Immune candidate-test registry changed")

bulk_rows = read_tsv("results/nasal_bulk_frozen_candidate_tests.tsv")
bulk_numeric = [
    row for row in bulk_rows
    if row["q_value_bh_frozen_4_gene_x_9_contrast_family"] not in {"", "NA"}
]
bulk_fdr = [
    row for row in bulk_numeric
    if float(row["q_value_bh_frozen_4_gene_x_9_contrast_family"]) < 0.05
]
require(len(bulk_rows) == 36, f"Expected 36 frozen nasal bulk tests, found {len(bulk_rows)}")
require(len(bulk_fdr) == 2, f"Expected two frozen-family nasal bulk hits, found {len(bulk_fdr)}")
require(
    all(row["gene"] == "SH2B3" and row["same_anatomical_site"].lower() == "false"
        for row in bulk_fdr),
    "Nasal bulk hit identity or anatomical-site boundary changed",
)

transcriptomic = json.loads(
    (ROOT / "results/revision_transcriptomic_robustness_qc.json").read_text(
        encoding="utf-8"
    )
)
strict = {row["ibd_state"]: row for row in transcriptomic["strict_overall"]}
camera = {
    row["ibd_state"]: row for row in transcriptomic["camera_strict_overall"]
}
paired = transcriptomic["paired_resampling_summary"][0]
require(transcriptomic["n_gene_set_failures"] == 0, "Correlation-aware tests contain failures")
require(
    strict["inflamed_CD"]["n_tests"] == 102
    and strict["inflamed_CD"]["n_pass"] == 1
    and strict["uninflamed_CD"]["n_tests"] == 75
    and strict["uninflamed_CD"]["n_pass"] == 0,
    "Primary fry robustness counts changed",
)
require(
    camera["inflamed_CD"]["n_pass"] == 0
    and camera["uninflamed_CD"]["n_pass"] == 0,
    "Competitive camera robustness counts changed",
)
require(
    paired["n_resamples"] == 1000
    and paired["proportion_exact_mcnemar_p_lt_0_05"] == 0,
    "Size-matched activity-specificity result changed",
)
psoriasis_strict = [
    row for row in transcriptomic["strict_counts_by_modality"]
    if row["ibd_state"] == "inflamed_CD"
]
require(
    transcriptomic["gse13355"]["n_complete_pairs"] == 58,
    "Paired psoriasis sample count changed",
)

genetic = json.loads(
    (ROOT / "results/revision_genetic_precision_audit.json").read_text(
        encoding="utf-8"
    )
)
require(genetic["global_precision"]["n_core_pairs"] == 6, "Global precision rows changed")
mde_low, mde_high = genetic["global_precision"]["mde80_range"]
require(0.139 <= mde_low <= 0.141 and 0.198 <= mde_high <= 0.200,
        "Global-rg precision range changed")
require(
    genetic["interval_genes"]["n_rows"] == 111
    and genetic["interval_genes"]["n_intervals"] == 4
    and genetic["interval_genes"]["contains_cdh1_chr16"],
    "Complete interval-gene audit changed",
)
require(
    genetic["zfp90_egene_audit"]["n_supported_rows"] == 113
    and genetic["zfp90_egene_audit"]["all_exact_symbol_match"],
    "ZFP90 eGene audit changed",
)
require(
    genetic["ukb_local_validation"]["n_ukb_interval_exposure_tests"] == 12
    and genetic["ukb_local_validation"]["n_strong_ukb_tests"] == 0,
    "UK Biobank broad-CRS local check changed",
)

sc_genomewide = json.loads(
    (ROOT / "results/transcriptomic_gate_summary.json").read_text(encoding="utf-8")
)["single_cell_genomewide"]
require(
    sc_genomewide["epithelial_completed_celltype_contrasts"] == 19
    and sc_genomewide["immune_completed_celltype_contrasts"] == 48
    and sc_genomewide["epithelial_failures"] == 0
    and sc_genomewide["immune_failures"] == 0,
    "Genome-wide single-cell reproduction/QC changed",
)

major_stems = [
    "Figure_1_study_design_and_gate",
    "Figure_2_global_genetic_correlations",
    "Figure_3_subtype_and_atopy_locus_context",
    "Figure_4_representative_local_intervals",
    "Figure_5_intestinal_functional_triangulation",
    "Figure_6_nasal_bulk_and_signature_robustness",
]
figure_qc: dict[str, bool] = {}
for stem in major_stems:
    vector = json.loads(
        (ROOT / f"figures/{stem}.vector_qc.json").read_text(
            encoding="utf-8-sig"
        )
    )
    figure_qc[f"{stem}_vector"] = bool(vector["overall_passed"])
for stem in (
    "Figure_S1_heritability_audit",
    "Figure_S2_coloc_prior_robustness",
    "Figure_S3_lava_local_genetic_correlation",
    "Figure_S4_nasal_bulk_landscapes",
    "Figure_S5_nasal_single_cell_atlas",
):
    vector = json.loads(
        (ROOT / f"figures/supplementary/{stem}.vector_qc.json").read_text(
            encoding="utf-8-sig"
        )
    )
    figure_qc[f"{stem}_vector"] = bool(vector["overall_passed"])
illustrator_batch = json.loads(
    (
        ROOT
        / "figures/qc/submission_visual_v2/illustrator_open_qc.json"
    ).read_text(encoding="utf-8-sig")
)
require(
    len(illustrator_batch) == 11,
    f"Expected 11 Illustrator-open checks, found {len(illustrator_batch)}",
)
require(
    all(
        row["Passed"]
        and row["TextFrames"] > 0
        and row["PlacedItems"] == 0
        and row["RasterItems"] == 0
        for row in illustrator_batch
    ),
    "At least one final figure failed Illustrator live-text/no-raster QC",
)
figure_qc["illustrator_batch_11_figures"] = True
graphical_abstract_vector = json.loads(
    (
        ROOT
        / "figures/qc/major_revision/"
        "Graphical_Abstract_v5_vector.vector_qc.json"
    ).read_text(encoding="utf-8-sig")
)
figure_qc["graphical_abstract_vector"] = bool(
    graphical_abstract_vector["overall_passed"]
)
graphical_abstract_illustrator = json.loads(
    (
        ROOT
        / "figures/qc/major_revision/"
        "Graphical_Abstract_v5_vector.illustrator_qc.json"
    ).read_text(encoding="utf-8-sig")
)
figure_qc["graphical_abstract_illustrator"] = bool(
    graphical_abstract_illustrator["Passed"]
    and graphical_abstract_illustrator["TextFrames"] > 0
    and graphical_abstract_illustrator["PlacedItems"] == 0
    and graphical_abstract_illustrator["RasterItems"] == 0
)
require(all(figure_qc.values()), f"At least one vector/Illustrator QC failed: {figure_qc}")

asthma_contrast = read_tsv("tables/Table_5_asthma_conditioning_contrast.tsv")
require(len(asthma_contrast) == 5, "Table 5 must contain five contrast rows")
contrast_by_key = {
    (row["region"], row["phenotype_pair"]): row
    for row in asthma_contrast
}
expected_change = {
    ("SMAD3 candidate block", "UC–CRSwNP"): -93.170296,
    ("SMAD3 candidate block", "IBD–CRSwNP"): -61.483789,
    ("SMAD3 candidate block", "CD–CRSwNP"): -39.368938,
    ("chr10 discovery block", "CD–CRSwNP"): -1.103566,
    ("chr10 discovery block", "IBD–CRSwNP"): 13.368431,
}
require(
    set(contrast_by_key) == set(expected_change),
    "Table 5 row identities changed",
)
for key, expected_value in expected_change.items():
    observed = float(contrast_by_key[key]["abs_rho_change_pct_vs_primary"])
    require(
        abs(observed - expected_value) < 1e-6,
        f"Table 5 attenuation value changed for {key}: {observed}",
    )

sensitivity_rows = read_tsv(
    "tables/Table_S18_lava_overlap_asthma_sensitivity.tsv"
)
candidate_sensitivity = [
    row
    for row in sensitivity_rows
    if row["analysis_family"] == "candidate_targeted_secondary_family"
]
discovery_sensitivity = [
    row
    for row in sensitivity_rows
    if row["analysis_family"] == "genomewide_discovery_selected_rows"
]
candidate_estimable = [
    row
    for row in candidate_sensitivity
    if row["asthma_conditioned_pcor"] not in {"", "NA"}
]
require(
    len(candidate_sensitivity) == 10
    and len(candidate_estimable) == 8
    and sum(
        row["significant_asthma_conditioned_within_family"].lower() == "true"
        for row in candidate_estimable
    )
    == 0,
    "Candidate asthma-conditioned result is not 0/8 estimable with two unavailable",
)
require(
    len(discovery_sensitivity) == 5
    and sum(
        row["significant_asthma_conditioned_within_family"].lower() == "true"
        for row in discovery_sensitivity
    )
    == 3,
    "Discovery asthma-conditioned result is not 3/5 retained",
)

figure_revision = read_tsv("outputs/revision_audit/FIGURE_REVISION_AUDIT.tsv")
require(
    len(figure_revision) == 11
    and all(row["changed_from_baseline"].lower() == "true" for row in figure_revision),
    "All 11 final figures must differ from the frozen pre-revision hashes",
)

lava = json.loads(
    (ROOT / "results/lava/lava_summary.json").read_text(encoding="utf-8")
)
require(lava["verified"], "LAVA summary is not marked verified")
require(lava["lava_version"] == "0.1.5", "Unexpected LAVA version")
require(lava["core_pairs"] == 6, "LAVA did not cover the six core pairs")
require(lava["standard_loci_per_pair"] == 2495, "Unexpected LAVA locus definition")
require(lava["bivariate_tests_core_family"] > 0, "No LAVA bivariate test was completed")
require(
    lava["technical_outcome_rows"] >= 0,
    "LAVA technical outcome count is invalid",
)

tier_text = (ROOT / "03_TIER_DECISION.md").read_text(encoding="utf-8")
require("Current tier: `B`" in tier_text, "Tier report is not B")
require("| B | MET |" in tier_text, "B gate is not recorded as MET")
require("| A | NOT MET |" in tier_text, "A-tier boundary is missing")

audit = {
    "generated_utc": datetime.now(timezone.utc).isoformat(),
    "project_root": str(ROOT),
    "status": "PASS",
    "tier": "B2_conservative",
    "expected_deliverables_checked": len(expected_files),
    "verified_local_manifest_rows": len(local_rows),
    "core_h2_rows_z_gt_8": len(core_h2),
    "core_global_rg_rows": len(rg_rows),
    "core_global_rg_fdr_significant": 0,
    "global_rg_mde80_range": [mde_low, mde_high],
    "distinct_candidate_intervals": len(intervals),
    "r_coloc_validation_rows": len(r_validation),
    "source_subtype_tests": len(source_rows),
    "ukb_broad_crs_strong_local_checks": "0/12",
    "nasal_candidate_tests": nasal_counts,
    "nasal_bulk_frozen_tests": {
        "rows": len(bulk_rows),
        "fdr_significant": len(bulk_fdr),
        "same_site_fdr_significant": 0,
    },
    "correlation_aware_transcriptomics": {
        "strict_fry_active": "1/102",
        "strict_fry_uninflamed": "0/75",
        "strict_camera_active": "0/102",
        "strict_camera_uninflamed": "0/75",
        "size_matched_paired_p_lt_0_05": "0/1000",
        "psoriasis_complete_pairs": transcriptomic["gse13355"]["n_complete_pairs"],
    },
    "single_cell_genomewide": sc_genomewide,
    "lava_local_rg": lava,
    "figure_qc": figure_qc,
}
(ROOT / "results" / "deliverable_qa.json").write_text(
    json.dumps(audit, indent=2) + "\n", encoding="utf-8"
)
print(json.dumps(audit, indent=2))
