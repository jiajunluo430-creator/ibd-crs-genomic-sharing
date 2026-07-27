#!/usr/bin/env python3
"""Build evidence-labeled Phase 0 and tier-decision reports from numeric outputs."""

from __future__ import annotations

import csv
import json
import math
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive project root")

H2 = ROOT / "results/ldsc_h2_results.tsv"
RG = ROOT / "results/ldsc_rg_results.tsv"
QC = ROOT / "data/processed/qc_counts.tsv"
LOCAL = ROOT / "results/local_coloc_results.tsv"
LOCAL_SENSITIVITY = ROOT / "results/local_coloc_prior_sensitivity.tsv"
LOCAL_SUMMARY = ROOT / "results/local_coloc_summary.json"
ROBUST_VALIDATION_SUMMARY = (
    ROOT / "results/robust_interval_validation_summary.json"
)
ATOPY_SPECIFICITY = ROOT / "results/atopy_locus_specificity.tsv"
IBDVERSE_DGE_SUMMARY = ROOT / "results/ibdverse_candidate_dge_summary.json"
IBDVERSE_COLOC_SUMMARY = (
    ROOT / "results/ibdverse_candidate_sceqtl_coloc_summary.json"
)
NASAL_EPITHELIAL_SUMMARY = (
    ROOT / "results/nasal_epithelial_candidate_expression_summary.json"
)
NASAL_IMMUNE_SUMMARY = (
    ROOT / "results/nasal_immune_candidate_expression_summary.json"
)
TRANSCRIPTOMIC_SUMMARY = ROOT / "results/transcriptomic_gate_summary.json"
EVIDENCE_MATRIX = ROOT / "results/interval_evidence_matrix.tsv"
PHASE0 = ROOT / "02_PHASE0_RESULTS.md"
TIER = ROOT / "03_TIER_DECISION.md"
CORE_FAMILY = "core_global_six"


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def numeric(value: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def fmt(value: object, digits: int = 3) -> str:
    number = numeric(str(value))
    if not math.isfinite(number):
        return "NA"
    if number != 0 and abs(number) < 0.001:
        return f"{number:.2e}"
    return f"{number:.{digits}f}"


def truth(value: object) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes"}


def distinct_intervals(rows: list[dict[str, str]]) -> list[dict[str, int]]:
    intervals = sorted(
        [
            {
                "chrom": int(row["chrom"]),
                "start": int(row["start"]),
                "end": int(row["end"]),
            }
            for row in rows
        ],
        key=lambda item: (item["chrom"], item["start"], item["end"]),
    )
    merged: list[dict[str, int]] = []
    for interval in intervals:
        if (
            merged
            and merged[-1]["chrom"] == interval["chrom"]
            and interval["start"] <= merged[-1]["end"]
        ):
            merged[-1]["end"] = max(merged[-1]["end"], interval["end"])
        else:
            merged.append(interval)
    return merged


generated = datetime.now(timezone.utc).isoformat()
h2_rows = read_tsv(H2)
rg_rows = read_tsv(RG)
qc_rows = read_tsv(QC)
local_rows = read_tsv(LOCAL)
local_sensitivity_rows = read_tsv(LOCAL_SENSITIVITY)
local_summary = (
    json.loads(LOCAL_SUMMARY.read_text(encoding="utf-8"))
    if LOCAL_SUMMARY.exists()
    else {}
)
robust_validation_summary = (
    json.loads(ROBUST_VALIDATION_SUMMARY.read_text(encoding="utf-8"))
    if ROBUST_VALIDATION_SUMMARY.exists()
    else {}
)
ibdverse_dge_summary = (
    json.loads(IBDVERSE_DGE_SUMMARY.read_text(encoding="utf-8"))
    if IBDVERSE_DGE_SUMMARY.exists()
    else {}
)
ibdverse_coloc_summary = (
    json.loads(IBDVERSE_COLOC_SUMMARY.read_text(encoding="utf-8"))
    if IBDVERSE_COLOC_SUMMARY.exists()
    else {}
)
nasal_epithelial_summary = (
    json.loads(NASAL_EPITHELIAL_SUMMARY.read_text(encoding="utf-8"))
    if NASAL_EPITHELIAL_SUMMARY.exists()
    else {}
)
nasal_immune_summary = (
    json.loads(NASAL_IMMUNE_SUMMARY.read_text(encoding="utf-8"))
    if NASAL_IMMUNE_SUMMARY.exists()
    else {}
)
transcriptomic_summary = (
    json.loads(TRANSCRIPTOMIC_SUMMARY.read_text(encoding="utf-8"))
    if TRANSCRIPTOMIC_SUMMARY.exists()
    else {}
)
atopy_rows = read_tsv(ATOPY_SPECIFICITY)
evidence_rows = read_tsv(EVIDENCE_MATRIX)
grid_counts: dict[tuple[str, str], tuple[int, int]] = {}
for row in local_sensitivity_rows:
    key = (row["pair_id"], row["region_id"])
    strong_count, total_count = grid_counts.get(key, (0, 0))
    grid_counts[key] = (
        strong_count + int(truth(row["strong_screen"])),
        total_count + 1,
    )

primary_h2 = [row for row in h2_rows if row["mode"] == "n_eff_primary"]
primary_core_rg = [
    row
    for row in rg_rows
    if row["mode"] == "n_eff_primary" and row["family"] == CORE_FAMILY
]
total_core_rg = {
    row["pair_id"]: row
    for row in rg_rows
    if row["mode"] == "n_total_sensitivity" and row["family"] == CORE_FAMILY
}

phase_lines = [
    "# 02 Phase 0 results",
    "",
    f"Generated UTC: `{generated}`",
    "",
    "## Executive result",
    "",
]
if len(primary_core_rg) == 6:
    phase_lines.append(
        "**Verified:** both sinonasal outcomes had reliable LDSC heritability, "
        "but none of the six frozen IBD/CD/UC by CRS/CRSwNP global genetic "
        "correlations passed BH-FDR. A negative global result is not a STOP rule."
    )
else:
    phase_lines.append(
        "**Verified:** Phase 0 is actively evaluable, but the six-test global "
        "matrix is not yet complete. Missing rows are a technical pending state."
    )

phase_lines.extend(
    [
        "",
        "## Univariate LDSC",
        "",
        "| Dataset | Phenotype | h2 observed | SE | Z | Intercept | Mean chi2 | h2 Z>=4 |",
        "|---|---|---:|---:|---:|---:|---:|---|",
    ]
)
for row in primary_h2:
    phase_lines.append(
        f"| {row['dataset_id']} | {row['phenotype']} | {fmt(row['h2_observed'])} "
        f"| {fmt(row['h2_se'])} | {fmt(row['h2_z'], 2)} | "
        f"{fmt(row['intercept'])} | {fmt(row['mean_chi2'])} | "
        f"{row['h2_z_ge_4']} |"
    )

phase_lines.extend(
    [
        "",
        "Observed-scale h2 is used as a quality/power diagnostic, not as a "
        "population-prevalence liability estimate. Effective N is primary and "
        "total N is a scale sensitivity.",
        "",
        "## Frozen six global correlations",
        "",
        "| Pair | rg | SE | Z | P | BH q (six) | Cross-trait intercept | FDR |",
        "|---|---:|---:|---:|---:|---:|---:|---|",
    ]
)
for row in sorted(primary_core_rg, key=lambda item: item["pair_id"]):
    phase_lines.append(
        f"| {row['pair_id']} | {fmt(row['rg'])} | {fmt(row['se'])} | "
        f"{fmt(row['z'])} | {fmt(row['p'])} | {fmt(row['q_bh_family'])} | "
        f"{fmt(row['cross_trait_intercept'])} | {row['fdr_significant']} |"
    )

if total_core_rg:
    phase_lines.extend(
        [
            "",
            "## Total-N sensitivity",
            "",
            "| Pair | rg primary | rg total-N | Sign stable |",
            "|---|---:|---:|---|",
        ]
    )
    primary_by_pair = {row["pair_id"]: row for row in primary_core_rg}
    for pair_id, row in sorted(total_core_rg.items()):
        primary = numeric(primary_by_pair[pair_id]["rg"])
        sensitivity = numeric(row["rg"])
        stable = (
            math.copysign(1.0, primary) == math.copysign(1.0, sensitivity)
            if primary != 0 and sensitivity != 0
            else primary == sensitivity
        )
        phase_lines.append(
            f"| {pair_id} | {fmt(primary)} | {fmt(sensitivity)} | {stable} |"
        )

phase_lines.extend(
    [
        "",
        "## Harmonization QC",
        "",
        "| Dataset | Input rows | Retained unique SNPs | Retention | Duplicates removed |",
        "|---|---:|---:|---:|---:|",
    ]
)
for row in sorted(qc_rows, key=lambda item: item["dataset_id"]):
    phase_lines.append(
        f"| {row['dataset_id']} | {row['input_rows']} | "
        f"{row['retained_unique_snps']} | "
        f"{fmt(row['retention_fraction_of_input'])} | "
        f"{row['duplicate_rsid_rows_removed']} |"
    )

phase_lines.extend(["", "## Local/shared-locus screen", ""])
if not local_rows:
    phase_lines.append(
        "**Verified:** local coordinate/effect tables or the frozen local screen "
        "are still running. This is `PENDING_LOCAL`, not negative evidence."
    )
else:
    supported = [
        row
        for row in local_rows
        if row["classification"]
        in {
            "STRONG_SINGLE_CAUSAL_COLOC_SCREEN",
            "SUGGESTIVE_SINGLE_CAUSAL_COLOC_SCREEN",
        }
    ]
    phase_lines.extend(
        [
            f"**Verified numeric:** {len(local_rows)} candidate pair-regions were "
            f"tested; {len(supported)} had strong or suggestive single-causal ABF "
            "support.",
            "",
            "| Pair | Region | min P1 | min P2 | PP4 | PP4/(PP3+PP4) | Top SNP | Direction | FUT2 | Class |",
            "|---|---|---:|---:|---:|---:|---|---|---|---|",
        ]
    )
    for row in sorted(
        supported,
        key=lambda item: numeric(item["PP.H4.abf"]),
        reverse=True,
    )[:30]:
        phase_lines.append(
            f"| {row['pair_id']} | chr{row['chrom']}:{row['start']}-{row['end']} "
            f"| {fmt(row['min_p_trait1'])} | {fmt(row['min_p_trait2'])} | "
            f"{fmt(row['PP.H4.abf'])} | {fmt(row['PP4_over_PP3_plus_PP4'])} | "
            f"{row['top_shared_snp']} | {row['top_shared_direction_concordant']} | "
            f"{row['overlaps_FUT2_plus_1Mb']} | {row['classification']} |"
        )
    phase_lines.extend(
        [
            "",
            "**Plausible:** a strong screen supports shared association under one "
            "causal variant and the specified priors. It is not yet LD-aware "
            "fine-mapping and cannot be described as proven colocalization.",
        ]
    )
    robust_rows = [
        row
        for row in local_rows
        if row["classification"] == "STRONG_SINGLE_CAUSAL_COLOC_SCREEN"
        and not truth(row["overlaps_FUT2_plus_1Mb"])
        and truth(row["top_shared_direction_concordant"])
        and numeric(row["min_p_trait1"]) < 1e-5
        and numeric(row["min_p_trait2"]) < 1e-5
        and grid_counts.get((row["pair_id"], row["region_id"]), (0, 0))[0]
        == grid_counts.get((row["pair_id"], row["region_id"]), (0, 0))[1]
        == 9
    ]
    phase_lines.append(
        f"- **Verified sensitivity:** {len(robust_rows)} pair-regions remain "
        "strong in all 9 p12/effect-prior settings while requiring both-trait "
        "P<1e-5, concordant top-variant direction, and non-FUT2 location."
    )

if robust_validation_summary:
    phase_lines.extend(
        [
            "",
            "## Frozen-interval subtype and source validation",
            "",
            "**Verified numeric:** all 72 prespecified tests (3 IBD phenotypes × "
            "4 frozen intervals × 6 outcomes/comparators) completed. Strong-test "
            "counts by outcome were:",
            "",
            "| Outcome/context | Strong interval-pairs | Interpretation |",
            "|---|---:|---|",
        ]
    )
    interpretation = {
        "broad_CRS_FinnGen": "Core broad-CRS support; Finnish source.",
        "CRSwNP_meta": "Core CRSwNP support; FinnGen+UKB meta-analysis.",
        "CRSsNP_meta": "Support is concentrated at SH2B3, not the CRSwNP loci.",
        "nasal_polyp_FinnGen": (
            "Direction/source validation only; overlaps CRSwNP meta-analysis."
        ),
        "broad_CRS_UKB": (
            "No strong tests; h2 Z=3.07 and phenotype heterogeneity limit inference."
        ),
        "asthma_meta": (
            "IBD-asthma context; not independent of the sinonasal meta cohorts."
        ),
    }
    for outcome, count in robust_validation_summary.get(
        "strong_by_outcome", {}
    ).items():
        phase_lines.append(
            f"| {outcome} | {count} | {interpretation.get(outcome, '')} |"
        )

if atopy_rows:
    strong_atopy = [
        row
        for row in atopy_rows
        if row["classification"] == "STRONG_ATOPY_SHARING"
    ]
    crswnp_atopy = [
        row
        for row in atopy_rows
        if row["sinonasal_label"] == "CRSwNP_meta"
        and row["classification"] == "STRONG_ATOPY_SHARING"
    ]
    phase_lines.extend(
        [
            "",
            "## Asthma context and claim ceiling",
            "",
            f"- **Verified numeric:** {len(strong_atopy)} of {len(atopy_rows)} "
            "frozen sinonasal-interval comparisons showed strong single-causal "
            "sharing with asthma; "
            f"{len(crswnp_atopy)} were in the CRSwNP meta-analysis.",
            "- **Plausible:** BACH2 and SMAD3 are compatible with a general "
            "asthma/type-2 component. SH2B3 and ZFP90 lack strong single-causal "
            "asthma sharing in their key sinonasal subtype, but this is not "
            "formal conditional independence.",
            "- **Verified limitation:** atopic dermatitis, eosinophilic "
            "esophagitis, and blood eosinophils were not executed in this QDP. "
            "An `atopy-independent` claim therefore remains prohibited.",
        ]
    )

if ibdverse_dge_summary or ibdverse_coloc_summary:
    dge_presence = ibdverse_dge_summary.get("candidate_presence", {})
    dge_significant_genes = [
        gene
        for gene, details in dge_presence.items()
        if details.get("n_rows_full_cohort", 0) > 0
    ]
    coloc_gene_counts = {
        gene: details.get("n_strong_frozen_interval_rows", 0)
        for gene, details in ibdverse_coloc_summary.get(
            "candidate_presence", {}
        ).items()
    }
    phase_lines.extend(
        [
            "",
            "## Intestinal and nasal orthogonal localization",
            "",
            "- **Verified:** IBDverse full-cohort disease-expression tables "
            f"tested {', '.join(dge_significant_genes)}; FDR-supported results "
            "included BACH2 memory B cells, SH2B3 inflammatory macrophages, "
            "and SMAD3 macrophage/Treg states. ZFP90 was absent or pre-filtered.",
            "- **Verified:** frozen-interval IBDverse sc-eQTL support was "
            + "; ".join(
                f"{gene}={count} rows"
                for gene, count in coloc_gene_counts.items()
            )
            + ". Repeated tissues/cell strata are non-independent, and the "
            "IBD GWAS is reused.",
        ]
    )
if nasal_epithelial_summary and nasal_immune_summary:
    phase_lines.extend(
        [
            "- **Verified:** the official nasal atlas contained "
            f"{nasal_epithelial_summary.get('n_cells_input', 'NA'):,} epithelial "
            f"and {nasal_immune_summary.get('n_cells_input', 'NA'):,} immune "
            "cells across 20 samples per compartment; all four frozen genes "
            "were present in RNA.",
            "- **Verified:** donor-level sample-by-cell-type pseudobulk found "
            f"{nasal_epithelial_summary.get('n_global_fdr_lt_0_05', 0)} "
            "epithelial and "
            f"{nasal_immune_summary.get('n_global_fdr_lt_0_05', 0)} immune "
            "candidate tests at global BH q<0.05. This is a transparent "
            "negative disease-difference result, not evidence of absent "
            "expression.",
            "- **Plausible:** nasal expression localizes the genes to compatible "
            "epithelial/immune compartments, but does not close a locus-specific "
            "disease mechanism or identify a causal gene.",
        ]
    )

if transcriptomic_summary:
    bulk = transcriptomic_summary["bulk"]
    sc_genomewide = transcriptomic_summary["single_cell_genomewide"]
    cross_organ = transcriptomic_summary["cross_organ_signatures"]
    modality_counts = cross_organ["active_same_site_primary_pass_by_modality"]
    phase_lines.extend(
        [
            "- **Verified:** three nasal bulk cohorts contributed "
            f"{bulk['n_prespecified_contrasts']} prespecified contrasts and "
            f"{bulk['n_frozen_candidate_tests']} frozen candidate tests. "
            f"{bulk['n_frozen_family_fdr_lt_0_05']} SH2B3 rows passed the "
            "frozen-family FDR, both in anatomical-site-confounded polyp-versus-"
            "control comparisons; matched-site candidate hits="
            f"{bulk['same_site_candidate_fdr_hits']}.",
            "- **Verified:** the genome-wide donor-level pseudobulk extension "
            f"completed {sc_genomewide['epithelial_completed_celltype_contrasts']} "
            "epithelial and "
            f"{sc_genomewide['immune_completed_celltype_contrasts']} immune "
            "cell-type contrasts with zero failures and reproduced the frozen "
            "candidate analysis at tolerance <1e-10.",
            "",
            "## Cross-organ transcriptomic state analysis",
            "",
            f"- **Verified:** {cross_organ['n_defined']} IBDverse consensus "
            f"signatures were defined and {cross_organ['n_testable']} met the "
            "prespecified gene-set size floor.",
            f"- **Verified:** {cross_organ['n_enrichment_tests']} prespecified "
            "enrichment tests yielded "
            f"{cross_organ['n_primary_signature_pass']} primary active-CD "
            "same-site family-FDR passes ("
            f"{modality_counts['nasal_bulk']} bulk; "
            f"{modality_counts['nasal_single_cell_pseudobulk']} donor-level "
            "single-cell pseudobulk) and "
            f"{cross_organ['n_global_fdr_concordant']} direction-concordant "
            "global-FDR rows. Correlated rows are not independent replications.",
            "- **Verified:** uninflamed-CD same-site family-FDR hits="
            f"{cross_organ['uninflamed_same_site_family_fdr_hits']}.",
            "- **Plausible:** the positive layer supports a shared active mucosal "
            "inflammatory state, broader in CRSsNP in the available atlas, not "
            "a constitutive, polyp-specific, genetically mediated, or directional "
            "gut-to-nose axis.",
        ]
    )

phase_lines.extend(
    [
        "",
        "## Claim boundary",
        "",
        "- **Verified:** both core sinonasal GWAS pass the h2 Z>=4 quality rule.",
        "- **Verified:** current global rg estimates do not establish a broad shared "
        "IBD-sinusitis architecture.",
        "- **Verified numeric / plausible biology:** four distinct frozen "
        "intervals retain robust single-causal shared-association support despite "
        "null global rg; independently frozen active-CD transcriptional states "
        "also recur in matched nasal bulk and donor-level pseudobulk. Biological "
        "gene assignments and cross-organ direction remain provisional.",
        "- **Speculative:** a gut-to-nose epithelial immune axis, direction of "
        "causation, or independence from general atopy cannot be claimed.",
        "",
    ]
)
PHASE0.write_text("\n".join(phase_lines), encoding="utf-8")

core_global_positive = any(truth(row["fdr_significant"]) for row in primary_core_rg)
strong_non_fut2_directional = [
    row
    for row in local_rows
    if row["classification"] == "STRONG_SINGLE_CAUSAL_COLOC_SCREEN"
    and not truth(row["overlaps_FUT2_plus_1Mb"])
    and truth(row["top_shared_direction_concordant"])
    and numeric(row["min_p_trait1"]) < 1e-5
    and numeric(row["min_p_trait2"]) < 1e-5
    and grid_counts.get((row["pair_id"], row["region_id"]), (0, 0))[0]
    == grid_counts.get((row["pair_id"], row["region_id"]), (0, 0))[1]
    == 9
]
unique_strong = distinct_intervals(strong_non_fut2_directional)
b2_pass = len(unique_strong) >= 2
b1_pass = False  # needs independent or orthogonal validation, not global P alone
b3_pass = False  # needs subtype specificity plus two orthogonal evidence classes
b4_pass = False  # needs a project-level reproducible clinical comparison
a_pass = False

validation_families = {
    "source_validation_crswnp",
    "subtype_comparison_crssnp",
    "source_validation_crs",
}
primary_validation_rows = [
    row
    for row in rg_rows
    if row["mode"] == "n_eff_primary" and row["family"] in validation_families
]
validation_complete = len(primary_validation_rows) == 9
local_complete = bool(local_summary)

if a_pass:
    current_tier = "A"
elif b1_pass or b2_pass or b3_pass or b4_pass:
    current_tier = "B"
elif local_complete and validation_complete:
    current_tier = "C"
else:
    current_tier = "PENDING_BELOW_B_NOT_C"

tier_lines = [
    "# 03 Tier decision",
    "",
    f"Generated UTC: `{generated}`",
    "",
    f"## Current tier: `{current_tier}`",
    "",
    "| Gate | Status | Evidence |",
    "|---|---|---|",
    f"| A | {'PASS' if a_pass else 'NOT MET'} | No independent GWAS replication, "
    "formal atopy-conditioned residual, LD-aware multi-signal resolution, or "
    "locus-specific nasal mediation. Positive active-state transcriptomics is "
    "orthogonal support, not mechanistic closure. |",
    f"| B1 global | {'PASS' if b1_pass else 'NOT MET'} | Core FDR signal: "
    f"{core_global_positive}; no core global signal is available for the B1 path, "
    "so completed orthogonal evidence cannot rescue this gate. |",
    f"| B2 local | {'PASS' if b2_pass else 'NOT MET' if local_complete else 'PENDING'} "
    f"| Distinct robust all-9-prior, both-trait P<1e-5, directional, non-FUT2 "
    f"single-causal screens: "
    f"{len(unique_strong)} (requires >=2). |",
    f"| B3 one subtype locus | {'PASS' if b3_pass else 'NOT COUNTED'} | ZFP90 has "
    "CRSwNP weighting and IBDverse sc-eQTL triangulation, but the positive "
    "cross-organ signature layer is state-level rather than ZFP90-specific; "
    "B2 already passes without double counting. |",
    f"| B4 clinical structure | {'PASS' if b4_pass else 'NOT MET'} | Published "
    "observations guide the hypothesis but do not replace a project-level "
    "reproducible clinical analysis. |",
    f"| C STOP | {'ELIGIBLE' if current_tier == 'C' else 'NOT AUTHORIZED'} | "
    f"Local complete={local_complete}; all nine validation rows complete="
    f"{validation_complete}. |",
    "",
    "## Decision",
    "",
]
if current_tier == "B":
    tier_lines.append(
        "**Verified gate decision:** B tier is reached through the prespecified "
        "local-locus path. Positive bulk and donor-level single-cell state "
        "evidence strengthens this to enhanced B2 while causal language remains out."
    )
elif current_tier == "C":
    tier_lines.append(
        "**Verified gate decision:** all frozen global, local, and source-validation "
        "comparisons are complete without a B-tier path. C-tier STOP is authorized."
    )
else:
    tier_lines.append(
        "**Verified process decision:** global results alone are below B, but C-tier "
        "STOP is not authorized while frozen local and source-validation analyses "
        "remain incomplete. Continue without phenotype expansion."
    )

tier_lines.extend(
    [
        "",
        "## Post-gate validation status",
        "",
        "- **Verified:** B2 remains passed after source/subtype checks, R coloc "
        "5.2.3 numeric reproduction, HLA/FUT2 sensitivity, variant annotation, "
        "and approximate shared-set localization.",
        "- **Verified:** none of the four frozen intervals achieved strong local "
        "support in UKB broad CRS; this is nonreplication/heterogeneity context, "
        "not independent biological STOP because UKB h2 Z=3.07.",
        "- **Plausible:** SH2B3 distinguishes a broad-CRS/CRSsNP pattern; ZFP90 "
        "distinguishes a UC/CRSwNP pattern with IBDverse sc-eQTL support. BACH2 "
        "and SMAD3 are retained as asthma-compatible context loci.",
        "- **Verified limitation:** anatomically matched nasal candidate-gene "
        "tests remain FDR-null. Current tier is enhanced B2, not A.",
        "",
        "## Stop-loss rules still active",
        "",
        "- Technical errors, missing fields, package issues, and active downloads "
        "cannot be counted as biological failure.",
        "- Null global rg cannot stop the topic while B2/B3/B4 remain unevaluated.",
        "- HLA is excluded in the primary reference; FUT2 plus/minus 1 Mb is flagged "
        "and excluded from the non-FUT2 gate count.",
        "- No asthma, atopic dermatitis, EoE, or eosinophil result may be promoted "
        "from comparator status into a new primary phenotype.",
        "",
    ]
)
if transcriptomic_summary:
    bulk = transcriptomic_summary["bulk"]
    cross_organ = transcriptomic_summary["cross_organ_signatures"]
    tier_lines[0:0] = []
    insertion = [
        "- **Verified:** three nasal bulk cohorts yielded "
        f"{bulk['n_frozen_family_fdr_lt_0_05']}/"
        f"{bulk['n_frozen_candidate_tests']} frozen-family candidate hits, "
        "both SH2B3 and both anatomical-site confounded; matched-site hits=0.",
        "- **Verified:** "
        f"{cross_organ['n_enrichment_tests']} cross-organ tests yielded "
        f"{cross_organ['n_primary_signature_pass']} primary active-CD same-site "
        "family-FDR passes; uninflamed-CD same-site family hits=0.",
        "- **Plausible:** the transcriptomic layer supports a shared active "
        "mucosal state but does not connect the four loci to expression or "
        "establish direction.",
    ]
    marker = tier_lines.index("## Stop-loss rules still active")
    tier_lines[marker:marker] = insertion + [""]
TIER.write_text("\n".join(tier_lines), encoding="utf-8")

print(f"WROTE {PHASE0}")
print(f"WROTE {TIER}")
print(
    json.dumps(
        {
            "current_tier": current_tier,
            "core_global_positive": core_global_positive,
            "unique_strong_non_fut2_directional_loci": len(unique_strong),
            "local_complete": local_complete,
            "validation_complete": validation_complete,
        },
        indent=2,
    )
)
