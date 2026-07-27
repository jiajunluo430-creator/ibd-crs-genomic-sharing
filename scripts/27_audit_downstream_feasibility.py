#!/usr/bin/env python3
"""Audit downstream analyses that require resources beyond the completed QDP."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive project root")
RESULTS = ROOT / "results"


rows = [
    {
        "analysis": "SMR_HEIDI",
        "status": "HOLD_METHOD_INPUT",
        "evidence_label": "Verified_feasibility",
        "required_inputs": (
            "signed allele-matched eQTL beta/SE by probe; GWAS beta/SE; "
            "ancestry-matched LD reference; sufficient cis instruments"
        ),
        "available_inputs": (
            "IBDverse processed coloc has qtl P values and leads but not the "
            "signed probe-level eQTL effects required for SMR/HEIDI"
        ),
        "decision": (
            "Do not manufacture SMR from P values. Reopen only after a versioned "
            "signed eQTL summary release or approved controlled resource."
        ),
        "claim_impact": (
            "No transcript-mediated causal or pleiotropic-effect claim; B2 gate "
            "is unaffected."
        ),
    },
    {
        "analysis": "TWAS",
        "status": "HOLD_METHOD_INPUT",
        "evidence_label": "Verified_feasibility",
        "required_inputs": (
            "validated tissue-specific expression weights; compatible SNP "
            "coordinates/alleles; ancestry-matched LD covariance"
        ),
        "available_inputs": (
            "GWAS summary statistics and expression matrices are available, but "
            "no validated nasal or IBDverse prediction weights/LD covariance"
        ),
        "decision": (
            "Do not substitute candidate-gene expression tests for TWAS. Reopen "
            "only with frozen tissue weights and a declared multiplicity family."
        ),
        "claim_impact": (
            "No genetically predicted expression claim; IBDverse eQTL coloc and "
            "DGE remain orthogonal functional triangulation."
        ),
    },
    {
        "analysis": "LD_aware_multisignal_fine_mapping",
        "status": "HOLD_REFERENCE_INPUT",
        "evidence_label": "Verified_feasibility",
        "required_inputs": (
            "ancestry- and cohort-compatible in-sample or external LD matrix with "
            "allele-complete variants in each frozen window"
        ),
        "available_inputs": (
            "HapMap3 LD scores support LDSC but are not a variant covariance "
            "matrix; single-signal Wakefield shared sets are complete"
        ),
        "decision": (
            "Label current sets approximate and not LD-aware. Reopen with "
            "source-specific LD or individual-level approved data."
        ),
        "claim_impact": "No fine-mapped causal-variant claim.",
    },
    {
        "analysis": "formal_general_atopy_conditioning",
        "status": "HOLD_METHOD_AND_COMPARATOR_INPUT",
        "evidence_label": "Verified_feasibility",
        "required_inputs": (
            "sample-overlap-aware conditional method plus asthma, atopic "
            "dermatitis, EoE, and blood-eosinophil summary statistics"
        ),
        "available_inputs": (
            "asthma global/local pairwise context is complete; AD, EoE, and "
            "eosinophil comparator analyses were not executed"
        ),
        "decision": (
            "Retain pairwise asthma-context wording. Do not call SH2B3 or ZFP90 "
            "atopy-independent."
        ),
        "claim_impact": "A tier is not met; B2 remains eligible.",
    },
    {
        "analysis": "independent_sinonasal_GWAS_replication",
        "status": "HOLD_PUBLIC_RELEASE",
        "evidence_label": "Verified_feasibility",
        "required_inputs": (
            "independent, versioned CRS/CRSwNP full summary statistics not "
            "contained in the discovery meta-analysis"
        ),
        "available_inputs": (
            "FinnGen and UKB checks overlap discovery sources; the 2026 "
            "six-biobank preprint release was not publicly located"
        ),
        "decision": (
            "Treat source checks as direction/heterogeneity only. Recheck the "
            "2026 release at a prespecified publication/repository checkpoint."
        ),
        "claim_impact": "No independent-replication claim; A tier is not met.",
    },
    {
        "analysis": "drug_target_prioritization",
        "status": "NO_GO_CURRENT_EVIDENCE",
        "evidence_label": "Verified_decision",
        "required_inputs": (
            "credible causal gene/variant, directionally interpretable target "
            "effect, safety/pleiotropy review, and disease-relevant validation"
        ),
        "available_inputs": (
            "lead-body annotations only; BACH2/SMAD3 are asthma-compatible, "
            "ZFP90 is functionally triangulated but not causal, and nasal disease "
            "expression tests are FDR-null"
        ),
        "decision": (
            "Do not run target-repurposing or recommend intervention. Reopen only "
            "after causal-gene resolution and formal atopy conditioning."
        ),
        "claim_impact": "Therapeutic claims are prohibited in the current paper.",
    },
]

frame = pd.DataFrame(rows)
frame.to_csv(
    RESULTS / "downstream_feasibility_audit.tsv",
    sep="\t",
    index=False,
)

comparator_rows = [
    {
        "comparator": "asthma",
        "status": "COMPLETE_PAIRWISE_CONTEXT",
        "primary_or_comparator": "comparator_only",
        "result": (
            "Global and frozen-locus sharing completed; shared cohorts/controls "
            "are explicitly retained in interpretation."
        ),
        "claim_boundary": "Not a conditional GWAS and not proof of atopy independence.",
    },
    {
        "comparator": "atopic_dermatitis",
        "status": "NOT_EXECUTED",
        "primary_or_comparator": "comparator_only",
        "result": "No result generated.",
        "claim_boundary": "Required before a broad atopy-independent claim.",
    },
    {
        "comparator": "eosinophilic_esophagitis",
        "status": "NOT_EXECUTED",
        "primary_or_comparator": "comparator_only",
        "result": "No result generated.",
        "claim_boundary": "Cannot be invoked to strengthen or weaken the B2 result.",
    },
    {
        "comparator": "blood_eosinophil_count",
        "status": "NOT_EXECUTED",
        "primary_or_comparator": "comparator_only",
        "result": "No result generated.",
        "claim_boundary": "Required before an eosinophil-independent claim.",
    },
]
pd.DataFrame(comparator_rows).to_csv(
    RESULTS / "comparator_coverage.tsv",
    sep="\t",
    index=False,
)

summary = {
    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    "current_tier": "B2",
    "n_complete": 0,
    "n_hold": sum(row["status"].startswith("HOLD") for row in rows),
    "n_no_go": sum(row["status"].startswith("NO_GO") for row in rows),
    "biological_stop": False,
    "interpretation": (
        "These are method/input feasibility states, not negative biological "
        "evidence. They define the current claim ceiling and reopening triggers."
    ),
    "reopening_priority": [
        "independent_sinonasal_GWAS_replication",
        "formal_general_atopy_conditioning",
        "LD_aware_multisignal_fine_mapping",
        "SMR_HEIDI_or_TWAS_after_validated_weights",
    ],
}
(RESULTS / "downstream_feasibility_audit_summary.json").write_text(
    json.dumps(summary, indent=2) + "\n",
    encoding="utf-8",
)

print(f"WROTE {RESULTS / 'downstream_feasibility_audit.tsv'}")
print(f"WROTE {RESULTS / 'comparator_coverage.tsv'}")
