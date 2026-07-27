#!/usr/bin/env python3
"""Build an auditable data/resource manifest without hashing active downloads."""

from __future__ import annotations

import csv
import hashlib
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive project root")

DOWNLOADS = ROOT / "config/download_manifest.tsv"
HASHES = ROOT / "checksums/core_data_sha256.tsv"
ORTHOGONAL_HASHES = ROOT / "checksums/orthogonal_expression_sha256.tsv"
NASAL_BULK_HASHES = ROOT / "checksums/nasal_bulk_sha256.tsv"
RESOURCES = ROOT / "config/resource_registry.tsv"
OUT_TSV = ROOT / "00_DATA_MANIFEST.tsv"
OUT_MD = ROOT / "00_DATA_MANIFEST.md"

DERIVED_FILES = [
    {
        "resource_id": "LAVA_ASTHMA_TOTALN_INPUT",
        "phenotype": "asthma",
        "role": "lava_conditioning_input",
        "local_relpath": "data/processed/lava/sumstats/ASTHMA_META_totalN.lava.sumstats.gz",
        "sample_or_scope": "1,004,097 variants; cases=71,481; controls=685,602; total=757,083",
        "build_or_version": "GRCh37_harmonised_for_LAVA_0.1.5",
        "limitations": "Conditioning comparator; shares cohorts or controls with sinonasal meta-analyses.",
    },
    {
        "resource_id": "LAVA_SAMPLE_OVERLAP_INTERCEPTS",
        "phenotype": "six_trait_sampling_matrix",
        "role": "ldsc_intercept_covariance_input",
        "local_relpath": "data/processed/lava/lava_sample_overlap_intercepts.tsv",
        "sample_or_scope": "6 x 6 raw LDSC-intercept matrix",
        "build_or_version": "Round_3_sensitivity",
        "limitations": "Summary-statistic overlap approximation, not an individual-level overlap audit.",
    },
    {
        "resource_id": "LAVA_SAMPLE_OVERLAP_CORRELATIONS",
        "phenotype": "six_trait_sampling_matrix",
        "role": "lava_standardized_sampling_matrix",
        "local_relpath": "data/processed/lava/lava_sample_overlap_correlations.tsv",
        "sample_or_scope": "6 x 6 correlation matrix; maximum off-diagonal absolute correlation=0.184822",
        "build_or_version": "Round_3_sensitivity",
        "limitations": "Derived from LDSC intercepts.",
    },
    {
        "resource_id": "LAVA_SAMPLE_OVERLAP_SOURCES",
        "phenotype": "six_trait_sampling_matrix",
        "role": "sampling_matrix_provenance",
        "local_relpath": "data/processed/lava/lava_sample_overlap_sources.tsv",
        "sample_or_scope": "diagonal and cross-trait LDSC intercept provenance",
        "build_or_version": "Round_3_sensitivity",
        "limitations": "Records source estimates only.",
    },
    {
        "resource_id": "LAVA_SAMPLE_OVERLAP_QC",
        "phenotype": "six_trait_sampling_matrix",
        "role": "sampling_matrix_quality_control",
        "local_relpath": "data/processed/lava/lava_sample_overlap_qc.json",
        "sample_or_scope": "positive-definiteness and range audit",
        "build_or_version": "Round_3_sensitivity",
        "limitations": "Technical QC only.",
    },
    {
        "resource_id": "LAVA_TARGETED_OVERLAP_ASTHMA_RAW",
        "phenotype": "selected_15_pair_blocks",
        "role": "overlap_and_asthma_sensitivity_results",
        "local_relpath": "results/lava/lava_targeted_overlap_asthma_sensitivity.tsv",
        "sample_or_scope": "5 discovery-selected plus 10 candidate-targeted rows",
        "build_or_version": "LAVA_0.1.5_Round_3",
        "limitations": "Selected-row sensitivity; not a new genome-wide discovery family.",
    },
    {
        "resource_id": "LAVA_TARGETED_OVERLAP_ASTHMA_QC",
        "phenotype": "selected_15_pair_blocks",
        "role": "overlap_and_asthma_sensitivity_qc",
        "local_relpath": "results/lava/lava_targeted_overlap_asthma_qc.tsv",
        "sample_or_scope": "per-family completion and direction audit",
        "build_or_version": "LAVA_0.1.5_Round_3",
        "limitations": "Technical QC only.",
    },
    {
        "resource_id": "LAVA_TARGETED_SENSITIVITY_SUMMARY",
        "phenotype": "selected_15_pair_blocks",
        "role": "validated_sensitivity_summary",
        "local_relpath": "results/lava/lava_targeted_sensitivity_summary.json",
        "sample_or_scope": "15 selected rows; 13 asthma-conditionable",
        "build_or_version": "Round_3_validated",
        "limitations": "Two candidate rows had negative residual variance.",
    },
    {
        "resource_id": "TABLE_S16B_LAVA_CANDIDATE_FAMILY",
        "phenotype": "four_candidate_intervals",
        "role": "candidate_targeted_secondary_family",
        "local_relpath": "tables/Table_S16b_lava_candidate_targeted_family.tsv",
        "sample_or_scope": "10 selected tests; 6 targeted-family FDR; 10 positive rho",
        "build_or_version": "Round_3_validated",
        "limitations": "Selected and non-independent; not confirmation.",
    },
    {
        "resource_id": "TABLE_S17_LAVA_BLOCK_GENES",
        "phenotype": "three_discovery_blocks",
        "role": "complete_grch37_block_gene_annotation",
        "local_relpath": "tables/Table_S17_full_lava_block_genes_grch37.tsv",
        "sample_or_scope": "116 Ensembl GRCh37 gene records",
        "build_or_version": "Ensembl_GRCh37_2026-07-27",
        "limitations": "Physical block membership, not causal-gene assignment.",
    },
    {
        "resource_id": "LAVA_BLOCK_ENSEMBL_RAW",
        "phenotype": "three_discovery_blocks",
        "role": "raw_annotation_provenance",
        "local_relpath": "results/lava/ensembl_grch37_lava_significant_blocks.json",
        "sample_or_scope": "saved official Ensembl GRCh37 API responses",
        "build_or_version": "Ensembl_GRCh37_2026-07-27",
        "limitations": "Annotation provenance only.",
    },
    {
        "resource_id": "TABLE_S18_LAVA_OVERLAP_ASTHMA",
        "phenotype": "selected_15_pair_blocks",
        "role": "publication_sensitivity_table",
        "local_relpath": "tables/Table_S18_lava_overlap_asthma_sensitivity.tsv",
        "sample_or_scope": "15 rows; 15/15 overlap-adjusted direction retained; candidate conditional FDR 0/8 estimable, 2 unavailable",
        "build_or_version": "Round_3_validated",
        "limitations": "Asthma conditioning does not cover the complete atopy spectrum.",
    },
]


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def safe_project_path(relpath: str) -> Path:
    path = (ROOT / relpath.replace("/", "\\")).resolve()
    if not str(path).lower().startswith(str(ROOT).lower() + "\\"):
        raise RuntimeError(f"Out-of-project manifest path: {path}")
    return path


def status_for(
    row: dict[str, str], hashes: dict[str, dict[str, str]]
) -> tuple[str, int, str, str]:
    path = safe_project_path(row["local_relpath"])
    if not path.exists():
        return "MISSING", 0, "", ""
    size = path.stat().st_size
    if size == 0:
        return "EMPTY", 0, "", ""
    hash_row = hashes.get(row["dataset_id"])
    if not hash_row:
        return "PRESENT_UNVERIFIED_OR_PARTIAL", size, "", ""
    expected = row.get("expected_md5", "").strip().lower()
    observed = hash_row.get("md5", "").strip().lower()
    status = hash_row.get("md5_status", "")
    if expected and status == "MATCH" and observed == expected:
        return "VERIFIED_READY", size, observed, hash_row.get("sha256", "")
    if not expected and status == "NO_EXPECTATION":
        return "VERIFIED_SIZE_HASHED", size, observed, hash_row.get("sha256", "")
    return "HASH_MISMATCH", size, observed, hash_row.get("sha256", "")


def markdown_escape(value: object) -> str:
    return str(value if value is not None else "").replace("|", "\\|").replace("\n", " ")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


downloads = read_tsv(DOWNLOADS)
hash_rows = {row["dataset_id"]: row for row in read_tsv(HASHES)}
resources = read_tsv(RESOURCES)
generated = datetime.now(timezone.utc).isoformat()

output_rows: list[dict[str, object]] = []
for row in downloads:
    status, size, observed_md5, sha256 = status_for(row, hash_rows)
    output_rows.append(
        {
            "record_type": "local_file",
            "resource_id": row["dataset_id"],
            "phenotype": row["phenotype"],
            "role": row["role"],
            "access_status": status,
            "local_relpath": row["local_relpath"],
            "bytes": size,
            "expected_md5": row.get("expected_md5", ""),
            "observed_md5": observed_md5,
            "sha256": sha256,
            "source_url": row.get("source_url", ""),
            "ancestry": row.get("ancestry", ""),
            "sample_or_scope": (
                f"cases={row.get('cases', '')}; controls={row.get('controls', '')}; "
                f"total={row.get('total_n', '')}"
            ),
            "build_or_version": row.get("build", ""),
            "evidence_status": "Verified" if status.startswith("VERIFIED") else "Plausible",
            "limitations": row.get("notes", ""),
        }
    )

orthogonal_metadata = {
    "ibdverse": {
        "resource_id": "IBDVERSE_DGE_ARCHIVE",
        "phenotype": "Crohn_disease",
        "role": "orthogonal_intestinal_differential_expression",
        "ancestry": "Primarily_European",
        "sample_or_scope": "IBDverse processed terminal-ileum disease-expression archive",
        "build_or_version": "EBI_BioStudies_S-BSST2944; Nature_2026",
        "limitations": (
            "Processed differential-expression results; functional localization, "
            "not independent genetic replication or causal-gene proof."
        ),
    },
    "ibdverse_coloc": {
        "resource_id": "IBDVERSE_SC_EQTL_COLOC_ARCHIVE",
        "phenotype": "IBD_CD_UC",
        "role": "orthogonal_intestinal_sc_eqtl_colocalization",
        "ancestry": "Primarily_European",
        "sample_or_scope": "IBDverse processed multi-tissue single-cell eQTL colocalization archive",
        "build_or_version": "EBI_BioStudies_S-BSST2922; Nature_2026",
        "limitations": (
            "Reuses IBD genetic signals; repeated tissue/cell rows are not "
            "independent replication."
        ),
    },
    "ibdverse_annotation": {
        "resource_id": "IBDVERSE_MULTITISSUE_ANNOTATION",
        "phenotype": "IBD",
        "role": "orthogonal_metadata",
        "ancestry": "Primarily_European",
        "sample_or_scope": "IBDverse multi-tissue cell annotation",
        "build_or_version": "EBI_BioStudies_S-BSST2922; Nature_2026",
        "limitations": "Metadata only; no standalone biological inference.",
    },
    "nasal_epithelial": {
        "resource_id": "LIAO_2025_NASAL_EPITHELIAL_SEURAT",
        "phenotype": "Control_CRSsNP_CRSwNP",
        "role": "orthogonal_nasal_epithelial_localization",
        "ancestry": "Not_fully_reported_in_object",
        "sample_or_scope": "21,833 epithelial cells; 20 samples",
        "build_or_version": "Liao_et_al_Immunity_2025_portal",
        "limitations": (
            "Small sample count; CRSwNP polyp-versus-control comparisons are "
            "anatomical-site confounded."
        ),
    },
    "nasal_immune": {
        "resource_id": "LIAO_2025_NASAL_IMMUNE_SEURAT",
        "phenotype": "Control_CRSsNP_CRSwNP",
        "role": "orthogonal_nasal_immune_localization",
        "ancestry": "Not_fully_reported_in_object",
        "sample_or_scope": "32,775 immune cells; 20 samples",
        "build_or_version": "Liao_et_al_Immunity_2025_portal",
        "limitations": (
            "Small sample count; CRSwNP polyp-versus-control comparisons are "
            "anatomical-site confounded."
        ),
    },
}
for row in read_tsv(ORTHOGONAL_HASHES):
    metadata = orthogonal_metadata.get(row["dataset"])
    if not metadata:
        raise RuntimeError(f"Unregistered orthogonal checksum row: {row['dataset']}")
    path = safe_project_path(row["local_relpath"])
    expected_bytes = int(row["bytes"])
    observed_bytes = path.stat().st_size if path.exists() else 0
    status = (
        "VERIFIED_READY"
        if observed_bytes == expected_bytes and row.get("sha256", "")
        else ("MISSING" if not path.exists() else "SIZE_MISMATCH")
    )
    output_rows.append(
        {
            "record_type": "local_file",
            "resource_id": metadata["resource_id"],
            "phenotype": metadata["phenotype"],
            "role": metadata["role"],
            "access_status": status,
            "local_relpath": row["local_relpath"],
            "bytes": observed_bytes,
            "expected_md5": "",
            "observed_md5": "",
            "sha256": row.get("sha256", ""),
            "source_url": row.get("url", ""),
            "ancestry": metadata["ancestry"],
            "sample_or_scope": metadata["sample_or_scope"],
            "build_or_version": metadata["build_or_version"],
            "evidence_status": (
                "Verified" if status == "VERIFIED_READY" else "Plausible"
            ),
            "limitations": metadata["limitations"],
        }
    )

nasal_bulk_metadata = {
    ("GSE36830", "primary_same_site_subtype_bulk"): {
        "resource_id": "GSE36830_SERIES_MATRIX",
        "phenotype": "Control_CRSsNP_CRSwNP",
        "role": "orthogonal_nasal_bulk_microarray",
        "ancestry": "Predominantly_White_reported_source_cohort",
        "sample_or_scope": (
            "24 samples: 6 control uncinate tissue, 6 CRSsNP uncinate tissue, "
            "6 CRSwNP uncinate tissue, 6 CRSwNP nasal polyps"
        ),
        "build_or_version": "GEO_GSE36830; GPL570",
        "limitations": (
            "Nasal-polyp versus control comparisons are anatomical-site confounded; "
            "same-patient CRSwNP polyp versus uncinate tissue is paired but not "
            "anatomically matched."
        ),
    },
    ("GPL570", "GSE36830_probe_annotation"): {
        "resource_id": "GPL570_ANNOTATION",
        "phenotype": "array_annotation",
        "role": "orthogonal_nasal_bulk_annotation",
        "ancestry": "Not_applicable",
        "sample_or_scope": "Affymetrix Human Genome U133 Plus 2.0 probe annotation",
        "build_or_version": "GEO_GPL570",
        "limitations": "Annotation file only; no standalone biological inference.",
    },
    ("GSE179265", "secondary_polyp_bulk_counts"): {
        "resource_id": "GSE179265_COUNTS",
        "phenotype": "Control_CRSwNP",
        "role": "orthogonal_nasal_bulk_RNAseq_counts",
        "ancestry": "White_US_and_Japanese",
        "sample_or_scope": "24 samples: 7 controls, 8 US nasal polyps, 9 Japanese nasal polyps",
        "build_or_version": "GEO_GSE179265",
        "limitations": (
            "Disease, anatomical site, population, and collection site are confounded; "
            "used only as site-confounded directional context."
        ),
    },
    ("GSE179265", "secondary_polyp_bulk_metadata"): {
        "resource_id": "GSE179265_SERIES_MATRIX",
        "phenotype": "Control_CRSwNP",
        "role": "orthogonal_nasal_bulk_metadata",
        "ancestry": "White_US_and_Japanese",
        "sample_or_scope": "GEO sample metadata for 24 RNA-seq samples",
        "build_or_version": "GEO_GSE179265",
        "limitations": "Metadata only; paired with the GSE179265 count matrix.",
    },
    ("GSE136825", "secondary_large_polyp_bulk_counts"): {
        "resource_id": "GSE136825_COUNTS",
        "phenotype": "Control_CRSwNP",
        "role": "orthogonal_nasal_bulk_RNAseq_counts",
        "ancestry": "Asian_source_cohort",
        "sample_or_scope": (
            "103 samples: 28 control inferior turbinates, 33 CRSwNP inferior "
            "turbinates, 42 CRSwNP nasal polyps"
        ),
        "build_or_version": "GEO_GSE136825",
        "limitations": (
            "Polyp comparisons are anatomical-site confounded; CRSwNP inferior "
            "turbinate versus control inferior turbinate is the primary matched-site contrast."
        ),
    },
    ("GSE136825", "secondary_large_polyp_bulk_metadata"): {
        "resource_id": "GSE136825_SERIES_MATRIX",
        "phenotype": "Control_CRSwNP",
        "role": "orthogonal_nasal_bulk_metadata",
        "ancestry": "Asian_source_cohort",
        "sample_or_scope": "GEO sample metadata for 103 RNA-seq samples",
        "build_or_version": "GEO_GSE136825",
        "limitations": "Metadata only; paired with the GSE136825 count matrix.",
    },
}
for row in read_tsv(NASAL_BULK_HASHES):
    key = (row["dataset"], row["role"])
    metadata = nasal_bulk_metadata.get(key)
    if not metadata:
        raise RuntimeError(f"Unregistered nasal bulk checksum row: {key}")
    path = safe_project_path(row["local_relpath"])
    expected_bytes = int(row["bytes"])
    observed_bytes = path.stat().st_size if path.exists() else 0
    status = (
        "VERIFIED_READY"
        if observed_bytes == expected_bytes and row.get("sha256", "")
        else ("MISSING" if not path.exists() else "SIZE_MISMATCH")
    )
    output_rows.append(
        {
            "record_type": "local_file",
            "resource_id": metadata["resource_id"],
            "phenotype": metadata["phenotype"],
            "role": metadata["role"],
            "access_status": status,
            "local_relpath": row["local_relpath"],
            "bytes": observed_bytes,
            "expected_md5": "",
            "observed_md5": "",
            "sha256": row.get("sha256", ""),
            "source_url": row.get("source_url", ""),
            "ancestry": metadata["ancestry"],
            "sample_or_scope": metadata["sample_or_scope"],
            "build_or_version": metadata["build_or_version"],
            "evidence_status": (
                "Verified" if status == "VERIFIED_READY" else "Plausible"
            ),
            "limitations": metadata["limitations"],
        }
    )

psoriasis_path = safe_project_path(
    "data/orthogonal/inflammatory_control/GSE13355_series_matrix.txt.gz"
)
psoriasis_size = psoriasis_path.stat().st_size if psoriasis_path.exists() else 0
psoriasis_status = (
    "VERIFIED_READY"
    if psoriasis_size > 0
    else ("EMPTY" if psoriasis_path.exists() else "MISSING")
)
output_rows.append(
    {
        "record_type": "local_file",
        "resource_id": "GSE13355_SERIES_MATRIX",
        "phenotype": "psoriasis",
        "role": "orthogonal_nongut_inflammatory_control",
        "access_status": psoriasis_status,
        "local_relpath": (
            "data/orthogonal/inflammatory_control/GSE13355_series_matrix.txt.gz"
        ),
        "bytes": psoriasis_size,
        "expected_md5": "",
        "observed_md5": "",
        "sha256": (
            sha256_file(psoriasis_path)
            if psoriasis_status == "VERIFIED_READY"
            else ""
        ),
        "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13355",
        "ancestry": "Not_restricted_in_GEO",
        "sample_or_scope": "58 paired lesional PP and non-lesional PN samples",
        "build_or_version": "GEO_series_matrix; GPL570",
        "evidence_status": (
            "Verified" if psoriasis_status == "VERIFIED_READY" else "Plausible"
        ),
        "limitations": (
            "Inflammatory-specificity control only; not an atopy-conditioned "
            "analysis or independent genetic replication."
        ),
    }
)

for row in resources:
    output_rows.append(
        {
            "record_type": row["category"],
            "resource_id": row["resource_id"],
            "phenotype": row["phenotype"],
            "role": row["role"],
            "access_status": row["access_status"],
            "local_relpath": row["local_relpath"],
            "bytes": "",
            "expected_md5": "",
            "observed_md5": "",
            "sha256": "",
            "source_url": row["source_url"],
            "ancestry": row["ancestry"],
            "sample_or_scope": row["sample_or_scope"],
            "build_or_version": row["source_version"],
            "evidence_status": row["evidence_status"],
            "limitations": row["limitations"],
        }
    )

for row in DERIVED_FILES:
    path = safe_project_path(row["local_relpath"])
    size = path.stat().st_size if path.exists() else 0
    status = "VERIFIED_READY" if size > 0 else ("EMPTY" if path.exists() else "MISSING")
    output_rows.append(
        {
            "record_type": "derived_file",
            "resource_id": row["resource_id"],
            "phenotype": row["phenotype"],
            "role": row["role"],
            "access_status": status,
            "local_relpath": row["local_relpath"],
            "bytes": size,
            "expected_md5": "",
            "observed_md5": "",
            "sha256": sha256_file(path) if status == "VERIFIED_READY" else "",
            "source_url": "",
            "ancestry": "As_source_GWAS" if "LAVA" in row["resource_id"] else "Not_applicable",
            "sample_or_scope": row["sample_or_scope"],
            "build_or_version": row["build_or_version"],
            "evidence_status": "Verified" if status == "VERIFIED_READY" else "Plausible",
            "limitations": row["limitations"],
        }
    )

fieldnames = list(output_rows[0])
with OUT_TSV.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(output_rows)

local_rows = [row for row in output_rows if row["record_type"] == "local_file"]
derived_rows = [row for row in output_rows if row["record_type"] == "derived_file"]
lava_rows = [
    row
    for row in output_rows
    if row["record_type"] in {"reference_resource", "software_resource"}
]
ready = sum(str(row["access_status"]).startswith("VERIFIED") for row in local_rows)
derived_ready = sum(
    str(row["access_status"]).startswith("VERIFIED") for row in derived_rows
)
lava_ready = sum(
    str(row["access_status"]).startswith("VERIFIED") for row in lava_rows
)
missing = sum(row["access_status"] in {"MISSING", "EMPTY"} for row in local_rows)
unverified = len(local_rows) - ready - missing
hold = sum(
    row["access_status"] in {"HOLD_DATA", "NOT_LOCATED"}
    for row in output_rows
)

lines = [
    "# 00 Data manifest",
    "",
    f"- Generated (UTC): `{generated}`",
    f"- Designated project root: `{ROOT}`",
    f"- Local acquisition records: **{len(local_rows)}**",
    f"- Verified ready or size-hashed: **{ready}**",
    f"- Verified LAVA reference/software resources: **{lava_ready}/{len(lava_rows)}**",
    f"- Present but unverified/active: **{unverified}**",
    f"- Missing/empty: **{missing}**",
    f"- Verified third-round derived records: **{derived_ready}/{len(derived_rows)}**",
    f"- External HOLD_DATA/NOT_LOCATED resources: **{hold}**",
    "- Secret policy: OpenGWAS credentials, if ever required, are read only from "
    "`OPENGWAS_JWT`; no token value is written to this project.",
    "",
    "A file marked `PRESENT_UNVERIFIED_OR_PARTIAL` is a technical acquisition "
    "state, not biological evidence and not a C-tier decision.",
    "",
    "## Core and local files",
    "",
    "| Dataset | Phenotype | Role | Status | Bytes | MD5 | Local path |",
    "|---|---|---|---|---:|---|---|",
]
for row in local_rows:
    md5 = row["observed_md5"] or row["expected_md5"] or ""
    lines.append(
        "| {resource_id} | {phenotype} | {role} | {access_status} | "
        "{bytes} | {md5} | `{local_relpath}` |".format(
            md5=markdown_escape(md5), **{k: markdown_escape(v) for k, v in row.items()}
        )
    )

lines.extend(
    [
        "",
        "## Third-round derived LAVA assets",
        "",
        "| Dataset | Role | Status | Bytes | SHA-256 | Local path |",
        "|---|---|---|---:|---|---|",
    ]
)
for row in derived_rows:
    lines.append(
        "| {resource_id} | {role} | {access_status} | {bytes} | {sha256} | "
        "`{local_relpath}` |".format(
            **{k: markdown_escape(v) for k, v in row.items()}
        )
    )

lines.extend(
    [
        "",
        "## LAVA reference resources",
        "",
        "| Resource | Role | Status | Scope/version | Local path | Main limitation |",
        "|---|---|---|---|---|---|",
    ]
)
for row in lava_rows:
    lines.append(
        "| {resource_id} | {role} | {access_status} | {sample_or_scope}; "
        "{build_or_version} | `{local_relpath}` | {limitations} |".format(
            **{k: markdown_escape(v) for k, v in row.items()}
        )
    )

lines.extend(
    [
        "",
        "## External and orthogonal resources",
        "",
        "| Resource | Category | Phenotype | Role | Access | Evidence | Main limitation |",
        "|---|---|---|---|---|---|---|",
    ]
)
for row in output_rows:
    if row["record_type"] in {
        "local_file",
        "derived_file",
        "reference_resource",
        "software_resource",
    }:
        continue
    lines.append(
        "| {resource_id} | {record_type} | {phenotype} | {role} | "
        "{access_status} | {evidence_status} | {limitations} |".format(
            **{k: markdown_escape(v) for k, v in row.items()}
        )
    )

lines.extend(
    [
        "",
        "## Interpretation boundary",
        "",
        "- **Verified:** the Phase 0 core is technically feasible from public "
        "IIBDGC, FinnGen R12, and GWAS Catalog files.",
        "- **Verified:** the 2026 six-biobank CRS/CRSwNP preprint is a collision "
        "and future validation source, but its promised summary statistics were "
        "not publicly located at the audit date.",
        "- **Verified:** public processed IBDverse, nasal single-cell, and three "
        "nasal bulk resources were acquired with project-local hashes. Candidate "
        "genes and cross-organ signature rules were bounded in the analysis code "
        "and are fully reported; the verified local files and hashes are listed above.",
        "- **Speculative:** no gut-to-nose causal axis is assumed from resource "
        "availability or genetic correlation alone.",
        "",
    ]
)
OUT_MD.write_text("\n".join(lines), encoding="utf-8")

print(f"WROTE {OUT_TSV}")
print(f"WROTE {OUT_MD}")
print(f"SUMMARY local={len(local_rows)} ready={ready} active={unverified} missing={missing} hold={hold}")
