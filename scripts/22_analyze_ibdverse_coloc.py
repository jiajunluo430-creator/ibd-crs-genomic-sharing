#!/usr/bin/env python3
"""Query frozen positional genes in official IBDverse GWAS/sc-eQTL colocs."""

from __future__ import annotations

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

ARCHIVE = ROOT / "data/orthogonal/ibdverse/S-BSST2922_base_coloc.zip"
ANNOTATION = (
    ROOT / "data/orthogonal/ibdverse/IBDverse_multitissue_annotation.csv"
)
REGISTRY = ROOT / "results/robust_interval_registry.tsv"
GENE_ANNOTATION = ROOT / "results/robust_interval_gene_annotation.tsv"
OUT = ROOT / "results/ibdverse_candidate_sceqtl_coloc.tsv"
SUMMARY = ROOT / "results/ibdverse_candidate_sceqtl_coloc_summary.json"
CANDIDATES = {
    "ENSG00000112182": "BACH2",
    "ENSG00000111252": "SH2B3",
    "ENSG00000166949": "SMAD3",
    "ENSG00000184939": "ZFP90",
}


annotations = pd.read_csv(ANNOTATION)
annotation_map = {
    str(row["leiden"]): {
        "category": str(row["Category"]),
        "cell_type": str(row["Cell type"]),
    }
    for row in annotations.to_dict("records")
}
TISSUE_MAP = {
    "blood": "blood",
    "ct": "cross_tissue",
    "r": "rectum",
    "ti": "terminal_ileum",
}


def decode_condition(value: str) -> tuple[str, str, str, str, str]:
    remainder = value.removeprefix("dMean__")
    if remainder.endswith("_all"):
        remainder = remainder[: -len("_all")]
    tissue_code = ""
    cluster = remainder
    for code in sorted(TISSUE_MAP, key=len, reverse=True):
        suffix = f"_{code}"
        if remainder.endswith(suffix):
            tissue_code = code
            cluster = remainder[: -len(suffix)]
            break
    annotation = annotation_map.get(cluster)
    if annotation:
        category = annotation["category"]
        cell_type = annotation["cell_type"]
        leiden = cluster
    else:
        category = cluster
        cell_type = f"Aggregate_{cluster}" if cluster else ""
        leiden = ""
    return (
        leiden,
        category,
        cell_type,
        tissue_code,
        TISSUE_MAP.get(tissue_code, tissue_code),
    )


registry = pd.read_csv(REGISTRY, sep="\t")
gene_annotation = pd.read_csv(GENE_ANNOTATION, sep="\t")
lead_gene_rows = gene_annotation.loc[
    gene_annotation["lead_inside_gene"].astype("string").str.lower().eq("true")
]
gene_intervals = {
    str(row.gene_symbol): {
        "interval_id": str(row.interval_id),
        "chrom": int(row.chrom),
        "start": int(row.interval_start),
        "end": int(row.interval_end),
    }
    for row in lead_gene_rows.itertuples(index=False)
    if str(row.gene_symbol) in set(CANDIDATES.values())
}

frames: list[pd.DataFrame] = []
with zipfile.ZipFile(ARCHIVE) as archive:
    for member in sorted(archive.namelist()):
        trait = member.removesuffix(".gz")
        raw = archive.read(member)
        with gzip.GzipFile(fileobj=io.BytesIO(raw)) as handle:
            frame = pd.read_csv(handle, sep="\t")
        frame = frame.loc[frame["phenotype_id"].isin(CANDIDATES)].copy()
        frame.insert(0, "source_member", member)
        frame.insert(1, "gwas_trait_file", trait)
        frames.append(frame)

combined = pd.concat(frames, ignore_index=True)
combined["gene_symbol"] = combined["phenotype_id"].map(CANDIDATES)
decoded = combined["condition_name"].map(decode_condition)
combined[
    ["leiden", "cell_category", "cell_type", "tissue_code", "tissue"]
] = pd.DataFrame(
    decoded.tolist(), index=combined.index
)
combined["PP4_over_PP3_plus_PP4"] = combined["PP.H4.abf"] / (
    combined["PP.H3.abf"] + combined["PP.H4.abf"]
)
combined["classification"] = "NO_SUPPORT"
combined.loc[
    (combined["PP.H4.abf"] >= 0.5)
    & (combined["PP4_over_PP3_plus_PP4"] >= 0.8),
    "classification",
] = "SUGGESTIVE"
combined.loc[
    (combined["PP.H4.abf"] >= 0.8)
    & (combined["PP4_over_PP3_plus_PP4"] >= 0.8),
    "classification",
] = "STRONG"

combined["interval_id"] = combined["gene_symbol"].map(
    lambda gene: gene_intervals.get(str(gene), {}).get("interval_id", "")
)
combined["gwas_lead_in_frozen_interval"] = combined.apply(
    lambda row: (
        int(row["chr"]) == gene_intervals[str(row["gene_symbol"])]["chrom"]
        and gene_intervals[str(row["gene_symbol"])]["start"]
        <= int(row["gwas_lead_pos"])
        <= gene_intervals[str(row["gene_symbol"])]["end"]
    ),
    axis=1,
)
combined["qtl_lead_in_frozen_interval"] = combined.apply(
    lambda row: (
        int(row["chr"]) == gene_intervals[str(row["gene_symbol"])]["chrom"]
        and gene_intervals[str(row["gene_symbol"])]["start"]
        <= int(row["qtl_lead_pos"])
        <= gene_intervals[str(row["gene_symbol"])]["end"]
    ),
    axis=1,
)
combined["orthogonal_frozen_interval_support"] = (
    combined["classification"].eq("STRONG")
    & combined["gwas_lead_in_frozen_interval"]
    & combined["qtl_lead_in_frozen_interval"]
)
combined["evidence_status"] = "Verified_numeric_IBDverse"
combined["independence_status"] = (
    "FUNCTIONAL_TRIANGULATION_NOT_INDEPENDENT_GWAS_REPLICATION"
)
combined["causal_status"] = "NOT_ESTABLISHED"
combined.sort_values(
    [
        "gene_symbol",
        "gwas_trait",
        "orthogonal_frozen_interval_support",
        "PP.H4.abf",
    ],
    ascending=[True, True, False, False],
    inplace=True,
)
combined.to_csv(OUT, sep="\t", index=False)

support = combined.loc[combined["orthogonal_frozen_interval_support"]]
summary = {
    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    "source": "EBI BioStudies S-BSST2922 IBDverse base_coloc.zip",
    "classification": (
        "Strong: PP4 >= 0.8 and PP4/(PP3+PP4) >= 0.8; frozen-interval "
        "support additionally requires both GWAS and eQTL leads inside the "
        "corresponding interval."
    ),
    "n_candidate_rows": len(combined),
    "n_frozen_interval_strong_rows": len(support),
    "strong_support_by_gene": {
        gene: {
            "n_rows": int(len(group)),
            "gwas_traits": sorted(group["gwas_trait"].astype(str).unique()),
            "tissues": sorted(group["tissue"].astype(str).unique()),
            "cell_types": sorted(group["cell_type"].astype(str).unique()),
            "max_pp4": float(group["PP.H4.abf"].max()),
        }
        for gene, group in support.groupby("gene_symbol")
    },
    "candidate_presence": {
        gene: {
            "n_rows": int(combined["gene_symbol"].eq(gene).sum()),
            "n_strong_frozen_interval_rows": int(
                support["gene_symbol"].eq(gene).sum()
            ),
        }
        for gene in sorted(CANDIDATES.values())
    },
    "claim_boundary": (
        "IBDverse reuses IBD/CD/UC genetic signals and therefore provides "
        "cell-resolved eQTL functional triangulation, not independent genetic "
        "replication or proof of a causal gene."
    ),
}
SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
print(json.dumps(summary, indent=2))
