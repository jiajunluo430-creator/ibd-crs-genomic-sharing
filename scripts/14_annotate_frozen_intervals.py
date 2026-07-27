#!/usr/bin/env python3
"""Annotate frozen intervals against the official Ensembl GRCh37 REST API.

This is proximity annotation only. It does not promote a nearby or
lead-containing gene to a causal gene.
"""

from __future__ import annotations

import csv
import json
import urllib.request
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive project root")

REGISTRY = ROOT / "results/robust_interval_registry.tsv"
OUT_TSV = ROOT / "results/robust_interval_gene_annotation.tsv"
OUT_JSON = ROOT / "results/ensembl_grch37_frozen_intervals.json"
BASE = "https://grch37.rest.ensembl.org"


def fetch_json(url: str) -> object:
    request = urllib.request.Request(
        url,
        headers={
            "Accept": "application/json",
            "Content-Type": "application/json",
            "User-Agent": "IBD-CRS-QDP/1.0",
        },
    )
    with urllib.request.urlopen(request, timeout=120) as response:
        return json.load(response)


with REGISTRY.open("r", encoding="utf-8", newline="") as handle:
    intervals = list(csv.DictReader(handle, delimiter="\t"))

raw_snapshots: list[dict[str, object]] = []
annotation_rows: list[dict[str, object]] = []
for interval in intervals:
    chrom = int(interval["chrom"])
    start = int(interval["start"])
    end = int(interval["end"])
    lead_bp = int(interval["core_top_snp_bp"])
    url = (
        f"{BASE}/overlap/region/human/"
        f"{chrom}:{start}-{end}?feature=gene"
    )
    records = fetch_json(url)
    if not isinstance(records, list):
        raise TypeError(f"Unexpected Ensembl response for {interval['interval_id']}")
    raw_snapshots.append(
        {
            "interval_id": interval["interval_id"],
            "source_url": url,
            "records": records,
        }
    )
    for record in records:
        if record.get("biotype") != "protein_coding":
            continue
        gene_start = int(record["start"])
        gene_end = int(record["end"])
        contains_lead = gene_start <= lead_bp <= gene_end
        if contains_lead:
            distance = 0
        else:
            distance = min(abs(lead_bp - gene_start), abs(lead_bp - gene_end))
        annotation_rows.append(
            {
                "interval_id": interval["interval_id"],
                "chrom": chrom,
                "interval_start": start,
                "interval_end": end,
                "lead_snp": interval["core_top_snp"],
                "lead_bp_grch37": lead_bp,
                "gene_symbol": record.get("external_name", ""),
                "ensembl_gene_id": record.get("gene_id", record.get("id", "")),
                "gene_start_grch37": gene_start,
                "gene_end_grch37": gene_end,
                "lead_inside_gene": contains_lead,
                "distance_to_gene_bp": distance,
                "annotation_scope": "protein_coding_overlap_proximity_only",
                "causal_status": "NOT_ESTABLISHED",
                "source_url": url,
            }
        )

annotation_rows.sort(
    key=lambda row: (
        int(row["chrom"]),
        int(row["distance_to_gene_bp"]),
        str(row["gene_symbol"]),
    )
)
with OUT_TSV.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(
        handle, fieldnames=list(annotation_rows[0]), delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(annotation_rows)

OUT_JSON.write_text(
    json.dumps(
        {
            "generated_at_utc": datetime.now(timezone.utc).isoformat(),
            "assembly": "GRCh37",
            "source": "Ensembl GRCh37 REST API",
            "interpretation": (
                "Protein-coding overlap and lead-SNP proximity only; "
                "no causal-gene claim."
            ),
            "intervals": raw_snapshots,
        },
        indent=2,
    )
    + "\n",
    encoding="utf-8",
)

lead_genes: dict[str, list[str]] = {}
for row in annotation_rows:
    if bool(row["lead_inside_gene"]):
        lead_genes.setdefault(str(row["interval_id"]), []).append(
            str(row["gene_symbol"])
        )
print(json.dumps({"lead_containing_genes": lead_genes}, indent=2))
