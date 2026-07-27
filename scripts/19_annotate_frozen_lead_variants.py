#!/usr/bin/env python3
"""Annotate frozen lead variants with official Ensembl GRCh37 VEP."""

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
OUT = ROOT / "results/frozen_lead_variant_annotation.tsv"
RAW = ROOT / "results/ensembl_grch37_frozen_lead_vep.json"
BASE = "https://grch37.rest.ensembl.org"


def fetch(url: str) -> object:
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
    registry = list(csv.DictReader(handle, delimiter="\t"))

rows: list[dict[str, object]] = []
raw: list[dict[str, object]] = []
for interval in registry:
    snp = interval["core_top_snp"]
    url = f"{BASE}/vep/human/id/{snp}?regulatory=1"
    response = fetch(url)
    if not isinstance(response, list) or not response:
        raise ValueError(f"Empty VEP response for {snp}")
    record = response[0]
    transcript = record.get("transcript_consequences", [])
    protein_coding = [
        consequence
        for consequence in transcript
        if consequence.get("biotype") == "protein_coding"
    ]
    gene_symbols = sorted(
        {
            str(consequence["gene_symbol"])
            for consequence in protein_coding
            if consequence.get("gene_symbol")
        }
    )
    consequence_terms = sorted(
        {
            str(term)
            for consequence in protein_coding
            for term in consequence.get("consequence_terms", [])
        }
    )
    amino_acid_changes = sorted(
        {
            str(consequence["amino_acids"])
            for consequence in protein_coding
            if consequence.get("amino_acids")
        }
    )
    regulatory = record.get("regulatory_feature_consequences", [])
    regulatory_biotypes = sorted(
        {
            str(consequence["biotype"])
            for consequence in regulatory
            if consequence.get("biotype")
        }
    )
    rows.append(
        {
            "interval_id": interval["interval_id"],
            "lead_snp": snp,
            "chrom": record.get("seq_region_name", interval["chrom"]),
            "bp_grch37": record.get("start", interval["core_top_snp_bp"]),
            "most_severe_consequence": record.get(
                "most_severe_consequence", ""
            ),
            "protein_coding_gene_symbols": ";".join(gene_symbols),
            "protein_coding_consequence_terms": ";".join(consequence_terms),
            "amino_acid_changes_all_vep_alleles": ";".join(amino_acid_changes),
            "regulatory_biotypes": ";".join(regulatory_biotypes),
            "source_url": url,
            "annotation_status": "Verified_Ensembl_GRCh37_VEP",
            "causal_status": "NOT_ESTABLISHED",
        }
    )
    raw.append({"interval_id": interval["interval_id"], "url": url, "vep": response})

with OUT.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

RAW.write_text(
    json.dumps(
        {
            "generated_at_utc": datetime.now(timezone.utc).isoformat(),
            "assembly": "GRCh37",
            "source": "Ensembl GRCh37 VEP REST API",
            "records": raw,
        },
        indent=2,
    )
    + "\n",
    encoding="utf-8",
)
print(json.dumps(rows, indent=2))
