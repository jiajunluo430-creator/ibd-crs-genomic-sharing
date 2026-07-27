#!/usr/bin/env python3
"""Annotate the three core-family FDR-significant LAVA blocks.

The output is a complete Ensembl GRCh37 overlap inventory, not a
causal-gene assignment. Raw API responses are retained for provenance.
"""

from __future__ import annotations

import csv
import json
import os
import tempfile
import urllib.request
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the designated F-drive root")

INPUT = ROOT / "results/lava/lava_fdr_significant_results.tsv"
OUT_TSV = ROOT / "tables/Table_S17_full_lava_block_genes_grch37.tsv"
OUT_JSON = ROOT / "results/lava/ensembl_grch37_lava_significant_blocks.json"
BASE = "https://grch37.rest.ensembl.org"


def atomic_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temp_name = tempfile.mkstemp(
        prefix=f"{path.name}.", suffix=".tmp", dir=path.parent
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
            handle.write(text)
        os.replace(temp_name, path)
    except Exception:
        try:
            os.unlink(temp_name)
        except FileNotFoundError:
            pass
        raise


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


with INPUT.open("r", encoding="utf-8", newline="") as handle:
    significant_rows = list(csv.DictReader(handle, delimiter="\t"))

blocks: dict[tuple[int, int, int, int], dict[str, object]] = {}
for row in significant_rows:
    key = (
        int(row["locus"]),
        int(row["chr"]),
        int(row["start"]),
        int(row["stop"]),
    )
    block = blocks.setdefault(
        key,
        {
            "locus": key[0],
            "chrom": key[1],
            "start": key[2],
            "stop": key[3],
            "pairs": [],
        },
    )
    block["pairs"].append(row["pair_id"])

if len(blocks) != 3:
    raise RuntimeError(
        f"Expected exactly 3 physical significant blocks, observed {len(blocks)}"
    )

raw_snapshots: list[dict[str, object]] = []
annotation_rows: list[dict[str, object]] = []
for key in sorted(blocks, key=lambda item: (item[1], item[2], item[0])):
    block = blocks[key]
    chrom = int(block["chrom"])
    start = int(block["start"])
    stop = int(block["stop"])
    url = f"{BASE}/overlap/region/human/{chrom}:{start}-{stop}?feature=gene"
    records = fetch_json(url)
    if not isinstance(records, list):
        raise TypeError(f"Unexpected Ensembl response for LAVA block {key[0]}")
    pairs = sorted(set(str(pair) for pair in block["pairs"]))
    raw_snapshots.append(
        {
            "locus": int(block["locus"]),
            "chrom": chrom,
            "start": start,
            "stop": stop,
            "supporting_significant_pairs": pairs,
            "source_url": url,
            "records": records,
        }
    )
    for record in records:
        gene_start = int(record["start"])
        gene_stop = int(record["end"])
        annotation_rows.append(
            {
                "lava_locus": int(block["locus"]),
                "chrom": chrom,
                "block_start_grch37": start,
                "block_stop_grch37": stop,
                "block_width_bp": stop - start + 1,
                "supporting_significant_pairs": ";".join(pairs),
                "gene_symbol": record.get("external_name", ""),
                "ensembl_gene_id": record.get(
                    "gene_id", record.get("id", "")
                ),
                "gene_biotype": record.get("biotype", ""),
                "gene_start_grch37": gene_start,
                "gene_stop_grch37": gene_stop,
                "strand": record.get("strand", ""),
                "fully_contained_in_block": (
                    gene_start >= start and gene_stop <= stop
                ),
                "annotation_scope": (
                    "complete_gene_overlap_inventory_proximity_only"
                ),
                "causal_status": "NOT_ESTABLISHED",
                "source": "Ensembl_GRCh37_REST",
                "source_url": url,
            }
        )

annotation_rows.sort(
    key=lambda row: (
        int(row["chrom"]),
        int(row["block_start_grch37"]),
        int(row["gene_start_grch37"]),
        str(row["gene_symbol"]),
    )
)
if not annotation_rows:
    raise RuntimeError("No Ensembl genes returned for significant LAVA blocks")

fieldnames = list(annotation_rows[0])
lines: list[str] = []
with tempfile.TemporaryFile(mode="w+", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(annotation_rows)
    handle.seek(0)
    lines.append(handle.read())
atomic_text(OUT_TSV, "".join(lines))

payload = {
    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    "assembly": "GRCh37",
    "source": "Ensembl GRCh37 REST API",
    "n_physical_blocks": len(blocks),
    "n_gene_records": len(annotation_rows),
    "interpretation": (
        "Complete gene-overlap inventory for the three physical blocks "
        "with core-family FDR-significant LAVA rows. Block membership and "
        "proximity do not establish a causal variant or causal gene."
    ),
    "blocks": raw_snapshots,
}
atomic_text(OUT_JSON, json.dumps(payload, indent=2) + "\n")

summary: dict[str, object] = {
    "n_physical_blocks": len(blocks),
    "n_gene_records": len(annotation_rows),
    "protein_coding_by_locus": {},
}
for locus in sorted({int(row["lava_locus"]) for row in annotation_rows}):
    symbols = sorted(
        {
            str(row["gene_symbol"])
            for row in annotation_rows
            if int(row["lava_locus"]) == locus
            and row["gene_biotype"] == "protein_coding"
            and row["gene_symbol"]
        }
    )
    summary["protein_coding_by_locus"][str(locus)] = symbols
print(json.dumps(summary, indent=2))
