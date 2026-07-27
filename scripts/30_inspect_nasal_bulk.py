#!/usr/bin/env python3
"""Parse GEO bulk-transcriptome metadata without inferring undocumented labels."""

from __future__ import annotations

import csv
import gzip
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive root")

DATA = ROOT / "data" / "orthogonal" / "nasal_bulk"
RESULTS = ROOT / "results"
RESULTS.mkdir(parents=True, exist_ok=True)


def parse_series_matrix(path: Path) -> tuple[pd.DataFrame, dict[str, object]]:
    sample_rows: list[tuple[str, list[str]]] = []
    key_counts: Counter[str] = Counter()
    table_header: list[str] | None = None
    table_rows = 0
    inside_table = False

    with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as handle:
        for values in csv.reader(handle, delimiter="\t"):
            if not values:
                continue
            key = values[0]
            if key == "!series_matrix_table_begin":
                inside_table = True
                continue
            if key == "!series_matrix_table_end":
                inside_table = False
                continue
            if inside_table:
                if table_header is None:
                    table_header = [value.strip('"') for value in values]
                else:
                    table_rows += 1
                continue
            if not key.startswith("!Sample_"):
                continue
            key_counts[key] += 1
            unique_key = (
                key if key_counts[key] == 1 else f"{key}_{key_counts[key]}"
            )
            sample_rows.append(
                (unique_key, [value.strip('"') for value in values[1:]])
            )

    n_samples = max((len(values) for _, values in sample_rows), default=0)
    columns = {
        key: values
        for key, values in sample_rows
        if len(values) == n_samples
    }
    metadata = pd.DataFrame(columns)
    metadata.insert(0, "series", path.name.split("_series_matrix")[0])
    metadata.insert(1, "sample_index", range(1, len(metadata) + 1))
    summary = {
        "series": path.name.split("_series_matrix")[0],
        "n_samples": len(metadata),
        "n_metadata_columns": len(metadata.columns) - 2,
        "matrix_table_rows": table_rows,
        "matrix_table_columns": len(table_header or []),
        "matrix_table_header": table_header,
        "varying_metadata": {
            column: int(metadata[column].nunique(dropna=False))
            for column in metadata.columns
            if column not in {"series", "sample_index"}
            and metadata[column].nunique(dropna=False) > 1
        },
        "metadata_fields_containing_RHP": [
            column
            for column in metadata.columns
            if metadata[column].astype(str).str.contains("RHP", case=False).any()
        ],
    }
    return metadata, summary


series_files = sorted(DATA.glob("GSE*_series_matrix.txt.gz"))
all_metadata: list[pd.DataFrame] = []
summaries: list[dict[str, object]] = []
for series_file in series_files:
    metadata, summary = parse_series_matrix(series_file)
    all_metadata.append(metadata)
    summaries.append(summary)
    metadata.to_csv(
        RESULTS / f"{summary['series']}_sample_metadata.tsv",
        sep="\t",
        index=False,
    )

combined = pd.concat(all_metadata, ignore_index=True, sort=False)
combined.to_csv(
    RESULTS / "nasal_bulk_geo_metadata.tsv",
    sep="\t",
    index=False,
)

count_summaries: dict[str, object] = {}
for count_file in sorted(DATA.glob("*count*.txt.gz")):
    frame = pd.read_csv(count_file, sep="\t", nrows=5)
    count_summaries[count_file.name] = {
        "columns": frame.columns.tolist(),
        "n_columns": int(len(frame.columns)),
        "candidate_gene_column_names": [
            column
            for column in frame.columns
            if column.lower() in {"gene_name", "gene_symbol", "geneid", "gene_id"}
        ],
    }

output = {
    "generated_utc": datetime.now(timezone.utc).isoformat(),
    "series": summaries,
    "count_files": count_summaries,
    "rule": (
        "No sample label or count-column mapping is accepted unless it is explicit "
        "in GEO metadata, the processed matrix, or the source publication."
    ),
}
(RESULTS / "nasal_bulk_geo_inspection.json").write_text(
    json.dumps(output, indent=2),
    encoding="utf-8",
)
print(json.dumps(output, indent=2))
