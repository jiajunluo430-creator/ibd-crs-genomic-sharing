#!/usr/bin/env python
"""Fetch bibliographic metadata for the Human Genomics submission reference set.

Only public Crossref metadata are queried. Raw records and a deterministic
Vancouver-style draft are written under the project reference directory.
"""

from __future__ import annotations

import csv
import html
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP")
OUT_DIR = ROOT / "reference" / "human_genomics"
RAW_DIR = OUT_DIR / "crossref"
OUT_TSV = OUT_DIR / "reference_metadata.tsv"
OUT_MD = OUT_DIR / "VANCOUVER_DRAFT.md"

DOIS = [
    "10.1097/MD.0000000000044402",
    "10.1002/alr.23425",
    "10.3390/diagnostics12102344",
    "10.4193/Rhin20.600",
    "10.1038/s41467-025-64847-4",
    "10.64898/2026.04.07.26350325",
    "10.1038/ng.3760",
    "10.1093/nar/gkac1010",
    "10.1038/s41586-022-05473-8",
    "10.1038/nature15393",
    "10.1038/ng.3211",
    "10.1038/ng.3406",
    "10.1371/journal.pgen.1004383",
    "10.1371/journal.pgen.1008720",
    "10.1002/gepi.20359",
    "10.1186/s13059-016-0974-4",
    "10.1038/s41586-026-10627-z",
    "10.1016/j.immuni.2025.08.009",
    "10.1164/rccm.201412-2278OC",
    "10.1183/13993003.00732-2019",
    "10.1016/j.jaci.2021.11.017",
    "10.1093/nar/gkv007",
    "10.1093/bioinformatics/btp616",
    "10.1038/s41467-021-25960-2",
    "10.1038/s41467-020-19894-4",
    "10.1101/060012",
    "10.1073/pnas.0506580102",
    "10.1111/j.2517-6161.1995.tb02031.x",
    "10.1016/j.cell.2021.04.048",
    "10.1093/nar/30.1.207",
    "10.1093/nar/gkx965",
]


def clean(value: str | None) -> str:
    if not value:
        return ""
    value = re.sub(r"<[^>]+>", "", value)
    return re.sub(r"\s+", " ", html.unescape(value)).strip()


def first(record: dict, key: str) -> str:
    value = record.get(key)
    if isinstance(value, list):
        return clean(str(value[0])) if value else ""
    return clean(str(value)) if value is not None else ""


def date_year(record: dict) -> str:
    for key in ("published-print", "published", "published-online", "issued"):
        parts = record.get(key, {}).get("date-parts", [])
        if parts and parts[0]:
            return str(parts[0][0])
    return ""


def author_name(author: dict) -> str:
    family = clean(author.get("family"))
    given = clean(author.get("given"))
    initials = "".join(part[0] for part in re.findall(r"[A-Za-z]+", given) if part)
    return f"{family} {initials}".strip()


def authors_text(record: dict) -> str:
    authors = [author_name(a) for a in record.get("author", [])]
    authors = [a for a in authors if a]
    if len(authors) > 6:
        return ", ".join(authors[:6]) + ", et al."
    return ", ".join(authors)


def vancouver(record: dict, doi: str) -> str:
    authors = authors_text(record)
    title = first(record, "title").rstrip(".")
    journal = first(record, "short-container-title") or first(record, "container-title")
    year = date_year(record)
    volume = first(record, "volume")
    issue = first(record, "issue")
    page = first(record, "page") or first(record, "article-number")
    locator = volume
    if issue:
        locator += f"({issue})"
    if page:
        locator += f":{page}"
    publication = f"{journal}. {year}"
    if locator:
        publication += f";{locator}"
    publication += "."
    return f"{authors}. {title}. {publication} doi:{doi}."


def fetch(doi: str) -> dict:
    encoded = urllib.parse.quote(doi, safe="")
    request = urllib.request.Request(
        f"https://api.crossref.org/works/{encoded}",
        headers={
            "User-Agent": "IBD-CRS-QDP-reference-audit/1.0 (mailto:noreply@example.invalid)",
            "Accept": "application/json",
        },
    )
    with urllib.request.urlopen(request, timeout=30) as response:
        payload = json.load(response)
    return payload["message"]


def main() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, str]] = []
    citations: list[str] = []
    for index, doi in enumerate(DOIS, start=1):
        try:
            record = fetch(doi)
            status = "ok"
            error = ""
            (RAW_DIR / f"{index:02d}.json").write_text(
                json.dumps(record, ensure_ascii=False, indent=2),
                encoding="utf-8",
            )
            citation = vancouver(record, doi)
        except (urllib.error.URLError, TimeoutError, KeyError, json.JSONDecodeError) as exc:
            record = {}
            status = "error"
            error = str(exc)
            citation = f"[METADATA FETCH FAILED] doi:{doi}"
        rows.append(
            {
                "order": str(index),
                "doi": doi,
                "status": status,
                "authors": authors_text(record),
                "title": first(record, "title"),
                "journal": first(record, "short-container-title")
                or first(record, "container-title"),
                "year": date_year(record),
                "volume": first(record, "volume"),
                "issue": first(record, "issue"),
                "page_or_article": first(record, "page")
                or first(record, "article-number"),
                "error": error,
            }
        )
        citations.append(f"{index}. {citation}")
        time.sleep(0.2)

    with OUT_TSV.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    OUT_MD.write_text(
        "# Crossref-derived Vancouver reference draft\n\n"
        "Metadata were retrieved programmatically and require final human verification against the version of record.\n\n"
        + "\n\n".join(citations)
        + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
