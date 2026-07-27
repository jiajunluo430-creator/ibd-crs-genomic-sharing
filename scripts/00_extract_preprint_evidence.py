#!/usr/bin/env python3
"""Extract auditable text evidence from the pivotal 2026 CRS/CRSwNP preprint."""

from __future__ import annotations

import json
from pathlib import Path

import pdfplumber


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive project root")

PDF = ROOT / "literature" / "Yuan_2026_medRxiv_full.pdf"
TEXT_OUT = ROOT / "literature" / "Yuan_2026_medRxiv_full.extracted.txt"
EVIDENCE_OUT = ROOT / "literature" / "Yuan_2026_medRxiv_evidence.json"

TERMS = (
    "data availability",
    "gwas catalog",
    "million veteran program",
    "mvp",
    "all of us",
    "uk biobank",
    "finngen",
    "biovu",
    "summary statistics",
)


def main() -> None:
    pages: list[str] = []
    hits: dict[str, list[int]] = {term: [] for term in TERMS}
    with pdfplumber.open(PDF) as pdf:
        for page_number, page in enumerate(pdf.pages, start=1):
            text = page.extract_text(x_tolerance=2, y_tolerance=3) or ""
            pages.append(f"\n===== PAGE {page_number} =====\n{text}\n")
            lowered = text.lower()
            for term in TERMS:
                if term in lowered:
                    hits[term].append(page_number)

    TEXT_OUT.write_text("".join(pages), encoding="utf-8")
    evidence = {
        "source_pdf": str(PDF),
        "page_count": len(pages),
        "term_pages_1_based": hits,
        "text_output": str(TEXT_OUT),
    }
    EVIDENCE_OUT.write_text(
        json.dumps(evidence, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(evidence, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()

