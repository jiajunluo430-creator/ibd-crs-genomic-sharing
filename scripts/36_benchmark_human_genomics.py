#!/usr/bin/env python
"""Quantify recent Human Genomics Research-article benchmarks.

The script reads only files already stored under the project root and writes a
compact TSV/Markdown benchmark used to calibrate the submission manuscript.
Counts are intended as editorial comparators, not bibliometric measurements.
"""

from __future__ import annotations

import csv
import re
from html.parser import HTMLParser
from pathlib import Path
from statistics import median

from pypdf import PdfReader


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP")
BENCHMARK_DIR = ROOT / "literature" / "human_genomics_benchmark"
OUT_TSV = BENCHMARK_DIR / "human_genomics_article_benchmark.tsv"
OUT_MD = BENCHMARK_DIR / "HUMAN_GENOMICS_ARTICLE_BENCHMARK.md"

WORD_RE = re.compile(r"[A-Za-z]+(?:['-][A-Za-z]+)*|\d+(?:\.\d+)?")


def words(text: str) -> int:
    return len(WORD_RE.findall(text))


def normalise(text: str) -> str:
    return re.sub(r"\s+", " ", text).strip()


def slice_between(text: str, starts: tuple[str, ...], stops: tuple[str, ...]) -> str:
    start_positions = []
    for marker in starts:
        match = re.search(rf"(?im)^\s*{re.escape(marker)}\s*$", text)
        if match:
            start_positions.append(match.end())
    if not start_positions:
        return ""
    start = min(start_positions)
    stop_positions = []
    for marker in stops:
        match = re.search(rf"(?im)^\s*{re.escape(marker)}\s*$", text[start:])
        if match:
            stop_positions.append(start + match.start())
    stop = min(stop_positions) if stop_positions else len(text)
    return text[start:stop]


def pdf_metrics(path: Path, title: str, year: int, focus: str) -> dict[str, object]:
    reader = PdfReader(path)
    text = "\n".join((page.extract_text() or "") for page in reader.pages)
    abstract = slice_between(
        text,
        ("Abstract",),
        ("Keywords", "Background", "Introduction"),
    )
    main = slice_between(
        text,
        ("Introduction", "Background"),
        (
            "Data availability",
            "Availability of data and materials",
            "Abbreviations",
            "References",
        ),
    )
    ref_text = slice_between(
        text,
        ("References",),
        ("Acknowledgements", "Author contributions", "Publisher's Note"),
    )
    ref_numbers = {
        int(n)
        for n in re.findall(r"(?m)^\s*(\d{1,3})[\.\s]", ref_text)
        if int(n) < 300
    }
    figure_numbers = {
        int(n)
        for n in re.findall(r"\bFig(?:ure)?\.?\s*(\d{1,2})\b", main, flags=re.I)
    }
    main_without_supplement_tables = re.sub(
        r"\bSupplement(?:ary)?\s+Table\s*\d{1,2}\b",
        "",
        main,
        flags=re.I,
    )
    table_numbers = {
        int(n)
        for n in re.findall(
            r"\bTable\s*(\d{1,2})\b",
            main_without_supplement_tables,
            flags=re.I,
        )
    }
    return {
        "article": title,
        "year": year,
        "focus": focus,
        "source_type": "published PDF",
        "pages": len(reader.pages),
        "abstract_words": words(abstract),
        "main_text_words_approx": words(main),
        "main_figures": max(figure_numbers, default=0),
        "main_tables": max(table_numbers, default=0),
        "references": max(ref_numbers, default=0),
        "source_file": path.name,
    }


class ArticleHTMLParser(HTMLParser):
    """Collect ordered prose blocks, figure text, and reference identifiers."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.blocks: list[tuple[str, str]] = []
        self.active_tag: str | None = None
        self.active_text: list[str] = []
        self.in_figure = False
        self.figure_text: list[str] = []
        self.figures: list[str] = []
        self.reference_ids: set[str] = set()

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        attrs_dict = dict(attrs)
        if self.active_tag is None and tag in {"h2", "h3", "p"}:
            self.active_tag = tag
            self.active_text = []
        if tag == "figure":
            self.in_figure = True
            self.figure_text = []
        if tag == "li":
            identifier = attrs_dict.get("id") or ""
            if re.fullmatch(r"(?:CR|R)\d+", identifier):
                self.reference_ids.add(identifier)

    def handle_endtag(self, tag: str) -> None:
        if self.active_tag == tag:
            self.blocks.append((tag, normalise(" ".join(self.active_text))))
            self.active_tag = None
            self.active_text = []
        if tag == "figure" and self.in_figure:
            self.figures.append(normalise(" ".join(self.figure_text)))
            self.in_figure = False
            self.figure_text = []

    def handle_data(self, data: str) -> None:
        if self.active_tag is not None:
            self.active_text.append(data)
        if self.in_figure:
            self.figure_text.append(data)


def section_text_from_blocks(
    blocks: list[tuple[str, str]],
    start_labels: set[str],
    stop_labels: set[str],
) -> str:
    collecting = False
    chunks: list[str] = []
    for tag, text in blocks:
        label = normalise(text).lower()
        if not collecting and tag in {"h2", "h3"} and label in start_labels:
            collecting = True
            continue
        if collecting and tag == "h2" and label in stop_labels:
            break
        if collecting and text:
            chunks.append(text)
    return "\n".join(chunks)


def html_metrics(
    path: Path,
    title: str,
    year: int,
    focus: str,
    published_pages: int | str,
) -> dict[str, object]:
    parser = ArticleHTMLParser()
    parser.feed(path.read_text(encoding="utf-8"))
    abstract = section_text_from_blocks(
        parser.blocks,
        {"abstract"},
        {"introduction", "background", "supplementary information"},
    )
    main = section_text_from_blocks(
        parser.blocks,
        {"introduction", "background"},
        {
            "data availability",
            "availability of data and materials",
            "abbreviations",
            "references",
            "acknowledgements",
        },
    )
    main_figures = []
    for figure_text in parser.figures:
        match = re.search(r"\bFig(?:ure)?\.?\s*(\d{1,2})\b", figure_text, flags=re.I)
        if match:
            main_figures.append(int(match.group(1)))
    main_without_supplement_tables = re.sub(
        r"\bSupplement(?:ary)?\s+Table\s*\d{1,2}\b",
        "",
        main,
        flags=re.I,
    )
    tables = [
        int(n)
        for n in re.findall(
            r"\bTable\s*(\d{1,2})\b",
            main_without_supplement_tables,
            flags=re.I,
        )
    ]
    return {
        "article": title,
        "year": year,
        "focus": focus,
        "source_type": "PMC full-text HTML",
        "pages": published_pages,
        "abstract_words": words(abstract),
        "main_text_words_approx": words(main),
        "main_figures": max(main_figures, default=0),
        "main_tables": max(tables, default=0),
        "references": len(parser.reference_ids),
        "source_file": path.name,
    }


def main() -> None:
    records = [
        html_metrics(
            BENCHMARK_DIR / "2025_C4BPA_integrative_multiomics_pmc.html",
            "Identification of C4BPA as a genetically informed drug target in NSCLC",
            2025,
            "GWAS/QTL/MR plus single-cell and bulk validation",
            13,
        ),
        html_metrics(
            BENCHMARK_DIR / "2026_HF_cancer_shared_genetics_pmc.html",
            "Shared genetic etiology of heart failure and related cancers",
            2026,
            "Cross-trait LDSC, pleiotropic loci, colocalization and multi-omics",
            "not recorded",
        ),
        pdf_metrics(
            BENCHMARK_DIR / "2025_TED_bulk_scRNA.pdf",
            "Hypoxia-associated signatures in thyroid eye disease",
            2025,
            "Bulk RNA-seq plus single-cell localization",
        ),
        pdf_metrics(
            BENCHMARK_DIR / "2025_congenital_WGS.pdf",
            "Trio whole-genome sequencing for congenital anomalies",
            2025,
            "Human genetics pipeline and clinical interpretation",
        ),
    ]

    fields = list(records[0])
    with OUT_TSV.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(records)

    med_main = median(int(r["main_text_words_approx"]) for r in records)
    med_refs = median(int(r["references"]) for r in records)
    med_figs = median(int(r["main_figures"]) for r in records)
    lines = [
        "# Human Genomics recent Research-article benchmark",
        "",
        "Editorial calibration set: four recent open-access Research articles selected for overlap with statistical genetics, integrative transcriptomics, single-cell analysis, or clinical genomics.",
        "",
        "| Year | Article | Focus | Pages | Abstract words | Main-text words (approx.) | Main figures | Main tables | References |",
        "|---:|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for record in records:
        lines.append(
            "| {year} | {article} | {focus} | {pages} | {abstract_words} | "
            "{main_text_words_approx} | {main_figures} | {main_tables} | {references} |".format(
                **record
            )
        )
    lines.extend(
        [
            "",
            "## Working calibration for this manuscript",
            "",
            f"- Target approximately 5,000-6,500 main-text words; the benchmark median by this extraction is {med_main:,.0f}.",
            "- Use the four-part structured abstract seen in recent published Research articles while remaining below the journal's 350-word limit.",
            f"- Six main composite figures are within the observed range (benchmark median {med_figs:g}); keep detailed sensitivity displays in the supplement.",
            f"- A focused reference list of roughly 35-50 primary and methodological sources is proportionate for this narrower study (benchmark median {med_refs:g}).",
            "- Prioritize clean study-design, forest/heat-map, locus, and cell-type panels; avoid decorative machine-learning diagrams and duplicated evidence panels.",
            "",
            "Counts are approximate because publisher HTML/PDF extraction can include headings and captions. They are used only to calibrate manuscript scale.",
            "",
        ]
    )
    OUT_MD.write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
