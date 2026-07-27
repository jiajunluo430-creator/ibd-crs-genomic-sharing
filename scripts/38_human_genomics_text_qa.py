"""Audit Human Genomics submission text for structure, counts, and internal labels."""

from __future__ import annotations

import json
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
if ROOT != Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP"):
    raise RuntimeError(f"Unexpected project root: {ROOT}")

MANUSCRIPT = ROOT / "MANUSCRIPT_DRAFT.md"
LEGENDS = ROOT / "FIGURE_LEGENDS.md"
TITLE_PAGE = ROOT / "TITLE_PAGE_HUMAN_GENOMICS.md"
COVER_LETTER = ROOT / "COVER_LETTER_HUMAN_GENOMICS.md"
OUTPUT_DIR = ROOT / "outputs" / "human_genomics_submission"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

SECTION_ORDER = [
    "Abstract",
    "Background",
    "Methods",
    "Results",
    "Discussion",
    "Conclusions",
    "List of abbreviations",
    "Declarations",
    "Additional files",
    "References",
]
INTERNAL_PATTERNS = {
    "B2": re.compile(r"\bB2\b", re.I),
    "tier": re.compile(r"\btier\b", re.I),
    "evidence_label": re.compile(
        r"\b(?:verified|plausible|speculative)\s*:", re.I
    ),
    "fixed": re.compile(r"\bfixed\b", re.I),
    "frozen": re.compile(r"\bfrozen\b", re.I),
    "analysis_freeze": re.compile(r"\b(?:analysis|internal)\s+freeze\b", re.I),
    "analysis_gate": re.compile(r"\banalysis gate\b", re.I),
    "biological_stop": re.compile(r"\bbiological stop\b", re.I),
    "primary_pass": re.compile(r"\bprimary[- ]pass(?:es)?\b", re.I),
}


def word_count(text: str) -> int:
    return len(re.findall(r"\b[\w–—−]+\b", text, flags=re.UNICODE))


def extract_sections(text: str) -> dict[str, str]:
    matches = {
        match.group(1): match
        for match in re.finditer(
            r"(?m)^## (" + "|".join(map(re.escape, SECTION_ORDER)) + r")$",
            text,
        )
    }
    missing = [section for section in SECTION_ORDER if section not in matches]
    if missing:
        raise RuntimeError(f"Missing manuscript sections: {missing}")
    sections: dict[str, str] = {}
    for index, section in enumerate(SECTION_ORDER):
        start = matches[section].end()
        end = (
            matches[SECTION_ORDER[index + 1]].start()
            if index + 1 < len(SECTION_ORDER)
            else len(text)
        )
        sections[section] = text[start:end]
    return sections


def expand_citation_token(token: str) -> list[int]:
    values: list[int] = []
    for part in re.split(r"[, ]+", token):
        if not part:
            continue
        if "-" in part:
            start, end = map(int, part.split("-", 1))
            values.extend(range(start, end + 1))
        else:
            values.append(int(part))
    return values


manuscript_text = MANUSCRIPT.read_text(encoding="utf-8")
legend_text = LEGENDS.read_text(encoding="utf-8")
title_text = TITLE_PAGE.read_text(encoding="utf-8")
cover_text = COVER_LETTER.read_text(encoding="utf-8")
sections = extract_sections(manuscript_text)

reference_numbers = [
    int(value)
    for value in re.findall(r"(?m)^(\d+)\.\s", sections["References"])
]
body_before_references = manuscript_text.split("## References", 1)[0]
first_appearance: list[int] = []
for token in re.findall(r"\[([0-9,\- ]+)\]", body_before_references):
    for value in expand_citation_token(token):
        if value not in first_appearance:
            first_appearance.append(value)

legend_titles = []
legend_heading_matches = list(re.finditer(r"(?m)^## (.+)$", legend_text))
legend_sections = []
for index, match in enumerate(legend_heading_matches):
    title = match.group(1).strip()
    body_end = (
        legend_heading_matches[index + 1].start()
        if index + 1 < len(legend_heading_matches)
        else len(legend_text)
    )
    body = legend_text[match.end():body_end]
    legend_titles.append(
        {
            "title": title,
            "word_count": word_count(title.split(". ", 1)[-1]),
        }
    )
    legend_sections.append(
        {
            "title": title,
            "word_count": word_count(body),
        }
    )

main_figure_numbers = [
    int(match.group(1))
    for match in re.finditer(r"(?m)^## Figure (\d+)\.", legend_text)
]
supplementary_figure_numbers = [
    int(match.group(1))
    for match in re.finditer(
        r"(?m)^## Supplementary Figure (\d+)\.", legend_text
    )
]
boundary_phrases = {
    "abstract_method_contraction": (
        "contracted 30 historical gene-permutation discoveries to 1/102"
        in sections["Abstract"]
    ),
    "positive_concentration": (
        "Four of five family-FDR rotation positives arose from one GSE136825"
        in sections["Abstract"]
    ),
    "single_cell_sensitivity": (
        "single-cell arm yielded 1/806 passes and was sensitivity limited"
        in sections["Abstract"]
    ),
    "candidate_positive_family": (
        "six rows survived targeted FDR and all 10 rho estimates were positive"
        in sections["Abstract"]
    ),
    "smad3_positive_highlight": (
        "strongest convergence was the *SMAD3* block" in sections["Abstract"]
    ),
    "overlap_and_asthma_boundary": (
        "Sample-overlap adjustment preserved all 15 selected directions"
        in sections["Abstract"]
        and "estimates were available for 8/10 candidate"
        in sections["Abstract"]
        and "0/8 and 3/5, respectively, passed within-family FDR"
        in sections["Abstract"]
    ),
    "relaxed_full_comparison": (
        "0/102 active-CD versus 2/102 uninflamed-CD" in manuscript_text
    ),
    "psoriasis_asymmetry": (
        "8 psoriasis bulk tests versus 16 strict active-CD bulk tests"
        in manuscript_text
    ),
    "no_main_figure_7": not re.search(
        r"\b(?:Fig\.|Figure)\s*7\b", body_before_references
    ),
}

scan_files = {
    "MANUSCRIPT_DRAFT.md": manuscript_text,
    "FIGURE_LEGENDS.md": legend_text,
    "TITLE_PAGE_HUMAN_GENOMICS.md": title_text,
    "COVER_LETTER_HUMAN_GENOMICS.md": cover_text,
}
internal_hits: list[dict[str, object]] = []
for filename, text in scan_files.items():
    for line_number, line in enumerate(text.splitlines(), start=1):
        for label, pattern in INTERNAL_PATTERNS.items():
            if pattern.search(line):
                internal_hits.append(
                    {
                        "file": filename,
                        "line": line_number,
                        "pattern": label,
                        "text": line.strip(),
                    }
                )

scientific_sections = ["Background", "Methods", "Results", "Discussion", "Conclusions"]
scientific_main_word_count = sum(
    word_count(sections[section]) for section in scientific_sections
)
report = {
    "manuscript": str(MANUSCRIPT),
    "section_word_counts": {
        section: word_count(sections[section]) for section in SECTION_ORDER
    },
    "scientific_main_word_count": scientific_main_word_count,
    "scientific_main_near_5900": 5800 <= scientific_main_word_count <= 6100,
    "abstract_within_350_words": word_count(sections["Abstract"]) <= 350,
    "reference_count": len(reference_numbers),
    "reference_count_is_43": len(reference_numbers) == 43,
    "reference_numbers_contiguous": reference_numbers
    == list(range(1, len(reference_numbers) + 1)),
    "citation_first_appearance": first_appearance,
    "citations_strict_first_appearance": first_appearance
    == list(range(1, len(reference_numbers) + 1)),
    "uncited_reference_numbers": sorted(set(reference_numbers) - set(first_appearance)),
    "legend_titles": legend_titles,
    "legend_sections": legend_sections,
    "all_legend_titles_within_15_words": all(
        item["word_count"] <= 15 for item in legend_titles
    ),
    "all_legend_bodies_within_300_words": all(
        item["word_count"] <= 300 for item in legend_sections
    ),
    "main_figure_numbers": main_figure_numbers,
    "main_figures_are_exactly_1_to_6": main_figure_numbers
    == list(range(1, 7)),
    "supplementary_figure_numbers": supplementary_figure_numbers,
    "supplementary_figures_are_exactly_1_to_5": (
        supplementary_figure_numbers == list(range(1, 6))
    ),
    "boundary_phrases": boundary_phrases,
    "boundary_phrases_complete": all(boundary_phrases.values()),
    "boundary_focused_title": manuscript_text.startswith(
        "# Bounding the evidence for inflammatory bowel disease"
    ),
    "internal_label_hits": internal_hits,
}
report["overall_pass"] = all(
    [
        report["abstract_within_350_words"],
        report["scientific_main_near_5900"],
        report["reference_count_is_43"],
        report["reference_numbers_contiguous"],
        report["citations_strict_first_appearance"],
        not report["uncited_reference_numbers"],
        report["all_legend_titles_within_15_words"],
        report["all_legend_bodies_within_300_words"],
        report["main_figures_are_exactly_1_to_6"],
        report["supplementary_figures_are_exactly_1_to_5"],
        report["boundary_phrases_complete"],
        report["boundary_focused_title"],
        not report["internal_label_hits"],
    ]
)

output_path = OUTPUT_DIR / "text_qa.json"
output_path.write_text(
    json.dumps(report, indent=2, ensure_ascii=False) + "\n",
    encoding="utf-8",
)
print(json.dumps(report, indent=2, ensure_ascii=False))
print(f"WROTE {output_path}")
