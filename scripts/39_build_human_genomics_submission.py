"""Build the Human Genomics submission package from verified project outputs."""

from __future__ import annotations

import csv
import hashlib
import json
import re
import shutil
import zipfile
from pathlib import Path
from typing import Iterable

from docx import Document
from docx.enum.section import WD_ORIENT, WD_SECTION
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK, WD_COLOR_INDEX
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[1]
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP")
if ROOT != EXPECTED_ROOT:
    raise RuntimeError(f"Refusing to build outside {EXPECTED_ROOT}: {ROOT}")

SUBMISSION = ROOT / "submission" / "Human_Genomics"
FIGURE_OUT = SUBMISSION / "figures"
ADDITIONAL_OUT = SUBMISSION / "additional_files"
SOURCE_OUT = SUBMISSION / "source_text"
for directory in (SUBMISSION, FIGURE_OUT, ADDITIONAL_OUT, SOURCE_OUT):
    directory.mkdir(parents=True, exist_ok=True)

MANUSCRIPT_MD = ROOT / "MANUSCRIPT_DRAFT.md"
LEGENDS_MD = ROOT / "FIGURE_LEGENDS.md"
TABLE_NOTES_MD = ROOT / "TABLE_TITLES_AND_FOOTNOTES.md"
TITLE_PAGE_MD = ROOT / "TITLE_PAGE_HUMAN_GENOMICS.md"
COVER_MD = ROOT / "COVER_LETTER_HUMAN_GENOMICS.md"

FONT_NAME = "Times New Roman"
BLACK = RGBColor(0, 0, 0)
DARK_GRAY = "D9D9D9"
LIGHT_GRAY = "F2F2F2"


def set_cell_shading(cell, fill: str) -> None:
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = tc_pr.find(qn("w:shd"))
    if shd is None:
        shd = OxmlElement("w:shd")
        tc_pr.append(shd)
    shd.set(qn("w:fill"), fill)


def set_cell_margins(cell, top=70, start=70, bottom=70, end=70) -> None:
    tc = cell._tc
    tc_pr = tc.get_or_add_tcPr()
    tc_mar = tc_pr.first_child_found_in("w:tcMar")
    if tc_mar is None:
        tc_mar = OxmlElement("w:tcMar")
        tc_pr.append(tc_mar)
    for margin, value in {
        "top": top,
        "start": start,
        "bottom": bottom,
        "end": end,
    }.items():
        node = tc_mar.find(qn(f"w:{margin}"))
        if node is None:
            node = OxmlElement(f"w:{margin}")
            tc_mar.append(node)
        node.set(qn("w:w"), str(value))
        node.set(qn("w:type"), "dxa")


def set_repeat_table_header(row) -> None:
    tr_pr = row._tr.get_or_add_trPr()
    tbl_header = OxmlElement("w:tblHeader")
    tbl_header.set(qn("w:val"), "true")
    tr_pr.append(tbl_header)


def set_fixed_table_geometry(table, total_width_twips: int) -> None:
    """Write internally consistent fixed-width OOXML table geometry."""
    column_count = len(table.columns)
    base_width, remainder = divmod(total_width_twips, column_count)
    column_widths = [
        base_width + (1 if index < remainder else 0)
        for index in range(column_count)
    ]

    table.autofit = False
    table.alignment = WD_TABLE_ALIGNMENT.LEFT
    tbl_pr = table._tbl.tblPr
    tbl_width = tbl_pr.find(qn("w:tblW"))
    if tbl_width is None:
        tbl_width = OxmlElement("w:tblW")
        tbl_pr.append(tbl_width)
    tbl_width.set(qn("w:w"), str(total_width_twips))
    tbl_width.set(qn("w:type"), "dxa")

    tbl_indent = tbl_pr.find(qn("w:tblInd"))
    if tbl_indent is None:
        tbl_indent = OxmlElement("w:tblInd")
        tbl_pr.append(tbl_indent)
    # Match the 70-DXA start cell inset so the visible border aligns with
    # surrounding paragraph text in Word and LibreOffice.
    tbl_indent.set(qn("w:w"), "70")
    tbl_indent.set(qn("w:type"), "dxa")

    tbl_layout = tbl_pr.find(qn("w:tblLayout"))
    if tbl_layout is None:
        tbl_layout = OxmlElement("w:tblLayout")
        tbl_pr.append(tbl_layout)
    tbl_layout.set(qn("w:type"), "fixed")

    grid_columns = table._tbl.tblGrid.findall(qn("w:gridCol"))
    for grid_column, width in zip(grid_columns, column_widths, strict=True):
        grid_column.set(qn("w:w"), str(width))

    for row in table.rows:
        for cell, width in zip(row.cells, column_widths, strict=True):
            tc_pr = cell._tc.get_or_add_tcPr()
            tc_width = tc_pr.find(qn("w:tcW"))
            if tc_width is None:
                tc_width = OxmlElement("w:tcW")
                tc_pr.append(tc_width)
            tc_width.set(qn("w:w"), str(width))
            tc_width.set(qn("w:type"), "dxa")


def keep_with_next(paragraph) -> None:
    paragraph.paragraph_format.keep_with_next = True


def set_run_font(run, size: float | None = None) -> None:
    run.font.name = FONT_NAME
    run._element.get_or_add_rPr().rFonts.set(qn("w:eastAsia"), FONT_NAME)
    run.font.color.rgb = BLACK
    if size is not None:
        run.font.size = Pt(size)


def add_page_number(section) -> None:
    footer = section.footer
    footer.is_linked_to_previous = False
    paragraph = footer.paragraphs[0]
    for child in list(paragraph._p):
        paragraph._p.remove(child)
    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = paragraph.add_run("Page ")
    set_run_font(run, 10)
    begin = OxmlElement("w:fldChar")
    begin.set(qn("w:fldCharType"), "begin")
    instruction = OxmlElement("w:instrText")
    instruction.set(qn("xml:space"), "preserve")
    instruction.text = " PAGE "
    separate = OxmlElement("w:fldChar")
    separate.set(qn("w:fldCharType"), "separate")
    end = OxmlElement("w:fldChar")
    end.set(qn("w:fldCharType"), "end")
    run._r.extend([begin, instruction, separate, end])


def add_line_numbering(section) -> None:
    sect_pr = section._sectPr
    existing = sect_pr.find(qn("w:lnNumType"))
    if existing is not None:
        sect_pr.remove(existing)
    line_numbers = OxmlElement("w:lnNumType")
    line_numbers.set(qn("w:countBy"), "1")
    line_numbers.set(qn("w:restart"), "continuous")
    line_numbers.set(qn("w:distance"), "360")
    sect_pr.append(line_numbers)


def configure_section(
    section,
    *,
    landscape: bool = False,
    line_numbers: bool = True,
    margins: float = 1.0,
) -> None:
    if landscape:
        section.orientation = WD_ORIENT.LANDSCAPE
        section.page_width = Inches(11)
        section.page_height = Inches(8.5)
    else:
        section.orientation = WD_ORIENT.PORTRAIT
        section.page_width = Inches(8.5)
        section.page_height = Inches(11)
    section.top_margin = Inches(margins)
    section.bottom_margin = Inches(margins)
    section.left_margin = Inches(margins)
    section.right_margin = Inches(margins)
    section.header_distance = Inches(0.4)
    section.footer_distance = Inches(0.4)
    add_page_number(section)
    if line_numbers:
        add_line_numbering(section)


def configure_styles(document: Document) -> None:
    styles = document.styles
    normal = styles["Normal"]
    normal.font.name = FONT_NAME
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), FONT_NAME)
    normal.font.size = Pt(12)
    normal.font.color.rgb = BLACK
    normal.paragraph_format.line_spacing = 2
    normal.paragraph_format.space_after = Pt(0)
    normal.paragraph_format.widow_control = True

    title = styles["Title"]
    title.font.name = FONT_NAME
    title._element.rPr.rFonts.set(qn("w:eastAsia"), FONT_NAME)
    title.font.size = Pt(16)
    title.font.bold = True
    title.font.color.rgb = BLACK
    title.paragraph_format.space_after = Pt(12)

    for style_name, size, bold, italic, before, after in (
        ("Heading 1", 12, True, False, 12, 4),
        ("Heading 2", 12, True, False, 8, 2),
        ("Heading 3", 12, True, True, 6, 2),
    ):
        style = styles[style_name]
        style.font.name = FONT_NAME
        style._element.rPr.rFonts.set(qn("w:eastAsia"), FONT_NAME)
        style.font.size = Pt(size)
        style.font.bold = bold
        style.font.italic = italic
        style.font.color.rgb = BLACK
        style.paragraph_format.space_before = Pt(before)
        style.paragraph_format.space_after = Pt(after)
        style.paragraph_format.keep_with_next = True

    caption = styles["Caption"]
    caption.font.name = FONT_NAME
    caption._element.rPr.rFonts.set(qn("w:eastAsia"), FONT_NAME)
    caption.font.size = Pt(10)
    caption.font.bold = True
    caption.font.color.rgb = BLACK
    caption.paragraph_format.space_after = Pt(3)
    caption.paragraph_format.keep_with_next = True


INLINE_PATTERN = re.compile(r"(\*\*.+?\*\*|(?<!\*)\*[^*\n]+?\*(?!\*)|`[^`\n]+`)")


def add_inline_runs(paragraph, text: str, *, size: float | None = None) -> None:
    position = 0
    for match in INLINE_PATTERN.finditer(text):
        if match.start() > position:
            run = paragraph.add_run(text[position : match.start()])
            set_run_font(run, size)
        token = match.group(0)
        if token.startswith("**"):
            run = paragraph.add_run(token[2:-2])
            run.bold = True
        elif token.startswith("*"):
            run = paragraph.add_run(token[1:-1])
            run.italic = True
        else:
            run = paragraph.add_run(token[1:-1])
        set_run_font(run, size)
        position = match.end()
    if position < len(text):
        run = paragraph.add_run(text[position:])
        set_run_font(run, size)


def add_markdown_paragraph(
    document: Document,
    text: str,
    *,
    style: str | None = None,
    alignment=None,
    first_line_indent: bool = False,
    hanging_indent: bool = False,
    size: float | None = None,
) -> object:
    paragraph = document.add_paragraph(style=style)
    if alignment is not None:
        paragraph.alignment = alignment
    if first_line_indent:
        paragraph.paragraph_format.first_line_indent = Inches(0.25)
    if hanging_indent:
        paragraph.paragraph_format.left_indent = Inches(0.28)
        paragraph.paragraph_format.first_line_indent = Inches(-0.28)
    add_inline_runs(paragraph, text, size=size)
    if text.strip().startswith("[") and text.strip().endswith("]"):
        for run in paragraph.runs:
            run.font.highlight_color = WD_COLOR_INDEX.YELLOW
    return paragraph


def iter_markdown_blocks(text: str) -> Iterable[tuple[str, str]]:
    buffer: list[str] = []
    for raw_line in text.splitlines():
        line = raw_line.rstrip()
        if not line:
            if buffer:
                yield "paragraph", " ".join(buffer).strip()
                buffer = []
            continue
        if line.startswith("#"):
            if buffer:
                yield "paragraph", " ".join(buffer).strip()
                buffer = []
            level = len(line) - len(line.lstrip("#"))
            yield f"heading{level}", line[level:].strip()
        elif re.match(r"^\d+\.\s", line):
            if buffer:
                yield "paragraph", " ".join(buffer).strip()
                buffer = []
            yield "numbered", line
        elif line.startswith("- "):
            if buffer:
                yield "paragraph", " ".join(buffer).strip()
                buffer = []
            yield "bullet", line[2:].strip()
        else:
            buffer.append(line)
    if buffer:
        yield "paragraph", " ".join(buffer).strip()


def add_markdown_document(
    document: Document,
    text: str,
    *,
    skip_first_title: bool = False,
) -> None:
    first_title_skipped = False
    in_references = False
    for block_type, content in iter_markdown_blocks(text):
        if block_type == "heading1" and skip_first_title and not first_title_skipped:
            first_title_skipped = True
            continue
        if block_type.startswith("heading"):
            level = int(block_type[-1])
            if content == "References":
                in_references = True
            document.add_heading(content, level=min(level - 1, 3))
            continue
        if block_type == "bullet":
            paragraph = add_markdown_paragraph(
                document, content, style="List Bullet", size=12
            )
            paragraph.paragraph_format.left_indent = Inches(0.28)
            paragraph.paragraph_format.first_line_indent = Inches(-0.16)
            continue
        if block_type == "numbered":
            if in_references:
                add_markdown_paragraph(
                    document,
                    content,
                    hanging_indent=True,
                    size=10.5,
                )
            else:
                add_markdown_paragraph(
                    document,
                    content,
                    hanging_indent=True,
                    size=12,
                )
            continue
        paragraph = add_markdown_paragraph(
            document,
            content,
            first_line_indent=not (
                content.startswith("**Keywords:**")
                or content.startswith("[")
                or in_references
            ),
            size=10.5 if in_references else 12,
        )
        if content.startswith("**Keywords:**"):
            paragraph.paragraph_format.space_before = Pt(4)


def add_title_page(document: Document) -> None:
    title = (
        "Bounding the evidence for inflammatory bowel disease–chronic "
        "rhinosinusitis genomic sharing: subtype-dependent local candidates "
        "without cross-organ transcriptional specificity"
    )
    paragraph = document.add_paragraph(style="Title")
    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = paragraph.add_run(title)
    set_run_font(run, 16)
    run.bold = True

    article = document.add_paragraph()
    article.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = article.add_run("Research Article")
    set_run_font(run, 12)
    run.bold = True

    authors = document.add_paragraph()
    authors.alignment = WD_ALIGN_PARAGRAPH.CENTER
    for text, superscript in (
        ("Jiajun Luo", False),
        ("1,2,#", True),
        (", Qinglong Chen", False),
        ("3,#", True),
        (", Jing Liu", False),
        ("3,#", True),
        (", Fanghui Lu", False),
        ("3,*", True),
        (", Xiaolong Liang", False),
        ("1,*", True),
    ):
        run = authors.add_run(text)
        set_run_font(run, 12)
        run.font.superscript = superscript

    for line in (
        "1. Department of Gastrointestinal Surgery, The First Affiliated "
        "Hospital of Chongqing Medical University, Chongqing 400016, China",
        "2. Molecular Oncology Laboratory, Department of Orthopedic Surgery "
        "and Rehabilitation Medicine, The University of Chicago Medical "
        "Center, Chicago, IL 60637, USA",
        "3. Cancer Center, The Second Affiliated Hospital of Chongqing "
        "Medical University, Chongqing, China",
    ):
        paragraph = document.add_paragraph()
        paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
        add_inline_runs(paragraph, line, size=11)

    equal = document.add_paragraph()
    equal.alignment = WD_ALIGN_PARAGRAPH.CENTER
    add_inline_runs(
        equal,
        "# Jiajun Luo, Qinglong Chen, and Jing Liu contributed equally.",
        size=10.5,
    )
    corresponding = document.add_paragraph()
    corresponding.alignment = WD_ALIGN_PARAGRAPH.CENTER
    add_inline_runs(
        corresponding,
        "* Corresponding authors.",
        size=10.5,
    )
    add_markdown_paragraph(
        document,
        "**Corresponding authors:**",
        size=11,
    )
    add_markdown_paragraph(
        document,
        "**Xiaolong Liang, MD, PhD**; Department of Gastrointestinal Surgery, "
        "The First Affiliated Hospital of Chongqing Medical University, "
        "Chongqing 400016, China; Email: 204951@hospital.cqmu.edu.cn",
        size=10.5,
    )
    add_markdown_paragraph(
        document,
        "**Fanghui Lu, PhD**; Cancer Center, The Second Affiliated Hospital "
        "of Chongqing Medical University, Chongqing, China; "
        "Email: lufh@cqmu.edu.cn",
        size=11,
    )
    add_markdown_paragraph(
        document,
        "**Running title:** Boundaries of IBD–CRS genomic sharing",
        size=11,
    )
    add_markdown_paragraph(
        document,
        "**Keywords:** inflammatory bowel disease; chronic rhinosinusitis; "
        "nasal polyps; genetic correlation; colocalization; transcriptomics; "
        "single-cell genomics",
        size=11,
    )
    add_markdown_paragraph(
        document,
        "**Manuscript metadata:** structured abstract; main scientific text, "
        "approximately 6,100 words; 43 references; 5 tables; 6 main figures; "
        "7 additional files.",
        size=11,
    )
    document.add_page_break()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fmt_float(value: str, digits: int = 3) -> str:
    if value in ("", None):
        return "—"
    number = float(value)
    if number != 0 and abs(number) < 0.001:
        mantissa, exponent = f"{number:.2e}".split("e")
        exponent = str(int(exponent))
        superscript = exponent.translate(
            str.maketrans("-+0123456789", "⁻⁺⁰¹²³⁴⁵⁶⁷⁸⁹")
        )
        return f"{mantissa}×10{superscript}"
    return f"{number:.{digits}f}"


def clean_pair(pair_id: str) -> str:
    mapping = {
        "IBD__CRS_FINNGEN": "IBD–broad CRS",
        "IBD__CRSWNP_META": "IBD–CRSwNP",
        "CD__CRS_FINNGEN": "CD–broad CRS",
        "CD__CRSWNP_META": "CD–CRSwNP",
        "UC__CRS_FINNGEN": "UC–broad CRS",
        "UC__CRSWNP_META": "UC–CRSwNP",
    }
    return mapping.get(pair_id, pair_id.replace("__", "–"))


def clean_core_pairs(value: str) -> str:
    return "; ".join(clean_pair(item) for item in value.split(";") if item)


def clean_contrast(value: str) -> str:
    return (
        value.replace("_Eth", " ethmoid")
        .replace("_IT", " inferior turbinate")
        .replace("_UT", " uncinate tissue")
        .replace("_vs_", " vs ")
        .replace("_", " ")
    )


def clean_signature(value: str) -> str:
    return (
        value.replace("inflamed_CD__", "Active-CD ")
        .replace("__", " ")
        .replace("_", " ")
    )


def add_table(
    document: Document,
    title: str,
    headers: list[str],
    rows: list[list[str]],
    note: str,
    *,
    italic_columns: set[int] | None = None,
) -> None:
    italic_columns = italic_columns or set()
    title_paragraph = document.add_paragraph(style="Caption")
    add_inline_runs(title_paragraph, title, size=10)
    keep_with_next(title_paragraph)
    table = document.add_table(rows=1, cols=len(headers))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.style = "Table Grid"
    header_row = table.rows[0]
    set_repeat_table_header(header_row)
    for index, header in enumerate(headers):
        cell = header_row.cells[index]
        set_cell_shading(cell, DARK_GRAY)
        set_cell_margins(cell)
        cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
        paragraph = cell.paragraphs[0]
        paragraph.paragraph_format.line_spacing = 1
        paragraph.paragraph_format.space_after = Pt(0)
        run = paragraph.add_run(header)
        set_run_font(run, 8.5)
        run.bold = True
    for row_values in rows:
        cells = table.add_row().cells
        for index, value in enumerate(row_values):
            cell = cells[index]
            set_cell_margins(cell)
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            paragraph = cell.paragraphs[0]
            paragraph.paragraph_format.line_spacing = 1
            paragraph.paragraph_format.space_after = Pt(0)
            run = paragraph.add_run(str(value))
            set_run_font(run, 8.2)
            if index in italic_columns:
                run.italic = True
    section = document.sections[-1]
    available_width_twips = round(
        (
            section.page_width
            - section.left_margin
            - section.right_margin
        )
        / 635
    )
    set_fixed_table_geometry(table, available_width_twips)
    note_paragraph = document.add_paragraph()
    note_paragraph.paragraph_format.line_spacing = 1
    note_paragraph.paragraph_format.space_before = Pt(3)
    note_paragraph.paragraph_format.space_after = Pt(8)
    add_inline_runs(note_paragraph, note, size=8.5)


def build_table_data() -> list[dict[str, object]]:
    table1 = read_tsv(ROOT / "tables" / "Table_1_dataset_qc_and_heritability.tsv")
    role_map = {
        "primary_global": "Primary/context",
        "exploratory_global_only": "Exploratory",
    }
    table1_rows = [
        [
            row["phenotype"].replace("_proxy", " proxy"),
            row["dataset_id"],
            row["ancestry"].replace("_", " "),
            f"{int(float(row['n_cases'])):,}",
            f"{int(float(row['n_controls'])):,}",
            f"{int(float(row['n_ldsc_snps'])):,}",
            f"{fmt_float(row['h2_observed'])} ({fmt_float(row['h2_se'])})",
            fmt_float(row["h2_z"], 2),
            role_map.get(row["evidence_use"], row["evidence_use"]),
        ]
        for row in table1
    ]

    table2 = read_tsv(
        ROOT / "tables" / "Table_2_frozen_global_genetic_correlations.tsv"
    )
    table2_rows = [
        [
            clean_pair(row["pair_id"]),
            fmt_float(row["rg"]),
            fmt_float(row["se"]),
            fmt_float(row["p"]),
            fmt_float(row["q_bh_family"]),
            fmt_float(row["cross_trait_intercept"]),
            "No" if row["fdr_significant"].lower() == "false" else "Yes",
        ]
        for row in table2
    ]

    table3 = read_tsv(ROOT / "tables" / "Table_3_integrated_robust_loci.tsv")
    lava_candidate = read_tsv(
        ROOT / "tables" / "Table_S16b_lava_candidate_targeted_family.tsv"
    )
    lava_sensitivity = read_tsv(
        ROOT
        / "results"
        / "lava"
        / "lava_targeted_overlap_asthma_sensitivity.tsv"
    )
    lava_by_interval: dict[str, list[dict[str, str]]] = {}
    for lava_row in lava_candidate:
        for interval_id in str(lava_row["candidate_interval_ids"]).split(";"):
            if interval_id:
                lava_by_interval.setdefault(interval_id, []).append(lava_row)
    sensitivity_by_key = {
        (row["pair_id"], str(row["locus"])): row
        for row in lava_sensitivity
        if row["analysis_family"] == "candidate_targeted_secondary_family"
    }
    pattern_map = {
        "BACH2": "CRSwNP/nasal-polyp weighted",
        "SH2B3": "Broad CRS/CRSsNP weighted",
        "SMAD3": "CRSwNP/nasal-polyp weighted",
        "ZFP90": "UC–CRSwNP weighted",
    }
    intestinal_map = {
        "BACH2": "7 DGE rows; no matched sc-eQTL",
        "SH2B3": "1 DGE row; no matched sc-eQTL",
        "SMAD3": "2 DGE rows; no matched sc-eQTL",
        "ZFP90": "113 sc-eQTL rows; max PP4=0.927",
    }
    table3_rows = []
    for row in table3:
        set_min = int(float(row["approximate_shared_cs95_size_min"]))
        set_max = int(float(row["approximate_shared_cs95_size_max"]))
        set_size = str(set_min) if set_min == set_max else f"{set_min}–{set_max}"
        interval = (
            f"chr{row['chrom']}:{int(row['start']):,}–{int(row['end']):,}"
        )
        consequence = row["most_severe_consequence"].replace("_", " ")
        regulatory = row["regulatory_biotypes"].replace("_", " ")
        variant = f"{row['core_top_snp']}; {consequence}"
        if regulatory:
            variant += f"; {regulatory}"
        lava_rows = lava_by_interval.get(row["interval_id"], [])
        if lava_rows:
            lava_tested = len(lava_rows)
            lava_fdr = sum(
                float(item["q_bh_candidate_targeted_family"]) < 0.05
                for item in lava_rows
            )
            best_lava = min(
                lava_rows,
                key=lambda item: float(
                    item["q_bh_candidate_targeted_family"]
                ),
            )
            conditional_rows = [
                sensitivity_by_key[(item["pair_id"], str(item["locus"]))]
                for item in lava_rows
            ]
            conditional_estimable = sum(
                item["conditional_status"] == "completed"
                for item in conditional_rows
            )
            conditional_fdr = sum(
                str(
                    item[
                        "significant_asthma_conditioned_within_family"
                    ]
                ).lower()
                == "true"
                for item in conditional_rows
            )
            lava_text = (
                f"{lava_fdr}/{lava_tested} qT<0.05; best qG/qT="
                f"{fmt_float(best_lava['q_bh_core_family'])}/"
                f"{fmt_float(best_lava['q_bh_candidate_targeted_family'])}; "
                f"asthma {conditional_fdr}/{lava_tested} "
                f"({conditional_estimable} estimable)"
            )
        else:
            lava_text = "No supporting-pair block"
        table3_rows.append(
            [
                row["gene"],
                interval,
                clean_core_pairs(row["supporting_core_pairs"]),
                variant,
                fmt_float(row["maximum_core_PP4"]),
                set_size,
                pattern_map[row["gene"]],
                (
                    f"{row['matched_sinonasal_asthma_label'].replace('_', ' ')}"
                    f"–asthma PP4="
                    f"{fmt_float(row['matched_sinonasal_asthma_pp4'])}"
                ),
                lava_text,
                intestinal_map[row["gene"]],
            ]
        )

    table4 = read_tsv(
        ROOT
        / "tables"
        / "Table_4_correlation_aware_transcriptomic_robustness.tsv"
    )
    table4_rows = [
        [
            row["method"],
            row["signature_source"],
            row["state_or_control"],
            row["modality"],
            row["n_completed_tests"],
            row["n_direction_concordant"],
            row["n_family_fdr_concordant"],
            fmt_float(row["family_fdr_pass_fraction"], 3),
            fmt_float(row["minimum_direction_concordant_family_q"]),
        ]
        for row in table4
    ]

    table5 = read_tsv(
        ROOT / "tables" / "Table_5_asthma_conditioning_contrast.tsv"
    )
    table5_rows = [
        [
            row["evidence_family"],
            row["region"],
            row["phenotype_pair"],
            fmt_float(row["primary_rho"], 3),
            fmt_float(row["overlap_adjusted_rho"], 3),
            fmt_float(row["asthma_conditioned_partial_rho"], 3),
            f"{float(row['abs_rho_change_pct_vs_primary']):+.1f}%",
            fmt_float(row["conditional_q"], 4),
            (
                "Yes"
                if str(row["conditional_fdr_retained"]).lower() == "true"
                else "No"
            ),
        ]
        for row in table5
    ]

    return [
        {
            "title": "Table 1. GWAS resources, quality control, and SNP-heritability",
            "headers": [
                "Phenotype",
                "GWAS/source",
                "Ancestry",
                "Cases",
                "Controls",
                "LDSC SNPs",
                "h2 (SE)",
                "Z",
                "Use",
            ],
            "rows": table1_rows,
            "note": (
                "Heritability is on the observed scale and is used as a "
                "method-quality diagnostic. UK Biobank broad CRS (Z=3.07) "
                "was exploratory. Overlapping sources are not independent."
            ),
        },
        {
            "title": "Table 2. Core global genetic correlations",
            "headers": [
                "Phenotype pair",
                "rg",
                "SE",
                "P",
                "BH q",
                "Cross-trait intercept",
                "FDR significant",
            ],
            "rows": table2_rows,
            "note": (
                "Effective-N LD Score regression. The six comparisons formed "
                "one Benjamini–Hochberg family. Sample overlap is documented "
                "in the data manifest."
            ),
        },
        {
            "title": (
                "Table 3. Four prioritized single-causal colocalization "
                "intervals with targeted local-correlation context"
            ),
            "headers": [
                "Gene",
                "GRCh37 interval",
                "Core pair(s)",
                "Top variant/annotation",
                "Max PP4",
                "Approximate 95% set, n",
                "Sinonasal pattern",
                "Asthma context",
                "Selected LAVA",
                "Intestinal localization",
            ],
            "rows": table3_rows,
            "note": (
                "Candidate genes contain the top shared variant or are "
                "proximity annotations; they are not proven causal genes. "
                "Approximate sets are single-signal and not LD-aware "
                "multi-signal credible sets. qG is BH correction across the "
                "1,980-test genome-wide family; qT is BH correction across "
                "the selected 10-test candidate family. The latter reuses "
                "the same GWAS resources and is not independent confirmation. "
                "Asthma gives the count passing conditional FDR and the "
                "number with estimable partial correlation."
            ),
            "italic_columns": {0},
        },
        {
            "title": "Table 4. Correlation-aware transcriptomic robustness",
            "headers": [
                "Method",
                "Signature source",
                "State/control",
                "Modality",
                "Completed",
                "Direction concordant",
                "Family-FDR positive",
                "Pass fraction",
                "Minimum concordant family q",
            ],
            "rows": table4_rows,
            "note": (
                "The self-contained fry rotation is the primary recurrence "
                "test. Camera is a competitive intergene-correlation-adjusted "
                "sensitivity and tests a different null; the two are not "
                "independent evidence. Strict active-CD versus uninflamed-CD "
                "fry counts were 1/102 versus 0/75 (Fisher P=1.0). Across "
                "1,000 paired size-matched draws, no exact comparison had "
                "P<0.05."
            ),
        },
        {
            "title": (
                "Table 5. Contrasting asthma-conditioned attenuation at the "
                "SMAD3 candidate block and chr10 discovery block"
            ),
            "headers": [
                "Evidence family",
                "Region",
                "Phenotype pair",
                "Primary rho",
                "Overlap-adjusted rho",
                "Asthma-conditioned partial rho",
                "Change in |rho|",
                "Conditional BH q",
                "FDR retained",
            ],
            "rows": table5_rows,
            "note": (
                "Percentage change was calculated as "
                "100×(|asthma-conditioned partial rho|−|primary rho|)"
                "/|primary rho|. Negative values denote attenuation and "
                "positive values denote strengthening. Conditional BH q "
                "values were calculated within the selected 10-row "
                "candidate family or selected five-row discovery family, "
                "respectively. These selected sensitivities are not "
                "independent replication and conditioning was performed for "
                "asthma only."
            ),
        },
    ]


def add_tables_section(document: Document, tables: list[dict[str, object]]) -> None:
    section = document.add_section(WD_SECTION.NEW_PAGE)
    configure_section(section, landscape=True, line_numbers=True, margins=0.55)
    document.add_heading("Tables", level=1)
    for index, table_spec in enumerate(tables):
        if index:
            document.add_page_break()
        add_table(
            document,
            table_spec["title"],
            table_spec["headers"],
            table_spec["rows"],
            table_spec["note"],
            italic_columns=table_spec.get("italic_columns", set()),
        )


def add_figure_legends_section(document: Document) -> None:
    section = document.add_section(WD_SECTION.NEW_PAGE)
    configure_section(section, landscape=False, line_numbers=True, margins=1.0)
    add_markdown_document(document, LEGENDS_MD.read_text(encoding="utf-8"))


def build_manuscript(tables: list[dict[str, object]]) -> Path:
    document = Document()
    configure_styles(document)
    configure_section(document.sections[0], line_numbers=True, margins=1.0)
    document.core_properties.title = (
        "Bounding the evidence for inflammatory bowel disease–chronic "
        "rhinosinusitis genomic sharing: subtype-dependent local candidates "
        "without cross-organ transcriptional specificity"
    )
    document.core_properties.subject = "Human Genomics Research Article"
    document.core_properties.author = (
        "Jiajun Luo; Qinglong Chen; Jing Liu; Fanghui Lu; Xiaolong Liang"
    )
    document.core_properties.keywords = (
        "IBD; chronic rhinosinusitis; GWAS; colocalization; transcriptomics"
    )
    add_title_page(document)
    add_markdown_document(
        document,
        MANUSCRIPT_MD.read_text(encoding="utf-8"),
        skip_first_title=True,
    )
    add_tables_section(document, tables)
    add_figure_legends_section(document)
    output = SUBMISSION / "Human_Genomics_Manuscript.docx"
    document.save(output)
    return output


def build_tables_document(tables: list[dict[str, object]]) -> Path:
    document = Document()
    configure_styles(document)
    configure_section(
        document.sections[0], landscape=True, line_numbers=False, margins=0.55
    )
    title = document.add_paragraph(style="Title")
    title.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = title.add_run("Human Genomics main tables")
    set_run_font(run, 16)
    run.bold = True
    for index, table_spec in enumerate(tables):
        if index:
            document.add_page_break()
        add_table(
            document,
            table_spec["title"],
            table_spec["headers"],
            table_spec["rows"],
            table_spec["note"],
            italic_columns=table_spec.get("italic_columns", set()),
        )
    output = SUBMISSION / "Human_Genomics_Main_Tables.docx"
    document.save(output)
    return output


def build_title_page_document() -> Path:
    document = Document()
    configure_styles(document)
    configure_section(document.sections[0], line_numbers=False, margins=1.0)
    add_title_page(document)
    output = SUBMISSION / "Human_Genomics_Title_Page.docx"
    document.save(output)
    return output


def build_cover_letter() -> Path:
    document = Document()
    configure_styles(document)
    configure_section(document.sections[0], line_numbers=False, margins=0.65)
    for style_name in ("Normal",):
        document.styles[style_name].font.size = Pt(10.5)
        document.styles[style_name].paragraph_format.line_spacing = 1.0
        document.styles[style_name].paragraph_format.space_after = Pt(2)
    add_markdown_document(
        document,
        COVER_MD.read_text(encoding="utf-8"),
        skip_first_title=True,
    )
    for paragraph in document.paragraphs:
        paragraph.paragraph_format.line_spacing = 1.0
        paragraph.paragraph_format.space_after = Pt(2)
        for run in paragraph.runs:
            set_run_font(run, 10.5)
    output = SUBMISSION / "Human_Genomics_Cover_Letter.docx"
    document.save(output)
    return output


def build_figure_legends_document() -> Path:
    document = Document()
    configure_styles(document)
    configure_section(document.sections[0], line_numbers=False, margins=1.0)
    add_markdown_document(document, LEGENDS_MD.read_text(encoding="utf-8"))
    # Each journal legend is short enough to remain intact on one page.
    # Prevent a one-line continuation from being stranded on the next page.
    for paragraph in document.paragraphs:
        paragraph.paragraph_format.keep_together = True
        if paragraph.style.name.startswith("Heading"):
            paragraph.paragraph_format.keep_with_next = True
    output = SUBMISSION / "Human_Genomics_Figure_Legends.docx"
    document.save(output)
    return output


def extract_legend(heading: str) -> str:
    text = LEGENDS_MD.read_text(encoding="utf-8")
    match = re.search(
        rf"(?ms)^## {re.escape(heading)}\n\n(.+?)(?=^## |\Z)", text
    )
    if not match:
        raise RuntimeError(f"Legend not found: {heading}")
    return re.sub(r"\s+", " ", match.group(1).strip())


def build_supplementary_figures() -> Path:
    document = Document()
    configure_styles(document)
    configure_section(
        document.sections[0], landscape=True, line_numbers=False, margins=0.55
    )
    title = document.add_paragraph()
    title.paragraph_format.space_after = Pt(3)
    run = title.add_run("Additional file 6: Supplementary figures")
    set_run_font(run, 11)
    run.bold = True
    for index, (heading, image_name) in enumerate(
        [
            (
                "Supplementary Figure 1. SNP-heritability reliability audit",
                "Figure_S1_heritability_audit.png",
            ),
            (
                "Supplementary Figure 2. Colocalization prior robustness",
                "Figure_S2_coloc_prior_robustness.png",
            ),
            (
                "Supplementary Figure 3. Formal local genetic correlation",
                "Figure_S3_lava_local_genetic_correlation.png",
            ),
            (
                "Supplementary Figure 4. Nasal bulk differential-expression landscapes",
                "Figure_S4_nasal_bulk_landscapes.png",
            ),
            (
                "Supplementary Figure 5. Nasal single-cell localization",
                "Figure_S5_nasal_single_cell_atlas.png",
            ),
        ]
    ):
        if index:
            document.add_page_break()
        paragraph = document.add_paragraph(style="Caption")
        paragraph.paragraph_format.space_before = Pt(0)
        paragraph.paragraph_format.space_after = Pt(2)
        add_inline_runs(paragraph, heading, size=11)
        image_path = ROOT / "figures" / "supplementary" / image_name
        image_paragraph = document.add_paragraph()
        image_paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
        image_paragraph.paragraph_format.line_spacing = 1
        image_paragraph.paragraph_format.space_after = Pt(2)
        # S1 and the legend-dense single-cell S5 use narrower renderings so
        # each complete figure legend remains on the same landscape page.
        # The four-panel S3 is unusually tall; constrain its height so Word
        # keeps the heading and the complete, uncropped figure on one page.
        if index == 0:
            image_width = 7.55
        elif index == 4:
            image_width = 8.80
        elif index == 2:
            image_width = None
        else:
            image_width = 9.25
        if index == 2:
            image_paragraph.add_run().add_picture(
                str(image_path), height=Inches(5.45)
            )
        else:
            image_paragraph.add_run().add_picture(
                str(image_path), width=Inches(image_width)
            )
        legend = document.add_paragraph()
        legend.paragraph_format.line_spacing = 1
        legend.paragraph_format.space_before = Pt(0)
        legend.paragraph_format.space_after = Pt(0)
        add_inline_runs(
            legend,
            extract_legend(heading),
            size=8.15 if index == 2 else 8.5,
        )
    output = ADDITIONAL_OUT / "Additional_file_6_supplementary_figures.docx"
    document.save(output)
    return output


def copy_source_texts() -> None:
    for source in (
        MANUSCRIPT_MD,
        LEGENDS_MD,
        TABLE_NOTES_MD,
        TITLE_PAGE_MD,
        COVER_MD,
        ROOT / "HUMAN_GENOMICS_SUBMISSION_CHECKLIST.md",
        ROOT / "SUBMISSION_READINESS.md",
        ROOT / "FIGURE_QC.md",
        ROOT
        / "literature"
        / "human_genomics_benchmark"
        / "HUMAN_GENOMICS_FIGURE_BENCHMARK.md",
    ):
        shutil.copy2(source, SOURCE_OUT / source.name)


def copy_figures() -> list[Path]:
    # Figure 7 was moved to Supplementary Figure 5 in Round 2. Remove only
    # these exact obsolete submission copies; the archived pre-Round-2
    # package preserves them.
    for extension in (".pdf", ".svg", ".png"):
        stale = FIGURE_OUT / f"Figure_7{extension}"
        if stale.exists():
            stale.unlink()
    mappings = {
        "Figure_1": ROOT / "figures" / "Figure_1_study_design_and_gate",
        "Figure_2": ROOT / "figures" / "Figure_2_global_genetic_correlations",
        "Figure_3": ROOT / "figures" / "Figure_3_subtype_and_atopy_locus_context",
        "Figure_4": ROOT / "figures" / "Figure_4_representative_local_intervals",
        "Figure_5": ROOT
        / "figures"
        / "Figure_5_intestinal_functional_triangulation",
        "Figure_6": ROOT
        / "figures"
        / "Figure_6_nasal_bulk_and_signature_robustness",
        "Graphical_Abstract_Human_Genomics_920x300": ROOT
        / "figures"
        / "graphical_abstract"
        / "Graphical_Abstract_Human_Genomics_920x300_v5_vector",
    }
    copied: list[Path] = []
    for output_stem, source_stem in mappings.items():
        for extension in (".pdf", ".svg", ".png"):
            source = source_stem.with_suffix(extension)
            if not source.exists():
                raise FileNotFoundError(source)
            destination = FIGURE_OUT / f"{output_stem}{extension}"
            shutil.copy2(source, destination)
            copied.append(destination)
    return copied


def build_additional_archives() -> list[Path]:
    groups = {
        "Additional_file_1_global_and_interval_results.zip": [
            (
                ROOT / "tables" / "Table_S1_all_global_genetic_correlations.tsv",
                "Table_S1_all_global_genetic_correlations.tsv",
            ),
            (
                ROOT / "tables" / "Table_S2_frozen_interval_source_subtype_tests.tsv",
                "Table_S2_interval_source_subtype_tests.tsv",
            ),
            (
                ROOT / "tables" / "Table_S3_frozen_interval_asthma_context.tsv",
                "Table_S3_interval_asthma_context.tsv",
            ),
        ],
        "Additional_file_2_shared_sets_and_candidate_expression.zip": [
            (
                ROOT / "tables" / "Table_S4_approximate_shared_credible_sets.tsv",
                "Table_S4_approximate_shared_sets.tsv",
            ),
            (
                ROOT / "tables" / "Table_S5_nasal_epithelial_candidate_tests.tsv",
                "Table_S5a_nasal_epithelial_candidate_tests.tsv",
            ),
            (
                ROOT / "tables" / "Table_S5_nasal_immune_candidate_tests.tsv",
                "Table_S5b_nasal_immune_candidate_tests.tsv",
            ),
            (
                ROOT / "tables" / "Table_S6_nasal_bulk_frozen_candidate_tests.tsv",
                "Table_S6_nasal_bulk_candidate_tests.tsv",
            ),
        ],
        "Additional_file_3_historical_gene_permutation_audit.zip": [
            (
                ROOT / "tables" / "Table_S7_ibdverse_consensus_signatures.tsv",
                "Table_S7_ibdverse_consensus_signatures.tsv",
            ),
            (
                ROOT / "tables" / "Table_S8_cross_organ_enrichment_all.tsv",
                "Table_S8_cross_organ_enrichment_all.tsv",
            ),
        ],
        "Additional_file_4_single_cell_and_leading_edge_audit.zip": [
            (
                ROOT / "tables" / "Table_S9_nasal_sc_genomewide_test_registry.tsv",
                "Table_S9_nasal_sc_genomewide_test_registry.tsv",
            ),
            (
                ROOT / "tables" / "Table_S10_recurrent_primary_leading_edge_genes.tsv",
                "Table_S10_recurrent_leading_edge_genes.tsv",
            ),
        ],
        "Additional_file_5_major_revision_robustness.zip": [
            (
                ROOT
                / "tables"
                / "Table_5_asthma_conditioning_contrast.tsv",
                "Table_5_asthma_conditioning_contrast.tsv",
            ),
            (
                ROOT / "tables" / "Table_S11_global_rg_precision.tsv",
                "Table_S11_global_rg_precision.tsv",
            ),
            (
                ROOT / "tables" / "Table_S12_full_interval_genes_grch37.tsv",
                "Table_S12_full_interval_genes_grch37.tsv",
            ),
            (
                ROOT
                / "tables"
                / "Table_S13_correlation_aware_transcriptomic_robustness.tsv",
                "Table_S13_correlation_aware_transcriptomic_robustness.tsv",
            ),
            (
                ROOT
                / "tables"
                / "Table_S14_size_matched_signature_resampling.tsv",
                "Table_S14_size_matched_signature_resampling.tsv",
            ),
            (
                ROOT / "results" / "revision_active_uninflamed_comparison.tsv",
                "Table_S15a_active_uninflamed_method_comparison.tsv",
            ),
            (
                ROOT
                / "results"
                / "non_gut_psoriasis_signature_membership.tsv",
                "Table_S15b_non_gut_psoriasis_signature_membership.tsv",
            ),
            (
                ROOT / "results" / "ibdverse_relaxed_signature_summary.tsv",
                "Table_S15c_relaxed_signature_summary.tsv",
            ),
            (
                ROOT
                / "results"
                / "ibdverse_relaxed_signature_membership.tsv",
                "Table_S15d_relaxed_signature_membership.tsv",
            ),
            (
                ROOT
                / "tables"
                / "Table_S16_lava_local_genetic_correlations.tsv",
                "Table_S16_lava_local_genetic_correlations.tsv",
            ),
            (
                ROOT
                / "tables"
                / "Table_S16b_lava_candidate_targeted_family.tsv",
                "Table_S16b_lava_candidate_targeted_family.tsv",
            ),
            (
                ROOT
                / "tables"
                / "Table_S17_full_lava_block_genes_grch37.tsv",
                "Table_S17_full_lava_block_genes_grch37.tsv",
            ),
            (
                ROOT
                / "tables"
                / "Table_S18_lava_overlap_asthma_sensitivity.tsv",
                "Table_S18_lava_overlap_asthma_sensitivity.tsv",
            ),
        ],
    }
    reproducibility_entries: list[tuple[Path, str]] = []
    for source in sorted((ROOT / "scripts").iterdir()):
        if (
            source.is_file()
            and source.suffix.lower() in {".py", ".r", ".ps1"}
            and source.name
            not in {
                "58_make_imagegen_graphical_abstract.py",
                "59_qc_imagegen_graphical_abstract.py",
            }
        ):
            reproducibility_entries.append(
                (source, f"scripts/{source.name}")
            )
    for source in (
        ROOT / "00_DATA_MANIFEST.md",
        ROOT / "00_DATA_MANIFEST.tsv",
        ROOT / "ENVIRONMENT.md",
        ROOT / "FIGURE_QC.md",
        ROOT / "HUMAN_GENOMICS_SUBMISSION_CHECKLIST.md",
        ROOT / "REPRODUCIBILITY_ARCHIVE_README.md",
        ROOT / "metadata" / "AUTHOR_METADATA.json",
        ROOT / "tables" / "Table_5_asthma_conditioning_contrast.tsv",
        ROOT
        / "outputs"
        / "revision_audit"
        / "FIGURE_REVISION_AUDIT.tsv",
        ROOT
        / "outputs"
        / "human_genomics_submission"
        / "text_qa.json",
        ROOT
        / "outputs"
        / "human_genomics_submission"
        / "render_major_revision"
        / "rendered_document_qc.json",
        ROOT
        / "figures"
        / "qc"
        / "submission_visual_v2"
        / "illustrator_open_qc.json",
        ROOT / "results" / "revision_transcriptomic_robustness_qc.json",
        ROOT / "results" / "revision_genetic_precision_audit.json",
        ROOT / "results" / "lava" / "lava_summary.json",
        ROOT / "results" / "lava" / "lava_pair_summary.tsv",
        ROOT / "results" / "lava" / "lava_run_metadata_all.tsv",
        ROOT / "results" / "lava" / "lava_technical_outcomes_all.tsv",
        ROOT / "results" / "lava" / "lava_targeted_sensitivity_summary.json",
        ROOT / "results" / "lava"
        / "lava_targeted_overlap_asthma_sensitivity.tsv",
        ROOT / "results" / "lava" / "lava_targeted_overlap_asthma_qc.tsv",
        ROOT / "results" / "lava"
        / "ensembl_grch37_lava_significant_blocks.json",
        ROOT / "data" / "processed" / "lava" / "lava_input_info.tsv",
        ROOT / "data" / "processed" / "lava" / "lava_core_pairs.tsv",
        ROOT / "data" / "processed" / "lava" / "lava_sumstats_manifest.tsv",
        ROOT / "data" / "processed" / "lava"
        / "lava_sample_overlap_intercepts.tsv",
        ROOT / "data" / "processed" / "lava"
        / "lava_sample_overlap_correlations.tsv",
        ROOT / "data" / "processed" / "lava"
        / "lava_sample_overlap_sources.tsv",
        ROOT / "data" / "processed" / "lava" / "lava_sample_overlap_qc.json",
        ROOT / "data" / "reference" / "lava_ukb_v1.1"
        / "lava_reference_archive_manifest.tsv",
        ROOT / "data" / "reference" / "lava_ukb_v1.1"
        / "lava_reference_entry_manifest.tsv",
    ):
        reproducibility_entries.append((source, source.name))
    for source in sorted(
        (ROOT / "figures" / "qc" / "major_revision").rglob("*.json")
    ):
        qc_relative = source.relative_to(
            ROOT / "figures" / "qc" / "major_revision"
        )
        if any(
            part.startswith("Figure_7")
            or part.startswith("Graphical_Abstract_v3")
            or part.startswith("Graphical_Abstract_v4")
            or part == "graphical_abstract_panels"
            for part in qc_relative.parts
        ):
            continue
        reproducibility_entries.append(
            (
                source,
                "figure_qc/"
                + qc_relative.as_posix(),
            )
        )
    for source in sorted((ROOT / "figures" / "supplementary").glob("*.json")):
        reproducibility_entries.append(
            (source, f"figure_qc/supplementary/{source.name}")
        )
    for stem in (
        "Figure_1_study_design_and_gate",
        "Figure_2_global_genetic_correlations",
        "Figure_3_subtype_and_atopy_locus_context",
        "Figure_4_representative_local_intervals",
        "Figure_5_intestinal_functional_triangulation",
        "Figure_6_nasal_bulk_and_signature_robustness",
    ):
        source = ROOT / "figures" / f"{stem}.vector_qc.json"
        reproducibility_entries.append(
            (source, f"figure_qc/final_main/{source.name}")
        )
    groups["Additional_file_7_reproducibility_bundle.zip"] = (
        reproducibility_entries
    )
    outputs: list[Path] = []
    for archive_name, entries in groups.items():
        archive_path = ADDITIONAL_OUT / archive_name
        with zipfile.ZipFile(
            archive_path, "w", compression=zipfile.ZIP_DEFLATED
        ) as archive:
            for source, archive_name_inside in entries:
                if not source.exists():
                    raise FileNotFoundError(source)
                archive.write(source, arcname=archive_name_inside)
        outputs.append(archive_path)
    return outputs


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_manifest() -> Path:
    files = sorted(
        path
        for path in SUBMISSION.rglob("*")
        if path.is_file() and path.name not in {"submission_manifest.tsv"}
    )
    output = SUBMISSION / "submission_manifest.tsv"
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["relative_path", "bytes", "sha256"])
        for path in files:
            writer.writerow(
                [
                    path.relative_to(SUBMISSION).as_posix(),
                    path.stat().st_size,
                    sha256(path),
                ]
            )
    return output


tables = build_table_data()
generated = [
    build_manuscript(tables),
    build_tables_document(tables),
    build_title_page_document(),
    build_cover_letter(),
    build_figure_legends_document(),
    build_supplementary_figures(),
]
copy_source_texts()
generated.extend(copy_figures())
generated.extend(build_additional_archives())
manifest = write_manifest()
generated.append(manifest)

summary = {
    "submission_directory": str(SUBMISSION),
    "generated_files": [str(path) for path in generated],
    "main_figure_count": 6,
    "graphical_abstract_pixels": [920, 300],
    "main_table_count": len(tables),
    "additional_file_count": 7,
}
(SUBMISSION / "build_summary.json").write_text(
    json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
    encoding="utf-8",
)
write_manifest()
print(json.dumps(summary, indent=2, ensure_ascii=False))
