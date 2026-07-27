#!/usr/bin/env python3
"""Audit Word-rendered submission documents and build visual contact sheets."""

from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from pypdf import PdfReader


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP")
RENDER = ROOT / "outputs" / "human_genomics_submission" / "render_major_revision"
QC_DIR = RENDER / "qc_contact_sheets"
QC_DIR.mkdir(parents=True, exist_ok=True)

DOCUMENTS = {
    "manuscript": "Human_Genomics_Manuscript.pdf",
    "main_tables": "Human_Genomics_Main_Tables.pdf",
    "title_page": "Human_Genomics_Title_Page.pdf",
    "cover_letter": "Human_Genomics_Cover_Letter.pdf",
    "figure_legends": "Human_Genomics_Figure_Legends.pdf",
    "supplementary_figures": "Additional_file_6_supplementary_figures.pdf",
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def make_sheets(
    label: str,
    pages: list[Path],
    *,
    columns: int = 4,
    rows: int = 3,
    thumb_width: int = 390,
) -> list[str]:
    outputs: list[str] = []
    per_sheet = columns * rows
    font = ImageFont.load_default()
    for sheet_index in range(math.ceil(len(pages) / per_sheet)):
        subset = pages[sheet_index * per_sheet:(sheet_index + 1) * per_sheet]
        prepared: list[tuple[Image.Image, str]] = []
        max_height = 0
        for page_index, path in enumerate(
            subset, start=sheet_index * per_sheet + 1
        ):
            with Image.open(path) as source:
                source = source.convert("RGB")
                ratio = thumb_width / source.width
                thumb = source.resize(
                    (thumb_width, round(source.height * ratio)),
                    Image.Resampling.LANCZOS,
                )
            prepared.append((thumb, f"{label} p{page_index}"))
            max_height = max(max_height, thumb.height)
        cell_height = max_height + 34
        canvas = Image.new(
            "RGB",
            (columns * (thumb_width + 18) + 18, rows * cell_height + 18),
            "white",
        )
        draw = ImageDraw.Draw(canvas)
        for index, (thumb, caption) in enumerate(prepared):
            row, column = divmod(index, columns)
            x = 18 + column * (thumb_width + 18)
            y = 18 + row * cell_height
            canvas.paste(thumb, (x, y + 22))
            draw.text((x, y + 2), caption, fill="black", font=font)
            draw.rectangle(
                (x - 1, y + 21, x + thumb.width, y + 22 + thumb.height),
                outline="#8a8a8a",
                width=1,
            )
        output = QC_DIR / f"{label}_contact_{sheet_index + 1}.png"
        canvas.save(output, dpi=(150, 150))
        outputs.append(output.relative_to(ROOT).as_posix())
    return outputs


report: dict[str, object] = {
    "generated_utc": datetime.now(timezone.utc).isoformat(),
    "documents": {},
    "contact_sheets": [],
}
for directory, pdf_name in DOCUMENTS.items():
    folder = RENDER / directory
    pdf_path = folder / pdf_name
    require(pdf_path.is_file() and pdf_path.stat().st_size > 0, f"Missing {pdf_path}")
    png_pages = sorted(folder.glob("page-*.png"))
    reader = PdfReader(pdf_path)
    require(len(reader.pages) == len(png_pages),
            f"PDF/PNG page mismatch for {directory}")
    page_audit = []
    for index, (pdf_page, png_path) in enumerate(zip(reader.pages, png_pages), start=1):
        text = pdf_page.extract_text() or ""
        with Image.open(png_path) as image:
            width, height = image.size
        require(width > 500 and height > 500, f"Invalid raster page {png_path}")
        require(len(text.strip()) > 10,
                f"Unexpected empty or image-only rendered page: {directory} p{index}")
        page_audit.append(
            {
                "page": index,
                "text_characters": len(text.strip()),
                "png_pixels": [width, height],
            }
        )
    report["documents"][directory] = {
        "pdf": pdf_path.relative_to(ROOT).as_posix(),
        "pages": len(reader.pages),
        "page_audit": page_audit,
    }
    report["contact_sheets"].extend(make_sheets(directory, png_pages))

report["overall_pass"] = True
(RENDER / "rendered_document_qc.json").write_text(
    json.dumps(report, indent=2, ensure_ascii=False) + "\n",
    encoding="utf-8",
)
print(json.dumps(
    {
        "overall_pass": report["overall_pass"],
        "page_counts": {
            key: value["pages"] for key, value in report["documents"].items()
        },
        "contact_sheets": report["contact_sheets"],
    },
    indent=2,
    ensure_ascii=False,
))
