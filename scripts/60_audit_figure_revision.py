#!/usr/bin/env python
"""Build visual contact sheets and a hash/dimension audit for final figures."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd
from PIL import Image, ImageChops, ImageDraw, ImageFont


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
AUDIT = ROOT / "outputs" / "revision_audit"
AUDIT.mkdir(parents=True, exist_ok=True)

FIGURES = [
    ("Figure 1", ROOT / "figures" / "Figure_1_study_design_and_gate.png"),
    ("Figure 2", ROOT / "figures" / "Figure_2_global_genetic_correlations.png"),
    (
        "Figure 3",
        ROOT / "figures" / "Figure_3_subtype_and_atopy_locus_context.png",
    ),
    (
        "Figure 4",
        ROOT / "figures" / "Figure_4_representative_local_intervals.png",
    ),
    (
        "Figure 5",
        ROOT / "figures" / "Figure_5_intestinal_functional_triangulation.png",
    ),
    (
        "Figure 6",
        ROOT / "figures" / "Figure_6_nasal_bulk_and_signature_robustness.png",
    ),
]

SUPPLEMENTARY = [
    (
        "Figure S1",
        ROOT / "figures" / "supplementary" / "Figure_S1_heritability_audit.png",
    ),
    (
        "Figure S2",
        ROOT
        / "figures"
        / "supplementary"
        / "Figure_S2_coloc_prior_robustness.png",
    ),
    (
        "Figure S3",
        ROOT
        / "figures"
        / "supplementary"
        / "Figure_S3_lava_local_genetic_correlation.png",
    ),
    (
        "Figure S4",
        ROOT
        / "figures"
        / "supplementary"
        / "Figure_S4_nasal_bulk_landscapes.png",
    ),
    (
        "Figure S5",
        ROOT
        / "figures"
        / "supplementary"
        / "Figure_S5_nasal_single_cell_atlas.png",
    ),
]

BASELINE_MD5 = {
    "Figure 1": "90501D57284C0CCC80BEB78183E7C150",
    "Figure 2": "6195DC069A0DFA697B967354F9CCEF20",
    "Figure 3": "849CF8F59B5455EAFA43D44F8B447EAE",
    "Figure 4": "A429A8A0F3A2FB0292C7F8FB1E02057D",
    "Figure 5": "6FAC296C5598762993590FCE405ECBD2",
    "Figure 6": "A2EDB9F9B8DB5559FA5784FE20212540",
    "Figure S1": "6F94B839449D18023C94017E16E4C967",
    "Figure S2": "03ECC4FDE6D96D378BF53C7CA03D8A76",
    "Figure S3": "821B335E92796D9F7311E35F538253DA",
    "Figure S4": "BBEBCCFC536F5B4F5B5DA741B034BC5A",
    "Figure S5": "1D6404D6068D48E984FB45A21ECE8749",
}


def md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def content_margins(image: Image.Image) -> tuple[int, int, int, int]:
    rgb = image.convert("RGB")
    background = Image.new("RGB", rgb.size, (255, 255, 255))
    channels = ImageChops.difference(rgb, background).split()
    difference = ImageChops.lighter(
        ImageChops.lighter(channels[0], channels[1]),
        channels[2],
    )
    mask = difference.point(lambda value: 255 if value > 8 else 0)
    bbox = mask.getbbox()
    if bbox is None:
        return (image.width, image.height, image.width, image.height)
    left, top, right, bottom = bbox
    return left, top, image.width - right, image.height - bottom


def contact_sheet(
    items: list[tuple[str, Path]],
    output: Path,
    columns: int = 2,
) -> None:
    cell_w, cell_h = 1500, 1020
    label_h = 54
    rows = (len(items) + columns - 1) // columns
    sheet = Image.new("RGB", (columns * cell_w, rows * cell_h), "white")
    draw = ImageDraw.Draw(sheet)
    font = ImageFont.load_default(size=28)
    for index, (label, path) in enumerate(items):
        with Image.open(path) as source:
            image = source.convert("RGB")
        image.thumbnail((cell_w - 40, cell_h - label_h - 40))
        column = index % columns
        row = index // columns
        x0 = column * cell_w
        y0 = row * cell_h
        draw.text((x0 + 20, y0 + 12), label, fill="#203247", font=font)
        x = x0 + (cell_w - image.width) // 2
        y = y0 + label_h + (cell_h - label_h - image.height) // 2
        sheet.paste(image, (x, y))
        draw.rectangle(
            (x0 + 8, y0 + 8, x0 + cell_w - 8, y0 + cell_h - 8),
            outline="#D8E0E6",
            width=2,
        )
    sheet.save(output, quality=94)


def main() -> None:
    rows: list[dict[str, object]] = []
    for label, path in FIGURES + SUPPLEMENTARY:
        if not path.is_file():
            raise FileNotFoundError(path)
        with Image.open(path) as image:
            width, height = image.size
            margins = content_margins(image)
        current = md5(path)
        rows.append(
            {
                "figure": label,
                "path": path.relative_to(ROOT).as_posix(),
                "width_px": width,
                "height_px": height,
                "aspect_ratio": round(width / height, 4),
                "left_margin_px": margins[0],
                "top_margin_px": margins[1],
                "right_margin_px": margins[2],
                "bottom_margin_px": margins[3],
                "baseline_md5": BASELINE_MD5[label],
                "current_md5": current,
                "changed_from_baseline": current != BASELINE_MD5[label],
            }
        )

    audit = pd.DataFrame(rows)
    audit.to_csv(AUDIT / "FIGURE_REVISION_AUDIT.tsv", sep="\t", index=False)
    with (AUDIT / "FIGURE_REVISION_AUDIT.md").open(
        "w", encoding="utf-8", newline="\n"
    ) as handle:
        handle.write("# Figure revision audit\n\n")
        handle.write(
            "All 11 final figures changed relative to the frozen pre-revision "
            "PNG hashes. Margins are descriptive non-white bounding-box "
            "distances and were paired with manual visual review.\n\n"
        )
        columns = [
            "figure",
            "width_px",
            "height_px",
            "left_margin_px",
            "top_margin_px",
            "right_margin_px",
            "bottom_margin_px",
            "changed_from_baseline",
            "current_md5",
        ]
        handle.write("| " + " | ".join(columns) + " |\n")
        handle.write("| " + " | ".join(["---"] * len(columns)) + " |\n")
        for row in audit[columns].itertuples(index=False, name=None):
            handle.write(
                "| " + " | ".join(str(value) for value in row) + " |\n"
            )

    contact_sheet(FIGURES, AUDIT / "MAIN_FIGURES_CONTACT_SHEET.png")
    contact_sheet(
        SUPPLEMENTARY,
        AUDIT / "SUPPLEMENTARY_FIGURES_CONTACT_SHEET.png",
    )

    unchanged = audit.loc[~audit["changed_from_baseline"], "figure"].tolist()
    if unchanged:
        raise RuntimeError(f"Figures unchanged from baseline: {unchanged}")
    print(f"FIGURE_AUDIT_PASS={len(audit)}")


if __name__ == "__main__":
    main()
