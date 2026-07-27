#!/usr/bin/env python3
"""Build a fully vector, journal-compliant Human Genomics graphical abstract."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import matplotlib as mpl

mpl.rcParams["svg.fonttype"] = "none"
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["text.usetex"] = False
mpl.rcParams["font.family"] = "Arial"

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import (
    Circle,
    Ellipse,
    FancyArrowPatch,
    FancyBboxPatch,
    PathPatch,
    Polygon,
    Rectangle,
)
from matplotlib.path import Path as MplPath


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the designated F-drive root")

base_path = ROOT / "scripts" / "43_make_journal_style_transcriptomic_figures.py"
spec = importlib.util.spec_from_file_location("journal_figures_base", base_path)
if spec is None or spec.loader is None:
    raise RuntimeError("Could not load established vector-figure helpers")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

OUT = ROOT / "figures" / "graphical_abstract"
OUT.mkdir(parents=True, exist_ok=True)

PANEL = "A"
INK = "#24364B"
MUTED = "#637487"
GRID = "#D9E1E8"
WHITE = "#FFFFFF"
GUT = "#D96845"
GUT_DARK = "#A9412E"
GUT_PALE = "#F9E6DE"
BLUE = "#2F79B5"
BLUE_DARK = "#1F5D8C"
BLUE_PALE = "#E6F1F8"
TEAL = "#2D8C86"
TEAL_DARK = "#1D6965"
TEAL_PALE = "#E3F2F0"
PURPLE = "#6E62A6"
PURPLE_PALE = "#ECE9F6"
RED = "#A63D4B"
RED_PALE = "#F7E8EB"
GREEN = "#2E7D55"
GREEN_PALE = "#E6F2EB"


def tag(artist, category: str, name: str):
    return base.tag(artist, PANEL, category, name)


def label(ax, x, y, text, *, size=7, weight="normal", color=INK,
          ha="center", va="center", category="labels", name="text",
          linespacing=1.05):
    return tag(
        ax.text(
            x,
            y,
            text,
            fontsize=size,
            fontweight=weight,
            color=color,
            ha=ha,
            va=va,
            linespacing=linespacing,
            zorder=10,
        ),
        category,
        name,
    )


def add_background(ax) -> None:
    band = FancyBboxPatch(
        (0.8, 2.1),
        98.4,
        25.8,
        boxstyle="round,pad=0.0,rounding_size=1.4",
        facecolor=WHITE,
        edgecolor=GRID,
        linewidth=0.75,
    )
    ax.add_patch(tag(band, "axis", "outer_frame"))

    # Broad translucent fields organize the continuous scene without cards.
    fields = [
        (Ellipse((18, 16.4), 31, 20.5, facecolor=GUT_PALE, edgecolor="none", alpha=0.65),
         "gut_field"),
        (Ellipse((50, 16.0), 26, 21.0, facecolor=PURPLE_PALE, edgecolor="none", alpha=0.62),
         "genome_field"),
        (Ellipse((82, 16.4), 31, 20.5, facecolor=TEAL_PALE, edgecolor="none", alpha=0.68),
         "nasal_field"),
    ]
    for patch, name in fields:
        ax.add_patch(tag(patch, "annotations", name))

    # The shared mucosal contour visually connects the three evidence layers.
    xs = np.linspace(8, 92, 260)
    ys = 14.1 + 0.50 * np.sin((xs - 8) / 84 * 4 * np.pi)
    shared = ax.plot(
        xs,
        ys,
        color="#C6D2DC",
        linewidth=1.15,
        solid_capstyle="round",
        zorder=1,
    )[0]
    tag(shared, "annotations", "shared_mucosal_contour")


def add_gut(ax) -> None:
    # Stylized intestinal fold: a continuous mucosal ribbon with epithelial cells.
    vertices = [
        (5.0, 17.0),
        (6.7, 22.2),
        (10.3, 23.7),
        (13.4, 21.0),
        (16.0, 18.7),
        (18.3, 23.0),
        (21.8, 23.2),
        (24.7, 20.3),
        (27.3, 17.8),
        (27.6, 12.3),
        (23.5, 10.2),
        (20.4, 11.5),
        (17.2, 13.0),
        (14.8, 9.3),
        (10.9, 9.0),
        (7.4, 11.0),
        (5.0, 13.1),
        (5.0, 17.0),
    ]
    fold = Polygon(
        vertices[:-1],
        closed=True,
        facecolor="#F6C7B7",
        edgecolor=GUT_DARK,
        linewidth=1.25,
        joinstyle="round",
        zorder=3,
    )
    ax.add_patch(tag(fold, "data", "intestinal_fold"))

    inner_vertices = [
        (7.4, 16.7),
        (8.8, 20.1),
        (11.1, 21.1),
        (13.2, 19.0),
        (15.8, 16.7),
        (18.1, 20.2),
        (21.0, 20.5),
        (23.5, 18.4),
        (25.2, 16.4),
        (25.0, 13.9),
        (22.0, 12.8),
        (19.4, 14.1),
        (17.0, 15.6),
        (14.4, 12.0),
        (11.2, 11.7),
        (8.7, 13.2),
        (7.4, 14.5),
    ]
    lumen = ax.plot(
        [point[0] for point in inner_vertices],
        [point[1] for point in inner_vertices],
        color=WHITE,
        linewidth=3.4,
        solid_capstyle="round",
        solid_joinstyle="round",
        zorder=4,
    )[0]
    tag(lumen, "data", "intestinal_lumen")

    cell_centres = [
        (7.0, 14.3), (7.8, 18.2), (10.3, 20.7), (13.0, 19.4),
        (15.6, 16.8), (18.2, 20.2), (21.0, 20.3), (23.8, 18.1),
        (25.1, 14.5), (22.2, 12.7), (18.9, 14.4), (16.1, 14.3),
        (13.3, 11.7), (9.9, 12.1),
    ]
    for index, (x, y) in enumerate(cell_centres):
        cell = Circle(
            (x, y),
            0.46,
            facecolor="#FFF6F2",
            edgecolor=GUT,
            linewidth=0.55,
            zorder=5,
        )
        ax.add_patch(tag(cell, "data", f"intestinal_epithelial_cell_{index}"))

    label(
        ax, 16.3, 25.2, "INTESTINAL IBD", size=9.2, weight="bold",
        color=GUT_DARK, name="gut_heading"
    )
    label(
        ax, 16.3, 23.7, "IBDverse terminal ileum", size=6.4,
        color=MUTED, name="gut_dataset"
    )
    label(
        ax, 16.3, 16.3, "30/101", size=14, weight="bold",
        color=GUT_DARK, name="legacy_count", category="data"
    )
    label(
        ax, 16.3, 14.8, "historical gene-permutation passes", size=6.1,
        color=GUT_DARK, name="legacy_count_note"
    )
    label(
        ax, 16.3, 7.1, "Apparent cross-organ recurrence", size=7.1,
        weight="bold", color=GUT_DARK, name="gut_interpretation"
    )


def add_genome(ax) -> None:
    # Double helix.
    y = np.linspace(8.5, 23.3, 120)
    phase = np.linspace(0, 3.6 * np.pi, len(y))
    x1 = 48.7 + 2.4 * np.sin(phase)
    x2 = 48.7 - 2.4 * np.sin(phase)
    for xs, color, name in (
        (x1, BLUE, "helix_left"),
        (x2, PURPLE, "helix_right"),
    ):
        line = ax.plot(xs, y, color=color, linewidth=1.8, zorder=5)[0]
        tag(line, "data", name)
    for index in range(0, len(y), 10):
        rung = ax.plot(
            [x1[index], x2[index]],
            [y[index], y[index]],
            color="#8E9CAB",
            linewidth=0.7,
            zorder=4,
        )[0]
        tag(rung, "data", f"helix_rung_{index}")

    # Chromosomal blocks and the strongest targeted locus.
    block_y = [10.1, 13.1, 16.1, 19.1, 22.1]
    block_colors = [BLUE, PURPLE, RED, PURPLE, BLUE]
    for index, (y0, color) in enumerate(zip(block_y, block_colors)):
        block = FancyBboxPatch(
            (52.8, y0 - 0.45),
            4.7,
            0.9,
            boxstyle="round,pad=0.04,rounding_size=0.3",
            facecolor=color if index == 2 else WHITE,
            edgecolor=color,
            linewidth=0.9,
            zorder=5,
        )
        ax.add_patch(tag(block, "data", f"local_block_{index}"))
    label(
        ax, 58.5, 16.1, "SMAD3", size=6.1, weight="bold",
        color=RED, ha="left", name="smad3_label", category="annotations"
    )
    smad_link = ax.plot([57.6, 58.2], [16.1, 16.1], color=RED, linewidth=0.7)[0]
    tag(smad_link, "annotations", "smad3_leader")

    label(
        ax, 50.0, 25.2, "LOCAL GENOME", size=9.2, weight="bold",
        color=BLUE_DARK, name="genome_heading"
    )
    label(
        ax, 50.0, 23.7, "LDSC · LAVA · colocalization", size=6.4,
        color=MUTED, name="genome_methods"
    )
    label(
        ax, 39.4, 19.9, "GLOBAL", size=5.8, weight="bold",
        color=MUTED, name="global_label", category="legend"
    )
    label(
        ax, 39.4, 17.7, "0/6", size=12.5, weight="bold",
        color=BLUE_DARK, name="global_count", category="data"
    )
    label(
        ax, 39.4, 16.2, "FDR", size=5.7, color=MUTED,
        name="global_fdr", category="legend"
    )
    label(
        ax, 61.0, 20.5, "LOCAL", size=5.8, weight="bold",
        color=MUTED, name="local_label", category="legend"
    )
    label(
        ax, 61.0, 18.3, "5/1,980", size=10.5, weight="bold",
        color=PURPLE, name="lava_discovery_count", category="data"
    )
    label(
        ax, 61.0, 17.0, "discovery", size=5.7, color=MUTED,
        name="lava_discovery_label", category="legend"
    )
    label(
        ax, 61.0, 13.2, "6/10", size=10.5, weight="bold",
        color=RED, name="lava_targeted_count", category="data"
    )
    label(
        ax, 61.0, 11.9, "targeted FDR", size=5.7, color=MUTED,
        name="lava_targeted_label", category="legend"
    )
    label(
        ax, 50.0, 7.1, "Sparse, subtype-dependent local sharing", size=7.1,
        weight="bold", color=PURPLE, name="genome_interpretation"
    )


def add_nasal(ax) -> None:
    # Stylized side-view sinonasal cavity plus epithelial mucosa.
    outline_vertices = [
        (72.8, 20.6),
        (77.0, 24.0),
        (84.3, 24.1),
        (89.7, 21.8),
        (94.0, 19.6),
        (91.6, 17.7),
        (89.0, 17.5),
        (91.6, 15.8),
        (90.1, 12.0),
        (84.7, 9.7),
        (79.7, 10.5),
        (75.0, 12.7),
        (72.8, 16.0),
        (72.8, 20.6),
    ]
    outline = Polygon(
        outline_vertices[:-1],
        closed=True,
        facecolor="#CBE7E4",
        edgecolor=TEAL_DARK,
        linewidth=1.25,
        joinstyle="round",
        zorder=3,
    )
    ax.add_patch(tag(outline, "data", "sinonasal_outline"))

    cavity_vertices = [
        (76.2, 19.6),
        (80.4, 22.0),
        (86.3, 21.6),
        (90.4, 19.5),
        (87.8, 18.2),
        (84.4, 18.7),
        (81.4, 17.2),
        (78.1, 17.0),
        (76.2, 19.6),
    ]
    cavity = Polygon(
        cavity_vertices[:-1],
        closed=True,
        facecolor=WHITE,
        edgecolor=TEAL,
        linewidth=0.85,
        joinstyle="round",
        zorder=4,
    )
    ax.add_patch(tag(cavity, "data", "sinonasal_cavity"))

    mucosa_x = np.linspace(76.7, 90.0, 90)
    mucosa_y = 14.2 + 0.65 * np.sin(np.linspace(0, 4.1 * np.pi, len(mucosa_x)))
    mucosa = ax.plot(
        mucosa_x,
        mucosa_y,
        color=TEAL_DARK,
        linewidth=2.0,
        solid_capstyle="round",
        zorder=5,
    )[0]
    tag(mucosa, "data", "nasal_mucosal_surface")

    for index, x in enumerate(np.linspace(77.1, 89.7, 13)):
        y = 14.2 + 0.65 * np.sin(index / 12 * 4.1 * np.pi)
        cell = Ellipse(
            (x, y - 0.75),
            0.78,
            1.15,
            facecolor="#F5FBFA",
            edgecolor=TEAL,
            linewidth=0.52,
            zorder=5,
        )
        ax.add_patch(tag(cell, "data", f"nasal_epithelial_cell_{index}"))

    # Polyp and a few immune cells make the CRSwNP phenotype visually explicit.
    polyp = Ellipse(
        (87.7, 11.7),
        3.5,
        2.0,
        angle=-8,
        facecolor="#F2C6CE",
        edgecolor=RED,
        linewidth=0.8,
        zorder=4,
    )
    ax.add_patch(tag(polyp, "data", "nasal_polyp"))
    for index, (x, y, color) in enumerate(
        [(82.0, 18.9, BLUE), (84.2, 20.3, PURPLE), (86.3, 18.7, GUT), (88.0, 20.5, RED)]
    ):
        immune = Circle((x, y), 0.33, facecolor=color, edgecolor=WHITE, linewidth=0.45, zorder=6)
        ax.add_patch(tag(immune, "data", f"nasal_immune_cell_{index}"))

    label(
        ax, 83.7, 25.2, "NASAL CRSwNP", size=9.2, weight="bold",
        color=TEAL_DARK, name="nasal_heading"
    )
    label(
        ax, 83.7, 23.7, "GEO bulk · Liao 2025 single cell", size=6.4,
        color=MUTED, name="nasal_datasets"
    )
    label(
        ax, 83.7, 19.8, "1/102 · 0/102", size=10.2, weight="bold",
        color=TEAL_DARK, name="bulk_robust_counts", category="data"
    )
    label(
        ax, 83.7, 18.3, "fry · camera", size=5.8, color=MUTED,
        name="bulk_method_labels", category="legend"
    )
    label(
        ax, 83.7, 16.5, "0/1,000 size matched", size=6.4,
        weight="bold", color=RED, name="size_match_count", category="data"
    )
    label(
        ax, 83.7, 7.1, "No cross-organ transcriptional specificity", size=7.1,
        weight="bold", color=TEAL_DARK, name="nasal_interpretation"
    )


def add_connectors_and_claim(ax) -> None:
    for index, (x1, x2, color) in enumerate(((29.0, 35.0, GUT), (65.0, 71.0, TEAL))):
        arrow = FancyArrowPatch(
            (x1, 14.1),
            (x2, 14.1),
            arrowstyle="-|>",
            mutation_scale=9,
            linewidth=1.25,
            color=color,
            connectionstyle="arc3,rad=0.0",
            zorder=6,
        )
        ax.add_patch(tag(arrow, "annotations", f"evidence_flow_arrow_{index}"))

    claim = FancyBboxPatch(
        (5.0, 3.0),
        90.0,
        2.7,
        boxstyle="round,pad=0.0,rounding_size=0.55",
        facecolor="#F6F8FA",
        edgecolor="#C9D3DD",
        linewidth=0.7,
        zorder=8,
    )
    ax.add_patch(tag(claim, "annotations", "claim_boundary_band"))
    retained = Rectangle(
        (5.0, 3.0), 42.0, 2.7, facecolor=GREEN_PALE, edgecolor="none", zorder=8
    )
    ax.add_patch(tag(retained, "annotations", "retained_evidence_field"))
    label(
        ax, 7.0, 4.35,
        "RETAINED  sparse CRSwNP-local genomic sharing",
        size=6.7, weight="bold", color=GREEN, ha="left",
        name="retained_claim", category="annotations"
    )
    label(
        ax, 49.2, 4.35,
        "Boundary: locus-specific asthma sensitivity; no causal or CD-specific axis",
        size=6.45, weight="bold", color=RED, ha="left",
        name="boundary_claim", category="annotations"
    )


figure = plt.figure(figsize=(9.2001, 3.0), facecolor=WHITE)
axis = figure.add_axes([0, 0, 1, 1])
axis.set_xlim(0, 100)
axis.set_ylim(0, 30)
axis.set_aspect("auto")
axis.set_axis_off()

add_background(axis)
add_gut(axis)
add_genome(axis)
add_nasal(axis)
add_connectors_and_claim(axis)

stem = OUT / "Graphical_Abstract_Human_Genomics_920x300_v5_vector"
figure.savefig(stem.with_suffix(".svg"), format="svg", facecolor=WHITE)
figure.savefig(stem.with_suffix(".pdf"), format="pdf", facecolor=WHITE)
figure.savefig(stem.with_suffix(".png"), format="png", dpi=100, facecolor=WHITE)
base.semanticize_svg(stem.with_suffix(".svg"), [PANEL])
plt.close(figure)

print(
    "Created fully vector Graphical_Abstract_Human_Genomics_920x300_v5_vector "
    "as live-text SVG/PDF and exact 920x300 PNG."
)
