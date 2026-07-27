#!/usr/bin/env python3
"""Create the Human Genomics boundary-focused graphical abstract."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import matplotlib as mpl

mpl.rcParams["svg.fonttype"] = "none"
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["text.usetex"] = False
mpl.rcParams["font.family"] = "DejaVu Sans"

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
import pandas as pd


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
PANEL_OUT = OUT / "panels_v3"
OUT.mkdir(parents=True, exist_ok=True)
PANEL_OUT.mkdir(parents=True, exist_ok=True)

INK = "#25364A"
MUTED = "#68798A"
GRID = "#D6DEE6"
BLUE = "#2D78B7"
ORANGE = "#D95F0E"
GREEN = "#238B45"
RED = "#B2182B"
PURPLE = "#756BB1"
PALE_BLUE = "#E8F2F8"
PALE_ORANGE = "#FCEBDD"
PALE_GREEN = "#E8F3EA"
PALE_RED = "#F9E7E8"
PALE_GRAY = "#F3F5F7"
WHITE = "#FFFFFF"


def tag_text(axis, panel: str, category: str, name: str, *args, **kwargs):
    artist = axis.text(*args, **kwargs)
    base.tag(artist, panel, category, name)
    return artist


def panel_frame(axis, panel: str, accent: str) -> None:
    frame = FancyBboxPatch(
        (0, 0),
        1,
        1,
        boxstyle="round,pad=0.012,rounding_size=0.025",
        transform=axis.transAxes,
        facecolor=WHITE,
        edgecolor=GRID,
        linewidth=0.85,
        clip_on=False,
    )
    axis.add_patch(frame)
    base.tag(frame, panel, "panel", "frame")
    bar = Rectangle(
        (0, 0.965),
        1,
        0.035,
        transform=axis.transAxes,
        facecolor=accent,
        edgecolor="none",
        clip_on=False,
    )
    axis.add_patch(bar)
    base.tag(bar, panel, "panel", "accent")
    axis.set_axis_off()


def rounded_box(
    axis,
    panel: str,
    name: str,
    xywh: tuple[float, float, float, float],
    fill: str,
    edge: str,
    linewidth: float = 0.65,
) -> FancyBboxPatch:
    x, y, width, height = xywh
    patch = FancyBboxPatch(
        (x, y),
        width,
        height,
        boxstyle="round,pad=0.010,rounding_size=0.022",
        transform=axis.transAxes,
        facecolor=fill,
        edgecolor=edge,
        linewidth=linewidth,
    )
    axis.add_patch(patch)
    base.tag(patch, panel, "annotations", name)
    return patch


def connector(axis, panel: str, name: str, x1: float, x2: float, y: float) -> None:
    line = axis.plot(
        [x1, x2],
        [y, y],
        transform=axis.transAxes,
        color=MUTED,
        linewidth=0.8,
        solid_capstyle="round",
    )[0]
    base.tag(line, panel, "annotations", name)
    arrow = axis.scatter(
        [x2],
        [y],
        transform=axis.transAxes,
        marker=">",
        s=11,
        color=MUTED,
        linewidth=0,
        zorder=3,
    )
    base.tag(arrow, panel, "annotations", f"{name}_arrow")


comparison = pd.read_csv(
    ROOT / "results" / "revision_active_uninflamed_comparison.tsv", sep="\t"
)
records = comparison.set_index("method").to_dict(orient="index")
required_methods = {
    "legacy_fgsea_gene_permutation",
    "fry_self_contained_rotation",
    "camera_competitive_intergene_correlation_estimated",
    "fry_size_matched_active_resampling_paired",
}
if not required_methods.issubset(records):
    raise RuntimeError("Transcriptomic comparison table is incomplete")

robustness = json.loads(
    (ROOT / "results" / "revision_transcriptomic_robustness_qc.json").read_text(
        encoding="utf-8"
    )
)
lava = json.loads(
    (ROOT / "results" / "lava" / "lava_summary.json").read_text(encoding="utf-8")
)
lava_sensitivity = json.loads(
    (
        ROOT
        / "results"
        / "lava"
        / "lava_targeted_sensitivity_summary.json"
    ).read_text(encoding="utf-8")
)
candidate_lava = pd.read_csv(
    ROOT / "results" / "lava" / "lava_candidate_interval_results.tsv", sep="\t"
)
candidate_lava = candidate_lava.loc[
    candidate_lava["candidate_supporting_pair"]
    .astype(str)
    .str.lower()
    .eq("true")
].copy()

legacy = records["legacy_fgsea_gene_permutation"]
fry = records["fry_self_contained_rotation"]
camera = records["camera_competitive_intergene_correlation_estimated"]
paired = records["fry_size_matched_active_resampling_paired"]

candidate_attempted = int(
    (
        candidate_lava["bivar_attempted"]
        .astype(str)
        .str.lower()
        .eq("true")
        & candidate_lava["process_status"].eq("processed")
    ).sum()
)
candidate_fdr = int(
    pd.to_numeric(
        candidate_lava["q_bh_candidate_targeted_family"],
        errors="coerce",
    ).lt(0.05).sum()
)


def draw_apparent_signal(axis) -> None:
    panel = "A"
    panel_frame(axis, panel, ORANGE)
    tag_text(
        axis,
        panel,
        "labels",
        "header",
        0.055,
        0.885,
        "Apparent cross-organ recurrence",
        transform=axis.transAxes,
        ha="left",
        va="center",
        fontsize=9.6,
        fontweight="bold",
        color=INK,
    )
    rounded_box(axis, panel, "legacy_count_box", (0.06, 0.45, 0.31, 0.29), PALE_ORANGE, ORANGE)
    tag_text(
        axis,
        panel,
        "data",
        "legacy_count",
        0.215,
        0.615,
        f"{int(legacy['active_pass'])}",
        transform=axis.transAxes,
        ha="center",
        va="center",
        fontsize=23,
        fontweight="bold",
        color=ORANGE,
    )
    tag_text(
        axis,
        panel,
        "labels",
        "legacy_denom",
        0.215,
        0.495,
        f"of {int(legacy['active_total'])} active-CD tests",
        transform=axis.transAxes,
        ha="center",
        va="center",
        fontsize=6.4,
        color=INK,
    )
    rounded_box(axis, panel, "assumption_box", (0.43, 0.45, 0.51, 0.29), PALE_RED, RED)
    tag_text(
        axis,
        panel,
        "annotations",
        "assumption_header",
        0.685,
        0.655,
        "Gene-permutation null\nwas too permissive",
        transform=axis.transAxes,
        ha="center",
        va="center",
        fontsize=6.3,
        fontweight="bold",
        color=RED,
        linespacing=1.05,
    )
    tag_text(
        axis,
        panel,
        "annotations",
        "assumption_text",
        0.685,
        0.545,
        "gene permutations did not model\nintergene correlation or sample structure",
        transform=axis.transAxes,
        ha="center",
        va="center",
        fontsize=6.1,
        color=INK,
        linespacing=1.15,
    )
    tag_text(
        axis,
        panel,
        "annotations",
        "historical_boundary",
        0.50,
        0.205,
        "A large hit count was a method-dependent observation,\nnot evidence of an active gut–nose program.",
        transform=axis.transAxes,
        ha="center",
        va="center",
        fontsize=6.5,
        color=INK,
        linespacing=1.2,
    )


def draw_stress_tests(axis) -> None:
    panel = "B"
    panel_frame(axis, panel, BLUE)
    tag_text(
        axis,
        panel,
        "labels",
        "header",
        0.055,
        0.885,
        "Correlation-aware stress tests",
        transform=axis.transAxes,
        ha="left",
        va="center",
        fontsize=9.6,
        fontweight="bold",
        color=INK,
    )
    boxes = [
        (0.055, PALE_BLUE, BLUE, "fry rotation", f"{int(fry['active_pass'])}/{int(fry['active_total'])}"),
        (0.365, PALE_GRAY, MUTED, "camera", f"{int(camera['active_pass'])}/{int(camera['active_total'])}"),
        (0.675, PALE_GREEN, GREEN, "size matched", "0/1000"),
    ]
    for index, (x, fill, edge, label, value) in enumerate(boxes):
        rounded_box(axis, panel, f"audit_box_{index}", (x, 0.55, 0.255, 0.20), fill, edge)
        tag_text(
            axis,
            panel,
            "labels",
            f"audit_label_{index}",
            x + 0.1275,
            0.695,
            label,
            transform=axis.transAxes,
            ha="center",
            va="center",
            fontsize=6.3,
            color=MUTED,
        )
        tag_text(
            axis,
            panel,
            "data",
            f"audit_value_{index}",
            x + 0.1275,
            0.605,
            value,
            transform=axis.transAxes,
            ha="center",
            va="center",
            fontsize=11,
            fontweight="bold",
            color=edge,
        )
    connector(axis, panel, "audit_connector_1", 0.315, 0.355, 0.65)
    connector(axis, panel, "audit_connector_2", 0.625, 0.665, 0.65)

    rounded_box(axis, panel, "concentration_box", (0.055, 0.20, 0.40, 0.17), PALE_RED, RED)
    tag_text(
        axis,
        panel,
        "annotations",
        "concentration",
        0.255,
        0.285,
        "4/5 FDR positives\nin one bulk contrast",
        transform=axis.transAxes,
        ha="center",
        va="center",
        fontsize=6.5,
        fontweight="bold",
        color=RED,
        linespacing=1.15,
    )
    rounded_box(axis, panel, "control_box", (0.505, 0.20, 0.44, 0.17), PALE_ORANGE, ORANGE)
    tag_text(
        axis,
        panel,
        "annotations",
        "control",
        0.725,
        0.285,
        "psoriasis control: 2/8 bulk\nsingle-cell control: 0/172",
        transform=axis.transAxes,
        ha="center",
        va="center",
        fontsize=6.2,
        fontweight="bold",
        color=INK,
        linespacing=1.15,
    )


def draw_boundary(axis) -> None:
    panel = "C"
    panel_frame(axis, panel, GREEN)
    tag_text(
        axis,
        panel,
        "labels",
        "header",
        0.055,
        0.885,
        "Evidence retained after falsification",
        transform=axis.transAxes,
        ha="left",
        va="center",
        fontsize=9.35,
        fontweight="bold",
        color=INK,
    )
    rows = [
        (
            "Global LDSC",
            "0/6 FDR significant",
            "modest rg not excluded",
            BLUE,
            PALE_BLUE,
        ),
        (
            "LAVA families",
            f"{int(lava['fdr_significant_core_family'])}/{int(lava['bivariate_tests_core_family'])} discovery; {candidate_fdr}/{candidate_attempted} targeted",
            f"{int(lava['candidate_targeted_positive_rows'])}/10 rho > 0 · "
            f"asthma-cond {int(lava_sensitivity['asthma_conditioned_candidate_fdr_significant'])}/8 estimable",
            PURPLE,
            "#F0ECF7",
        ),
        (
            "Selected coloc",
            "4 intervals; SMAD3 strongest",
            "BACH2 · SH2B3 · SMAD3 · ZFP90",
            ORANGE,
            PALE_ORANGE,
        ),
    ]
    for index, (label, result, note, edge, fill) in enumerate(rows):
        y = 0.70 - index * 0.17
        rounded_box(axis, panel, f"evidence_row_{index}", (0.055, y - 0.065, 0.89, 0.125), fill, edge)
        tag_text(
            axis,
            panel,
            "labels",
            f"evidence_label_{index}",
            0.08,
            y + 0.018,
            label,
            transform=axis.transAxes,
            ha="left",
            va="center",
            fontsize=6.3,
            fontweight="bold",
            color=edge,
        )
        tag_text(
            axis,
            panel,
            "data",
            f"evidence_result_{index}",
            0.92,
            y + 0.018,
            result,
            transform=axis.transAxes,
            ha="right",
            va="center",
            fontsize=6.0,
            fontweight="bold",
            color=INK,
        )
        tag_text(
            axis,
            panel,
            "annotations",
            f"evidence_note_{index}",
            0.08,
            y - 0.032,
            note,
            transform=axis.transAxes,
            ha="left",
            va="center",
            fontsize=5.7,
            color=MUTED,
        )

    rounded_box(axis, panel, "claim_box", (0.055, 0.09, 0.89, 0.13), PALE_RED, RED)
    tag_text(
        axis,
        panel,
        "annotations",
        "claim_boundary",
        0.50,
        0.155,
        "Local hypotheses remain; a causal, atopy-independent,\nor CD-specific gut–nose axis is not supported.",
        transform=axis.transAxes,
        ha="center",
        va="center",
        fontsize=6.4,
        fontweight="bold",
        color=RED,
        linespacing=1.15,
    )


# A microscopic epsilon avoids Windows/Agg truncating the PNG to 919 pixels.
figure = plt.figure(figsize=(9.2001, 3.0), facecolor=WHITE)
ax_a = figure.add_axes([0.018, 0.075, 0.295, 0.85])
ax_b = figure.add_axes([0.352, 0.075, 0.295, 0.85])
ax_c = figure.add_axes([0.686, 0.075, 0.295, 0.85])

draw_apparent_signal(ax_a)
draw_stress_tests(ax_b)
draw_boundary(ax_c)

panel_axes = {"A": [ax_a], "B": [ax_b], "C": [ax_c]}
base.save_panel_crops(figure, panel_axes, PANEL_OUT, "Graphical_Abstract_v3")
for panel in panel_axes:
    base.semanticize_svg(
        PANEL_OUT / f"Graphical_Abstract_v3_panel_{panel}.svg", [panel]
    )

stem = OUT / "Graphical_Abstract_Human_Genomics_920x300_v3"
figure.savefig(stem.with_suffix(".svg"), format="svg", facecolor=WHITE)
figure.savefig(stem.with_suffix(".pdf"), format="pdf", facecolor=WHITE)
figure.savefig(stem.with_suffix(".png"), format="png", dpi=100, facecolor=WHITE)
base.semanticize_svg(stem.with_suffix(".svg"), ["A", "B", "C"])
plt.close(figure)

print(
    "Created boundary-focused Graphical_Abstract_Human_Genomics_920x300_v3 "
    "as editable SVG/PDF and exact 920x300 PNG."
)
