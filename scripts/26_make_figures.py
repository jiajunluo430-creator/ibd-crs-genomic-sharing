#!/usr/bin/env python3
"""Generate vector and raster manuscript figures from verified project results."""

from __future__ import annotations

import json
import importlib.util
import math
import textwrap
from pathlib import Path

import matplotlib as mpl

mpl.rcParams["svg.fonttype"] = "none"
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["text.usetex"] = False

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap, TwoSlopeNorm
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
import numpy as np
import pandas as pd


PROJECT_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if str(PROJECT_ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the designated F-drive project root")
RESULTS = PROJECT_ROOT / "results"
FIGURES = PROJECT_ROOT / "figures"
SUPPLEMENT = FIGURES / "supplementary"
PANEL_ROOT = FIGURES / "panels"
FIGURES.mkdir(parents=True, exist_ok=True)
SUPPLEMENT.mkdir(parents=True, exist_ok=True)
PANEL_ROOT.mkdir(parents=True, exist_ok=True)

base_path = PROJECT_ROOT / "scripts" / "43_make_journal_style_transcriptomic_figures.py"
spec = importlib.util.spec_from_file_location("journal_figures_base", base_path)
if spec is None or spec.loader is None:
    raise RuntimeError("Could not load the established figure-style module")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

mpl.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 9,
        "axes.titlesize": 11,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "text.usetex": False,
    }
)

COLORS = {
    "ink": "#243447",
    "blue": "#2C7FB8",
    "blue_light": "#D7EAF4",
    "orange": "#D95F0E",
    "orange_light": "#FDD0A2",
    "purple": "#756BB1",
    "purple_light": "#E7E1EF",
    "green": "#238B45",
    "green_light": "#D9F0D3",
    "red": "#B2182B",
    "gray": "#8C8C8C",
    "gray_light": "#ECECEC",
    "white": "#FFFFFF",
}


def read_tsv(name: str) -> pd.DataFrame:
    return pd.read_csv(RESULTS / name, sep="\t")


def tag_panel_axes(panel: str, axes: list[plt.Axes]) -> None:
    """Assign existing Matplotlib artists to Illustrator semantic groups."""

    seen: set[int] = set()

    def tag_once(artist, category: str, name: str) -> None:
        if artist is None or id(artist) in seen or not hasattr(artist, "set_gid"):
            return
        seen.add(id(artist))
        base.tag(artist, panel, category, name)

    for axis_index, axis in enumerate(axes):
        prefix = f"axis_{axis_index}"
        for name, spine in axis.spines.items():
            tag_once(spine, "axis", f"{prefix}_spine_{name}")
        for index, line in enumerate(
            list(axis.get_xgridlines())
            + list(axis.get_ygridlines())
            + list(axis.get_xticklines())
            + list(axis.get_yticklines())
        ):
            tag_once(line, "axis", f"{prefix}_guide_{index}")
        for name, artist in (
            ("x_label", axis.xaxis.label),
            ("y_label", axis.yaxis.label),
            ("title", axis.title),
            ("title_left", axis._left_title),
            ("title_right", axis._right_title),
        ):
            tag_once(artist, "labels", f"{prefix}_{name}")
        for index, text in enumerate(
            list(axis.get_xticklabels()) + list(axis.get_yticklabels())
        ):
            tag_once(text, "labels", f"{prefix}_tick_label_{index}")
        for index, artist in enumerate(axis.lines):
            tag_once(artist, "data", f"{prefix}_line_{index}")
        for index, artist in enumerate(axis.collections):
            tag_once(artist, "data", f"{prefix}_collection_{index}")
        for index, artist in enumerate(axis.patches):
            tag_once(artist, "data", f"{prefix}_patch_{index}")
        for index, artist in enumerate(axis.images):
            tag_once(artist, "data", f"{prefix}_image_{index}")
        for index, artist in enumerate(axis.texts):
            category = (
                "labels"
                if artist.get_text().strip() in {panel, f"{panel} "}
                else "annotations"
            )
            tag_once(artist, category, f"{prefix}_text_{index}")
        legend = axis.get_legend()
        if legend is not None:
            base.tag_legend(legend, panel, f"{prefix}_legend")


def save_figure(
    fig: plt.Figure,
    output_dir: Path,
    stem: str,
    panel_axes: dict[str, list[plt.Axes]] | None = None,
) -> None:
    if panel_axes:
        for panel, axes in panel_axes.items():
            tag_panel_axes(panel, axes)
    for suffix in ("png", "pdf", "svg"):
        path = output_dir / f"{stem}.{suffix}"
        kwargs = {"facecolor": "white"}
        if suffix == "png":
            kwargs["dpi"] = 300
        fig.savefig(path, **kwargs)
    if panel_axes:
        base.semanticize_svg(output_dir / f"{stem}.svg", panel_axes)
        panel_dir = PANEL_ROOT / stem
        panel_dir.mkdir(parents=True, exist_ok=True)
        base.save_panel_crops(fig, panel_axes, panel_dir, stem)
        for panel in panel_axes:
            base.semanticize_svg(
                panel_dir / f"{stem}_panel_{panel}.svg",
                [panel],
            )
    plt.close(fig)


def add_panel_label(ax: plt.Axes, label: str) -> None:
    ax.text(
        -0.08,
        1.05,
        label,
        transform=ax.transAxes,
        fontsize=12,
        fontweight="bold",
        va="bottom",
        ha="left",
    )


def wrap(value: str, width: int = 25) -> str:
    return "\n".join(textwrap.wrap(str(value), width=width))


def force_vector_colorbar(colorbar) -> None:
    """Prevent Matplotlib from rasterizing continuous colorbar solids."""

    solids = getattr(colorbar, "solids", None)
    if solids is not None:
        solids.set_rasterized(False)


# Figure 1 -------------------------------------------------------------------
lava_summary = json.loads(
    (RESULTS / "lava" / "lava_summary.json").read_text(encoding="utf-8")
)
if lava_summary.get("core_pairs") != 6:
    raise RuntimeError("Verified six-pair LAVA summary is required for Figure 1")

fig, ax = plt.subplots(figsize=(15.6, 3.75))
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")

node_x = np.array([0.07, 0.275, 0.485, 0.695, 0.91])
node_colors = [
    COLORS["blue"],
    "#3A8FB7",
    COLORS["purple"],
    COLORS["orange"],
    COLORS["green"],
]
ax.plot(
    [node_x[0], node_x[-1]],
    [0.54, 0.54],
    color="#AAB7C1",
    linewidth=2.0,
    solid_capstyle="round",
    zorder=1,
)
for index in range(len(node_x) - 1):
    ax.add_patch(
        FancyArrowPatch(
            (node_x[index] + 0.025, 0.54),
            (node_x[index + 1] - 0.025, 0.54),
            arrowstyle="-|>",
            mutation_scale=11,
            linewidth=1.0,
            color="#73818C",
            zorder=2,
        )
    )

titles = [
    "Bounded phenotypes",
    "Genetic calibration",
    "Local evidence",
    "Asthma sensitivity",
    "Orthogonal context",
]
kickers = [
    "IBD / CD / UC × broad CRS / CRSwNP",
    "GRCh37 HM3 · core h² Z > 8",
    "Global-null, regionally heterogeneous",
    "Candidate and discovery layers diverge",
    "Intestine → nasal bulk → nasal single cell",
]
details = [
    "Context only: CRSsNP, nasal polyps,\nUKB broad CRS and asthma",
    "6 global rg: 0 FDR-positive\nMDE80 |rg| = 0.14–0.20",
    (
        f"Discovery: {lava_summary['fdr_significant_core_family']}/"
        f"{lava_summary['bivariate_tests_core_family']} rows → "
        f"{lava_summary['fdr_significant_distinct_blocks']} CRSwNP blocks\n"
        "Selected candidates: 6/10 FDR; all rho > 0"
    ),
    "Candidate: 0/8 estimable retained\nDiscovery: 3/5 retained; 2 unavailable",
    "IBDverse + 3 bulk cohorts + donor pseudobulk\n"
    "Strict active CD: 1/102 fry; 0/102 camera",
]

for index, (x, color, title, kicker, detail) in enumerate(
    zip(node_x, node_colors, titles, kickers, details), start=1
):
    ax.scatter(
        [x],
        [0.54],
        s=560,
        color=color,
        edgecolor="white",
        linewidth=1.6,
        zorder=4,
    )
    ax.text(
        x,
        0.54,
        str(index),
        ha="center",
        va="center",
        fontsize=10,
        fontweight="bold",
        color="white",
        zorder=5,
    )
    ax.text(
        x,
        0.88,
        title,
        ha="center",
        va="bottom",
        fontsize=10.3,
        fontweight="bold",
        color=COLORS["ink"],
    )
    ax.text(
        x,
        0.81,
        kicker,
        ha="center",
        va="top",
        fontsize=7.6,
        color=color,
        fontweight="semibold",
    )
    ax.plot(
        [x - 0.065, x + 0.065],
        [0.745, 0.745],
        color=color,
        linewidth=1.3,
        alpha=0.85,
    )
    ax.text(
        x,
        0.39,
        detail,
        ha="center",
        va="top",
        fontsize=7.7,
        color=COLORS["ink"],
        linespacing=1.35,
    )

# Small data glyphs reinforce analysis type without turning the figure into cards.
for row in range(3):
    for col in range(2):
        ax.scatter(
            node_x[0] - 0.027 + col * 0.054,
            0.135 + row * 0.035,
            s=22,
            color=COLORS["blue"] if col == 0 else COLORS["orange"],
            alpha=0.85,
        )
for offset, color in zip((-0.034, 0, 0.034), ("#B2182B", "#756BB1", "#D95F0E")):
    ax.vlines(
        node_x[2] + offset,
        0.12,
        0.12 + (0.07 if offset else 0.11),
        color=color,
        linewidth=3.0,
    )
for offset, color in zip((-0.045, 0, 0.045), (COLORS["blue"], COLORS["orange"], COLORS["green"])):
    ax.scatter(node_x[4] + offset, 0.16, s=50, color=color, alpha=0.9)

fig.subplots_adjust(left=0.02, right=0.99, top=0.98, bottom=0.03)
save_figure(
    fig,
    FIGURES,
    "Figure_1_study_design_and_gate",
    {"A": [ax]},
)


# Figure 2 -------------------------------------------------------------------
rg = read_tsv("ldsc_rg_results.tsv")
rg = rg[rg["mode"].eq("n_eff_primary")].copy()
label_map = {
    "IBD__CRS_FINNGEN": "IBD - broad CRS",
    "CD__CRS_FINNGEN": "CD - broad CRS",
    "UC__CRS_FINNGEN": "UC - broad CRS",
    "IBD__CRSWNP_META": "IBD - CRSwNP",
    "CD__CRSWNP_META": "CD - CRSwNP",
    "UC__CRSWNP_META": "UC - CRSwNP",
    "IBD__CRSSNP_META": "IBD - CRSsNP",
    "CD__CRSSNP_META": "CD - CRSsNP",
    "UC__CRSSNP_META": "UC - CRSsNP",
    "IBD__NASALPOLYP_FINNGEN": "IBD - nasal-polyp proxy",
    "CD__NASALPOLYP_FINNGEN": "CD - nasal-polyp proxy",
    "UC__NASALPOLYP_FINNGEN": "UC - nasal-polyp proxy",
    "IBD__CRS_UKB": "IBD - UKB broad CRS",
    "CD__CRS_UKB": "CD - UKB broad CRS",
    "UC__CRS_UKB": "UC - UKB broad CRS",
    "IBD__ASTHMA_META": "IBD - asthma",
    "CD__ASTHMA_META": "CD - asthma",
    "UC__ASTHMA_META": "UC - asthma",
    "CRSWNP_META__ASTHMA_META": "CRSwNP - asthma",
    "CRSSNP_META__ASTHMA_META": "CRSsNP - asthma",
}


def forest_panel(
    ax: plt.Axes,
    pair_ids: list[str],
    title: str,
    xlim: tuple[float, float],
    colors: list[str],
) -> None:
    subset = rg.set_index("pair_id").loc[pair_ids].reset_index()
    y = np.arange(len(subset))[::-1]
    for band_index, y_value in enumerate(y):
        if band_index % 2 == 0:
            ax.axhspan(
                y_value - 0.43,
                y_value + 0.43,
                color="#F5F8FA",
                zorder=0,
            )
    for index, row in subset.iterrows():
        color = colors[index]
        open_marker = "CRS_UKB" in row["pair_id"]
        ax.errorbar(
            row["rg"],
            y[index],
            xerr=1.96 * row["se"],
            fmt="o",
            markersize=6,
            markerfacecolor="white" if open_marker else color,
            markeredgecolor=color,
            color=color,
            ecolor=color,
            elinewidth=1.4,
            capsize=2.5,
            zorder=3,
        )
        if bool(row["fdr_significant"]):
            ax.text(
                xlim[1] - 0.015 * (xlim[1] - xlim[0]),
                y[index],
                "FDR",
                va="center",
                ha="right",
                fontsize=7.5,
                color=color,
                fontweight="bold",
            )
    ax.axvline(0, color="#5E6B73", linewidth=0.9, linestyle=(0, (3, 2)), zorder=1)
    ax.set_yticks(y)
    ax.set_yticklabels([label_map[value] for value in pair_ids])
    ax.set_xlim(*xlim)
    ax.set_xlabel("Genetic correlation (rg), 95% CI")
    add_panel_label(ax, title.split()[0])
    ax.set_title(
        title.split("  ", 1)[1],
        loc="left",
        fontsize=10.5,
        fontweight="bold",
        color=COLORS["ink"],
        pad=8,
    )
    ax.grid(axis="x", color="#DCE3E8", linewidth=0.6)
    ax.set_ylim(-0.7, len(subset) - 0.3)


fig, axes = plt.subplots(2, 2, figsize=(14.8, 8.6))
axes = axes.ravel()
core_pairs = [
    "IBD__CRS_FINNGEN",
    "CD__CRS_FINNGEN",
    "UC__CRS_FINNGEN",
    "IBD__CRSWNP_META",
    "CD__CRSWNP_META",
    "UC__CRSWNP_META",
]
forest_panel(
    axes[0],
    core_pairs,
    "A  Bounded phenotype matrix",
    (-0.25, 0.35),
    [COLORS["blue"]] * 3 + [COLORS["orange"]] * 3,
)
source_pairs = [
    "IBD__CRSSNP_META",
    "CD__CRSSNP_META",
    "UC__CRSSNP_META",
    "IBD__NASALPOLYP_FINNGEN",
    "CD__NASALPOLYP_FINNGEN",
    "UC__NASALPOLYP_FINNGEN",
    "IBD__CRS_UKB",
    "CD__CRS_UKB",
    "UC__CRS_UKB",
]
forest_panel(
    axes[1],
    source_pairs,
    "B  Subtype and source context",
    (-0.25, 0.45),
    [COLORS["purple"]] * 3
    + [COLORS["orange"]] * 3
    + [COLORS["gray"]] * 3,
)
atopy_pairs = [
    "IBD__ASTHMA_META",
    "CD__ASTHMA_META",
    "UC__ASTHMA_META",
    "CRSWNP_META__ASTHMA_META",
    "CRSSNP_META__ASTHMA_META",
]
forest_panel(
    axes[2],
    atopy_pairs,
    "C  Asthma context",
    (-0.15, 0.75),
    [COLORS["red"]] * 5,
)

lava_fdr = pd.read_csv(
    RESULTS / "lava" / "lava_fdr_significant_results.tsv", sep="\t"
).sort_values(["chr", "start", "pair_id", "p"])
if lava_fdr.empty:
    raise RuntimeError("Figure 2 requires at least one core-family FDR LAVA result")
lava_pair_color = {
    "IBD__CRS_FINNGEN": COLORS["blue"],
    "CD__CRS_FINNGEN": COLORS["purple"],
    "UC__CRS_FINNGEN": COLORS["green"],
    "IBD__CRSWNP_META": COLORS["orange"],
    "CD__CRSWNP_META": COLORS["red"],
    "UC__CRSWNP_META": "#B8860B",
}
lava_labels = []
lava_y = np.arange(len(lava_fdr))[::-1]
for index, row in lava_fdr.reset_index(drop=True).iterrows():
    color = lava_pair_color[row["pair_id"]]
    if index % 2 == 0:
        axes[3].axhspan(
            lava_y[index] - 0.43,
            lava_y[index] + 0.43,
            color="#F5F8FA",
            zorder=0,
        )
    boundary_truncated = (
        row["rho.lower"] <= -0.999 or row["rho.upper"] >= 0.999
    )
    axes[3].hlines(
        lava_y[index],
        row["rho.lower"],
        row["rho.upper"],
        color=color,
        linewidth=1.5,
        zorder=2,
    )
    axes[3].scatter(
        row["rho"],
        lava_y[index],
        s=42,
        marker="s" if boundary_truncated else "o",
        color=color,
        edgecolor="white",
        linewidth=0.5,
        zorder=3,
    )
    axes[3].text(
        1.03,
        lava_y[index],
        f"q={row['q_bh_core_family']:.3g}"
        + (" †" if boundary_truncated else ""),
        ha="left",
        va="center",
        fontsize=7.0,
        color=color,
    )
    lava_labels.append(
        f"{label_map[row['pair_id']]}\n"
        f"chr{int(row['chr'])}:{row['start']/1e6:.1f}–{row['stop']/1e6:.1f} Mb"
    )
axes[3].axvline(
    0,
    color="#5E6B73",
    linewidth=0.9,
    linestyle=(0, (3, 2)),
    zorder=1,
)
axes[3].set_yticks(lava_y)
axes[3].set_yticklabels(lava_labels)
axes[3].set_xlim(-1.05, 1.24)
axes[3].set_ylim(-0.7, len(lava_fdr) - 0.3)
axes[3].set_xlabel("Local genetic correlation (rho), 95% CI")
axes[3].grid(axis="x", color="#DCE3E8", linewidth=0.6)
add_panel_label(axes[3], "D")
axes[3].set_title(
    "Genome-wide-family FDR LAVA signals",
    loc="left",
    fontsize=10.5,
    fontweight="bold",
    color=COLORS["ink"],
    pad=8,
)
fig.subplots_adjust(
    top=0.925,
    bottom=0.09,
    left=0.115,
    right=0.975,
    wspace=0.54,
    hspace=0.39,
)
save_figure(
    fig,
    FIGURES,
    "Figure_2_global_genetic_correlations",
    {
        "A": [axes[0]],
        "B": [axes[1]],
        "C": [axes[2]],
        "D": [axes[3]],
    },
)


# Figure 3 -------------------------------------------------------------------
evidence = read_tsv("interval_evidence_matrix.tsv")
evidence = evidence.sort_values("chrom")
lava_candidate = pd.read_csv(
    RESULTS / "lava" / "lava_candidate_interval_results.tsv", sep="\t"
)
lava_candidate = lava_candidate[
    lava_candidate["candidate_supporting_pair"]
    .astype(str)
    .str.lower()
    .eq("true")
].copy()
lava_sensitivity_all = pd.read_csv(
    RESULTS / "lava" / "lava_targeted_overlap_asthma_sensitivity.tsv",
    sep="\t",
)
lava_sensitivity = lava_sensitivity_all[
    lava_sensitivity_all["analysis_family"].eq(
        "candidate_targeted_secondary_family"
    )
].copy()
row_labels = [f"{gene} (L{index + 1})" for index, gene in enumerate(evidence["gene"])]
count_columns = [
    "n_strong_broad_crs_finngen",
    "n_strong_crswnp_meta",
    "n_strong_crssnp_meta",
    "n_strong_nasal_polyp_finngen",
    "n_strong_broad_crs_ukb",
]
count_labels = [
    "Broad CRS\nFinnGen",
    "CRSwNP\nmeta",
    "CRSsNP\nmeta",
    "Nasal-polyp\nFinnGen",
    "Broad CRS\nUKB",
]
count_values = evidence[count_columns].to_numpy(dtype=float)
atopy_values = evidence[
    [
        "broad_crs_asthma_pp4",
        "crswnp_asthma_pp4",
        "crssnp_asthma_pp4",
    ]
].to_numpy(dtype=float)

fig = plt.figure(figsize=(15.6, 8.8))
grid = fig.add_gridspec(
    2,
    2,
    width_ratios=[1.34, 0.96],
    height_ratios=[0.94, 1.06],
    hspace=0.52,
    wspace=0.34,
    left=0.085,
    right=0.955,
    top=0.96,
    bottom=0.09,
)
ax_a = fig.add_subplot(grid[0, 0])
ax_b = fig.add_subplot(grid[0, 1])
ax_c = fig.add_subplot(grid[1, 0])
ax_d = fig.add_subplot(grid[1, 1])
count_cmap = ListedColormap(
    ["#F7F7F7", "#D7EAF4", "#74A9CF", "#0570B0"]
)
count_norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], count_cmap.N)
image = ax_a.pcolormesh(
    np.arange(count_values.shape[1] + 1) - 0.5,
    np.arange(count_values.shape[0] + 1) - 0.5,
    count_values,
    cmap=count_cmap,
    norm=count_norm,
    shading="flat",
    edgecolors="white",
    linewidth=1.2,
)
ax_a.set_xticks(np.arange(len(count_labels)))
ax_a.set_xticklabels(count_labels)
ax_a.set_yticks(np.arange(len(row_labels)))
ax_a.set_yticklabels(row_labels)
ax_a.set_ylim(count_values.shape[0] - 0.5, -0.5)
ax_a.tick_params(length=0)
for spine in ax_a.spines.values():
    spine.set_visible(False)
add_panel_label(ax_a, "A")
ax_a.set_title(
    "Source and subtype colocalization",
    loc="left",
    fontsize=10.5,
    fontweight="bold",
    color=COLORS["ink"],
    pad=8,
)
for i in range(count_values.shape[0]):
    for j in range(count_values.shape[1]):
        value = int(count_values[i, j])
        ax_a.text(
            j,
            i,
            str(value),
            ha="center",
            va="center",
            color="white" if value >= 2 else COLORS["ink"],
            fontweight="bold",
        )
cbar = fig.colorbar(
    image,
    ax=ax_a,
    ticks=[0, 1, 2, 3],
    fraction=0.035,
    pad=0.025,
)
force_vector_colorbar(cbar)
cbar.set_label("Strong pairs", fontsize=8)
cbar.ax.tick_params(labelsize=7, length=2)

atopy_image = ax_b.pcolormesh(
    np.arange(atopy_values.shape[1] + 1) - 0.5,
    np.arange(atopy_values.shape[0] + 1) - 0.5,
    atopy_values,
    cmap="OrRd",
    vmin=0,
    vmax=1,
    shading="flat",
    edgecolors="white",
    linewidth=1.2,
)
ax_b.set_xticks([0, 1, 2])
ax_b.set_xticklabels(
    ["Broad CRS-\nasthma", "CRSwNP-\nasthma", "CRSsNP-\nasthma"]
)
ax_b.set_yticks(np.arange(len(row_labels)))
ax_b.set_yticklabels(row_labels)
ax_b.set_ylim(atopy_values.shape[0] - 0.5, -0.5)
ax_b.tick_params(length=0)
for spine in ax_b.spines.values():
    spine.set_visible(False)
add_panel_label(ax_b, "B")
ax_b.set_title(
    "Sinonasal–asthma colocalization",
    loc="left",
    fontsize=10.5,
    fontweight="bold",
    color=COLORS["ink"],
    pad=8,
)
for i in range(atopy_values.shape[0]):
    for j in range(atopy_values.shape[1]):
        value = atopy_values[i, j]
        ax_b.text(
            j,
            i,
            f"{value:.2f}",
            ha="center",
            va="center",
            color="white" if value > 0.62 else COLORS["ink"],
            fontweight="bold",
        )
atopy_cbar = fig.colorbar(
    atopy_image,
    ax=ax_b,
    fraction=0.05,
    pad=0.03,
    label="Single-causal PP4",
)
force_vector_colorbar(atopy_cbar)
atopy_cbar.ax.tick_params(labelsize=7, length=2)

subtype_labels = {
    "BACH2": "CRSwNP",
    "SH2B3": "broad CRS /\nCRSsNP",
    "SMAD3": "CRSwNP",
    "ZFP90": "UC–CRSwNP",
}
integrated_columns = [
    "Core pair-\nregions",
    "Subtype\nweight",
    "Matched\nasthma PP4",
    "Selected\nLAVA",
    "IBDverse\nsupport",
    "Broad CRS\nUKB",
]
ax_c.set_xlim(-0.5, len(integrated_columns) - 0.5)
ax_c.set_ylim(len(evidence) - 0.5, -0.5)
ax_c.set_xticks(np.arange(len(integrated_columns)))
ax_c.set_xticklabels(integrated_columns)
ax_c.set_yticks(np.arange(len(row_labels)))
ax_c.set_yticklabels(row_labels)
ax_c.tick_params(axis="both", length=0)
for spine in ax_c.spines.values():
    spine.set_visible(False)
add_panel_label(ax_c, "C")
ax_c.set_title(
    "Integrated candidate evidence",
    loc="left",
    fontsize=10.5,
    fontweight="bold",
    color=COLORS["ink"],
    pad=8,
)

for i, row in evidence.reset_index(drop=True).iterrows():
    gene = row["gene"]
    asthma_strong = "STRONG" in str(
        row["matched_sinonasal_asthma_classification"]
    )
    dge_count = int(row["ibdverse_dge_q_all_lt_0_05"])
    eqtl_count = int(row["ibdverse_sceqtl_strong_rows"])
    if eqtl_count:
        ibdverse_text = f"eGene\n{eqtl_count} rows"
    elif dge_count:
        ibdverse_text = f"DGE\n{dge_count} rows"
    else:
        ibdverse_text = "none"
    lava_rows = lava_candidate[
        lava_candidate["candidate_interval_ids"]
        .fillna("")
        .astype(str)
        .str.split(";")
        .map(lambda values: row["interval_id"] in values)
    ]
    lava_attempted = int(
        (
            lava_rows["bivar_attempted"]
            .astype(str)
            .str.lower()
            .eq("true")
            & lava_rows["process_status"].eq("processed")
        ).sum()
    )
    lava_tested_rows = lava_rows.loc[
        lava_rows["q_bh_candidate_targeted_family"].notna()
    ].copy()
    lava_significant = int(
        lava_tested_rows["q_bh_candidate_targeted_family"].lt(0.05).sum()
    )
    sensitivity_rows = lava_sensitivity.merge(
        lava_tested_rows[["pair_id", "locus"]].drop_duplicates(),
        on=["pair_id", "locus"],
        how="inner",
    )
    conditional_significant = int(
        sensitivity_rows[
            "significant_asthma_conditioned_within_family"
        ]
        .astype(str)
        .str.lower()
        .eq("true")
        .sum()
    )
    conditional_estimable = int(
        (
            sensitivity_rows["conditional_status"].eq("completed")
            & sensitivity_rows["asthma_conditioned_pcor"].notna()
            & sensitivity_rows["asthma_conditioned_p"].notna()
        ).sum()
    )
    if lava_attempted:
        best_target_q = lava_tested_rows[
            "q_bh_candidate_targeted_family"
        ].min()
        lava_text = (
            f"{lava_significant}/{lava_attempted}; q={best_target_q:.3g}\n"
            f"cond {conditional_significant}/{conditional_estimable}"
        )
    else:
        lava_text = f"0/{len(lava_rows)} eligible"
    cell_specs = [
        (
            str(int(row["n_supporting_pair_regions"])),
            count_cmap(count_norm(float(row["n_supporting_pair_regions"]))),
            "white" if int(row["n_supporting_pair_regions"]) >= 2 else COLORS["ink"],
        ),
        (subtype_labels[gene], "#FEE8C8", COLORS["ink"]),
        (
            f"{row['matched_sinonasal_asthma_pp4']:.3f}\n"
            + ("compatible" if asthma_strong else "not conditioned"),
            "#FCAE91" if asthma_strong else "#F7F7F7",
            COLORS["ink"],
        ),
        (
            lava_text,
            "#D8C7E8" if lava_significant else (
                "#E7E1EF" if lava_attempted else "#F7F7F7"
            ),
            COLORS["ink"],
        ),
        (ibdverse_text, "#D9F0D3", COLORS["ink"]),
        (
            f"{int(row['n_strong_broad_crs_ukb'])}/3",
            "#ECECEC",
            COLORS["ink"],
        ),
    ]
    for j, (label, fill, text_color) in enumerate(cell_specs):
        ax_c.add_patch(
            Rectangle(
                (j - 0.48, i - 0.47),
                0.96,
                0.94,
                facecolor=fill,
                edgecolor="white",
                linewidth=1.0,
            )
        )
        ax_c.text(
            j,
            i,
            label,
            ha="center",
            va="center",
            fontsize=7.0 if j == 3 else 7.5,
            fontweight="bold" if j in {0, 2, 3} else "normal",
            color=text_color,
            linespacing=1.15,
        )

attenuation = pd.read_csv(
    PROJECT_ROOT / "tables" / "Table_5_asthma_conditioning_contrast.tsv",
    sep="\t",
)
attenuation["abs_rho_change_pct_vs_primary"] = pd.to_numeric(
    attenuation["abs_rho_change_pct_vs_primary"], errors="raise"
)
attenuation["conditional_fdr_retained"] = (
    attenuation["conditional_fdr_retained"]
    .astype(str)
    .str.lower()
    .eq("true")
)
attenuation_y = np.arange(len(attenuation))[::-1]
attenuation_colors = [
    COLORS["purple"]
    if family == "Candidate-targeted"
    else COLORS["blue"]
    for family in attenuation["evidence_family"]
]
for index, row in attenuation.iterrows():
    y_value = attenuation_y[index]
    if index % 2 == 0:
        ax_d.axhspan(
            y_value - 0.42,
            y_value + 0.42,
            color="#F5F8FA",
            zorder=0,
        )
    value = float(row["abs_rho_change_pct_vs_primary"])
    color = attenuation_colors[index]
    ax_d.hlines(
        y_value,
        min(0, value),
        max(0, value),
        color=color,
        linewidth=2.3,
        zorder=2,
    )
    ax_d.scatter(
        value,
        y_value,
        s=62,
        facecolor=color if bool(row["conditional_fdr_retained"]) else "white",
        edgecolor=color,
        linewidth=1.5,
        zorder=3,
    )
    ax_d.text(
        value + (3.0 if value >= 0 else -3.0),
        y_value,
        f"{value:+.1f}%",
        ha="left" if value >= 0 else "right",
        va="center",
        fontsize=7.5,
        fontweight="bold",
        color=color,
    )
ax_d.axvline(0, color=COLORS["ink"], linewidth=0.9)
ax_d.axvline(-50, color="#AAB7C1", linewidth=0.7, linestyle=(0, (3, 2)))
ax_d.set_xlim(-105, 27)
ax_d.set_ylim(-0.65, len(attenuation) - 0.35)
ax_d.set_yticks(attenuation_y)
ax_d.set_yticklabels(
    [
        f"{row.phenotype_pair}\n"
        + ("SMAD3 candidate" if "SMAD3" in row.region else "chr10 discovery")
        for row in attenuation.itertuples()
    ]
)
ax_d.set_xlabel("Change in absolute local correlation after asthma conditioning")
ax_d.grid(axis="x", color="#DCE3E8", linewidth=0.6, zorder=0)
add_panel_label(ax_d, "D")
ax_d.set_title(
    "Asthma-conditioned attenuation",
    loc="left",
    fontsize=10.5,
    fontweight="bold",
    color=COLORS["ink"],
    pad=8,
)
not_retained = ax_d.scatter(
    [], [],
    s=42,
    facecolor="white",
    edgecolor=COLORS["purple"],
    linewidth=1.2,
    label="conditional FDR not retained",
)
retained = ax_d.scatter(
    [], [],
    s=42,
    facecolor=COLORS["blue"],
    edgecolor=COLORS["blue"],
    linewidth=1.2,
    label="conditional FDR retained",
)
ax_d.legend(
    handles=[not_retained, retained],
    frameon=False,
    loc="lower right",
    fontsize=7,
    borderaxespad=0.2,
)

save_figure(
    fig,
    FIGURES,
    "Figure_3_subtype_and_atopy_locus_context",
    {
        "A": [ax_a, cbar.ax],
        "B": [ax_b, atopy_cbar.ax],
        "C": [ax_c],
        "D": [ax_d],
    },
)


# Figure 4 -------------------------------------------------------------------
credible = read_tsv("approximate_shared_credible_sets.tsv")
representatives = [
    ("BACH2", "IBD__CRSWNP_META", 6, "IBD", "CRSwNP"),
    ("SH2B3", "UC__CRS_FINNGEN", 12, "UC", "broad CRS"),
    ("SMAD3", "IBD__CRSWNP_META", 15, "IBD", "CRSwNP"),
    ("ZFP90", "UC__CRSWNP_META", 16, "UC", "CRSwNP"),
]
fig, axes = plt.subplots(2, 2, figsize=(14.6, 8.5))
shared_axes: list[plt.Axes] = []
evidence_by_gene = evidence.set_index("gene")
for panel_index, (gene, pair_id, chrom, trait1, trait2) in enumerate(
    representatives
):
    ax = axes.flat[panel_index]
    subset = credible[
        credible["pair_id"].eq(pair_id) & credible["chrom"].eq(chrom)
    ].sort_values("bp")
    x = subset["bp"].to_numpy(dtype=float) / 1e6
    p1 = -np.log10(np.clip(subset["p_trait1"].to_numpy(dtype=float), 1e-300, 1))
    p2 = -np.log10(np.clip(subset["p_trait2"].to_numpy(dtype=float), 1e-300, 1))
    ax.scatter(
        x,
        p1,
        s=17,
        color=COLORS["blue"],
        alpha=0.78,
        label=trait1,
        edgecolors="none",
        marker="o",
    )
    ax.scatter(
        x,
        p2,
        s=18,
        color=COLORS["orange"],
        alpha=0.78,
        label=trait2,
        edgecolors="none",
        marker="^",
    )
    ax.axhline(
        -math.log10(5e-8),
        color="#73818C",
        linestyle=(0, (2, 2)),
        linewidth=0.9,
    )
    ax.set_xlabel(f"Chromosome {chrom} position (Mb)")
    ax.set_ylabel("-log10(P)")
    ax.grid(axis="y", color="#DCE3E8", linewidth=0.55)
    shared_ax = ax.twinx()
    shared_axes.append(shared_ax)
    shared_ax.vlines(
        x,
        0,
        subset["shared_abf_posterior"],
        color=COLORS["green"],
        linewidth=1.2,
        alpha=0.70,
        label="shared ABF posterior",
    )
    shared_ax.scatter(
        x,
        subset["shared_abf_posterior"],
        color=COLORS["green"],
        s=24,
        alpha=0.9,
        zorder=3,
    )
    shared_ax.set_ylim(0, 1.05)
    shared_ax.set_ylabel("Shared posterior", color=COLORS["green"])
    shared_ax.tick_params(axis="y", colors=COLORS["green"])
    top = subset.sort_values("shared_abf_posterior", ascending=False).iloc[0]
    ax.axvline(
        top["bp"] / 1e6,
        color=COLORS["ink"],
        linewidth=0.9,
        alpha=0.85,
    )
    cs_size = int(subset["in_shared_cs95"].astype(str).str.lower().eq("true").sum())
    cs_subset = subset[
        subset["in_shared_cs95"].astype(str).str.lower().eq("true")
    ]
    if not cs_subset.empty:
        cs_min = float(cs_subset["bp"].min()) / 1e6
        cs_max = float(cs_subset["bp"].max()) / 1e6
        if cs_min == cs_max:
            panel_span = max(float(x.max() - x.min()) * 0.006, 0.0005)
            cs_min -= panel_span
            cs_max += panel_span
        ax.axvspan(
            cs_min,
            cs_max,
            color=COLORS["green_light"],
            alpha=0.45,
            zorder=0,
        )
    pp4 = float(evidence_by_gene.loc[gene, "maximum_core_PP4"])
    ax.text(
        -0.02,
        1.03,
        f"{chr(65 + panel_index)}  {gene}",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=11,
        fontweight="bold",
        color=COLORS["ink"],
    )
    ax.text(
        0.99,
        0.98,
        f"{trait1}–{trait2}\nPP4={pp4:.3f} · CS95 n={cs_size}\n"
        f"lead {top['snp']}",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=7.4,
        color=COLORS["ink"],
        linespacing=1.25,
        bbox={
            "facecolor": "white",
            "edgecolor": "#D6DEE3",
            "linewidth": 0.6,
            "boxstyle": "round,pad=0.28",
            "alpha": 0.92,
        },
    )
    if panel_index == 0:
        handles1, labels1 = ax.get_legend_handles_labels()
        handles2, labels2 = shared_ax.get_legend_handles_labels()
        ax.legend(
            handles1 + handles2,
            labels1 + labels2,
            frameon=False,
            loc="upper left",
            fontsize=7.5,
            ncol=1,
            borderaxespad=0.25,
        )
fig.subplots_adjust(
    top=0.95,
    bottom=0.10,
    left=0.075,
    right=0.935,
    hspace=0.38,
    wspace=0.31,
)
save_figure(
    fig,
    FIGURES,
    "Figure_4_representative_local_intervals",
    {
        chr(65 + index): [axes.flat[index], shared_axes[index]]
        for index in range(4)
    },
)


# Figure 5 -------------------------------------------------------------------
dge = read_tsv("ibdverse_candidate_dge.tsv")
dge_sig = dge[
    dge["cohort"].eq("Full")
    & (pd.to_numeric(dge["qvalue_bh_allcelltypes"], errors="coerce") < 0.05)
].copy()
dge_sig = (
    dge_sig.sort_values("pvalue")
    .groupby(["gene_symbol", "contrast"], group_keys=False)
    .head(4)
)
dge_sig["row_label"] = (
    dge_sig["gene_symbol"]
    + " | "
    + dge_sig["contrast"].str.replace("_vs_", " vs ", regex=False)
    + " | "
    + dge_sig["cell_label"].str.replace("_", " ", regex=False)
)
dge_sig = dge_sig.sort_values(["gene_symbol", "contrast", "pvalue"]).reset_index(
    drop=True
)

sceqtl = read_tsv("ibdverse_candidate_sceqtl_coloc.tsv")
sceqtl_support = sceqtl[
    sceqtl["orthogonal_frozen_interval_support"]
    .astype(str)
    .str.lower()
    .eq("true")
]
genes = ["BACH2", "SH2B3", "SMAD3", "ZFP90"]
sceqtl_plot = pd.DataFrame(
    {
        "gene": genes,
        "max_pp4": [
            sceqtl_support.loc[
                sceqtl_support["gene_symbol"].eq(gene), "PP.H4.abf"
            ].max()
            for gene in genes
        ],
        "n_rows": [
            int(sceqtl_support["gene_symbol"].eq(gene).sum()) for gene in genes
        ],
    }
).fillna(0)

nasal_frames = []
nasal_test_counts: list[str] = []
for compartment in ("epithelial", "immune"):
    pb_path = RESULTS / f"nasal_{compartment}_candidate_pseudobulk.tsv"
    test_path = RESULTS / f"nasal_{compartment}_candidate_pseudobulk_tests.tsv"
    if pb_path.exists() and pb_path.stat().st_size:
        frame = pd.read_csv(pb_path, sep="\t")
        frame["compartment"] = compartment
        nasal_frames.append(frame)
    if test_path.exists() and test_path.stat().st_size:
        tests = pd.read_csv(test_path, sep="\t")
        q = pd.to_numeric(
            tests["q_value_bh_all_candidate_tests"], errors="coerce"
        )
        nasal_test_counts.append(
            f"{compartment}: {int((q < 0.05).sum())}/{int(q.notna().sum())}"
        )

fig = plt.figure(figsize=(15.8, 11.0))
grid = fig.add_gridspec(
    2,
    2,
    height_ratios=[0.95, 1.25],
    width_ratios=[1.7, 0.9],
    hspace=0.38,
    wspace=0.32,
)
ax_a = fig.add_subplot(grid[0, 0])
ax_b = fig.add_subplot(grid[0, 1])
ax_c = fig.add_subplot(grid[1, :])

if len(dge_sig):
    y = np.arange(len(dge_sig))[::-1]
    color_norm = TwoSlopeNorm(
        vmin=min(-0.8, dge_sig["log2fc"].min()),
        vcenter=0,
        vmax=max(0.3, dge_sig["log2fc"].max()),
    )
    sizes = 38 + 22 * np.clip(
        -np.log10(dge_sig["qvalue_bh_allcelltypes"].astype(float)), 0, 8
    )
    scatter = ax_a.scatter(
        dge_sig["log2fc"],
        y,
        s=sizes,
        c=dge_sig["log2fc"],
        cmap="RdBu_r",
        norm=color_norm,
        edgecolors="white",
        linewidths=0.5,
    )
    ax_a.axvline(0, color="#6B7780", linestyle="--", linewidth=1)
    ax_a.set_yticks(y)
    ax_a.set_yticklabels([wrap(value, 42) for value in dge_sig["row_label"]])
    ax_a.set_xlabel("IBDverse log2 fold change")
    ax_a.grid(axis="x", color="#ECECEC", linewidth=0.6)
    dge_cbar = fig.colorbar(
        scatter, ax=ax_a, fraction=0.04, pad=0.02, label="log2FC"
    )
    force_vector_colorbar(dge_cbar)
add_panel_label(ax_a, "A")

x = np.arange(len(sceqtl_plot))
ax_b.bar(
    x,
    sceqtl_plot["max_pp4"],
    color=[
        COLORS["gray_light"],
        COLORS["gray_light"],
        COLORS["gray_light"],
        COLORS["green"],
    ],
    edgecolor=COLORS["ink"],
    linewidth=0.7,
)
ax_b.axhline(0.8, color=COLORS["red"], linestyle=":", linewidth=1.2)
for index, row in sceqtl_plot.iterrows():
    ax_b.text(
        index,
        row["max_pp4"] + 0.035,
        f"n={int(row['n_rows'])}",
        ha="center",
        va="bottom",
        fontsize=8,
    )
ax_b.set_xticks(x)
ax_b.set_xticklabels(sceqtl_plot["gene"])
ax_b.set_ylim(0, 1.08)
ax_b.set_ylabel("Maximum IBDverse PP4")
add_panel_label(ax_b, "B")

if nasal_frames:
    nasal = pd.concat(nasal_frames, ignore_index=True)
    nasal_summary = (
        nasal.groupby(["compartment", "celltype", "gene"], as_index=False)
        .agg(raw_median_log2_cpm=("log2_cpm", "median"))
    )
    selected_rows: list[tuple[str, str]] = []
    for compartment in nasal_summary["compartment"].unique():
        part = nasal_summary[nasal_summary["compartment"].eq(compartment)]
        for gene in genes:
            gene_part = part[part["gene"].eq(gene)]
            if len(gene_part):
                top = gene_part.nlargest(1, "raw_median_log2_cpm").iloc[0]
                selected_rows.append((compartment, top["celltype"]))
    selected_rows = list(dict.fromkeys(selected_rows))
    nasal_summary["row"] = (
        nasal_summary["compartment"].str.slice(0, 1).str.upper()
        + " | "
        + nasal_summary["celltype"]
    )
    selected_labels = [f"{c[0][0].upper()} | {c[1]}" for c in selected_rows]
    pivot = nasal_summary.pivot(
        index="row", columns="gene", values="raw_median_log2_cpm"
    ).reindex(index=selected_labels, columns=genes)
    z_values = pivot.copy()
    for gene in genes:
        values = pivot[gene]
        sd = values.std(ddof=0)
        z_values[gene] = (
            (values - values.mean()) / sd if sd and not np.isnan(sd) else 0
        )
    heat_values = z_values.to_numpy(dtype=float)
    heat = ax_c.pcolormesh(
        np.arange(heat_values.shape[1] + 1) - 0.5,
        np.arange(heat_values.shape[0] + 1) - 0.5,
        heat_values,
        cmap="PuBuGn",
        vmin=-1.8,
        vmax=1.8,
        shading="flat",
    )
    ax_c.set_xticks(np.arange(len(genes)))
    ax_c.set_xticklabels(genes)
    ax_c.set_yticks(np.arange(len(pivot.index)))
    ax_c.set_yticklabels(
        [
            value.replace("E |", "EPITHELIAL |").replace("I |", "IMMUNE |")
            for value in pivot.index
        ]
    )
    ax_c.set_ylim(heat_values.shape[0] - 0.5, -0.5)
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            value = pivot.iloc[i, j]
            if not np.isnan(value):
                ax_c.text(
                    j,
                    i,
                    f"{value:.1f}",
                    ha="center",
                    va="center",
                    fontsize=8,
                    color=(
                        "white"
                        if abs(float(z_values.iloc[i, j])) > 1.15
                        else COLORS["ink"]
                    ),
                )
    nasal_cbar = fig.colorbar(
        heat,
        ax=ax_c,
        fraction=0.025,
        pad=0.02,
        label="Within-gene localization z-score",
    )
    force_vector_colorbar(nasal_cbar)
add_panel_label(ax_c, "C")
ax_c.set_xlabel("")
fig.subplots_adjust(top=0.95, bottom=0.07)
save_figure(fig, FIGURES, "Figure_5_orthogonal_cellular_evidence")


# Supplementary Figure 1 ------------------------------------------------------
h2 = read_tsv("ldsc_h2_results.tsv")
h2 = h2[h2["mode"].eq("n_eff_primary")].copy()
h2_label_map = {
    "IBD_GCST004131": "IBD | IIBDGC",
    "CD_GCST004132": "CD | IIBDGC",
    "UC_GCST004133": "UC | IIBDGC",
    "CRS_FINNGEN_R12_J10_CHRONSINUSITIS": "Broad CRS | FinnGen R12",
    "CRSWNP_META_GCST90652531": "CRSwNP | FinnGen+UKB meta",
    "CRSWNP_FINNGEN_R12_J10_NASALPOLYP": "Nasal-polyp proxy | FinnGen R12",
    "CRSSNP_META_GCST90652532": "CRSsNP | FinnGen+UKB meta",
    "CRS_UKB_GCST90018823": "Broad CRS | UKB",
    "ASTHMA_META_GCST90652530": "Asthma | FinnGen+UKB meta",
}
h2_labels = [
    h2_label_map.get(row.dataset_id, row.phenotype) for row in h2.itertuples()
]
y = np.arange(len(h2))[::-1]
fig, ax = plt.subplots(figsize=(9.2, 6.0))
for index, row in h2.reset_index(drop=True).iterrows():
    if index % 2 == 0:
        ax.axhspan(
            y[index] - 0.43,
            y[index] + 0.43,
            color="#F5F8FA",
            zorder=0,
        )
    reliable = bool(row["h2_z_ge_4"])
    color = COLORS["blue"] if reliable else COLORS["gray"]
    ax.errorbar(
        row["h2_observed"],
        y[index],
        xerr=1.96 * row["h2_se"],
        fmt="o",
        color=color,
        markerfacecolor=color if reliable else "white",
        markeredgecolor=color,
        capsize=2.5,
    )
    ax.text(
        row["h2_observed"] + 1.96 * row["h2_se"] + 0.025,
        y[index],
        f"Z={row['h2_z']:.2f}",
        va="center",
        fontsize=8,
        color=color,
    )
ax.axvline(0, color="#6B7780", linestyle=(0, (3, 2)), linewidth=0.9)
ax.set_yticks(y)
ax.set_yticklabels(h2_labels)
ax.set_xlim(-0.03, 0.70)
ax.set_xlabel("Observed-scale SNP heritability (effective-N LDSC), 95% CI")
ax.grid(axis="x", color="#DCE3E8", linewidth=0.6)
reliable_handle = ax.scatter(
    [], [],
    s=36,
    color=COLORS["blue"],
    label="h² Z ≥ 4",
)
exploratory_handle = ax.scatter(
    [], [],
    s=36,
    facecolor="white",
    edgecolor=COLORS["gray"],
    linewidth=1.2,
    label="h² Z < 4 (exploratory)",
)
ax.legend(
    handles=[reliable_handle, exploratory_handle],
    frameon=False,
    loc="lower right",
    fontsize=7.5,
)
fig.subplots_adjust(left=0.29, right=0.95, bottom=0.11, top=0.96)
save_figure(
    fig,
    SUPPLEMENT,
    "Figure_S1_heritability_audit",
    {"A": [ax]},
)


# Supplementary Figure 2 ------------------------------------------------------
prior = read_tsv("local_coloc_prior_sensitivity.tsv")
r_valid = read_tsv("coloc_r_validation.tsv")
strict_ids = r_valid[["pair_id", "region_id"]].drop_duplicates()
strict_prior = prior.merge(strict_ids, on=["pair_id", "region_id"], how="inner")
strict_prior["grid"] = strict_prior.apply(
    lambda row: f"p12={row['p12']:.0e}\nW={row['prior_variance_W']:.2f}",
    axis=1,
)
grid_order = [
    f"p12={p12:.0e}\nW={w:.2f}"
    for p12 in [1e-6, 1e-5, 5e-5]
    for w in [0.02, 0.04, 0.08]
]
strict_prior["row"] = (
    strict_prior["pair_id"].map(label_map)
    + " | "
    + strict_prior["region_id"].str.extract(r"chr(\d+)_", expand=False).map(
        {"6": "BACH2", "12": "SH2B3", "15": "SMAD3", "16": "ZFP90"}
    )
)
pivot = strict_prior.pivot(
    index="row", columns="grid", values="PP.H4.abf"
).reindex(columns=grid_order)
fig, ax = plt.subplots(figsize=(11.8, 5.8))
heat_values = pivot.to_numpy()
heat = ax.pcolormesh(
    np.arange(heat_values.shape[1] + 1) - 0.5,
    np.arange(heat_values.shape[0] + 1) - 0.5,
    heat_values,
    cmap="YlGn",
    vmin=0.8,
    vmax=1,
    shading="flat",
    edgecolors="white",
    linewidth=0.8,
)
ax.set_xticks(np.arange(len(grid_order)))
ax.set_xticklabels(
    [f"W={w:.2f}" for _ in (1e-6, 1e-5, 5e-5) for w in (0.02, 0.04, 0.08)]
)
ax.set_yticks(np.arange(len(pivot.index)))
ax.set_yticklabels(pivot.index)
ax.set_ylim(heat_values.shape[0] - 0.5, -0.5)
for i in range(pivot.shape[0]):
    for j in range(pivot.shape[1]):
        ax.text(
            j,
            i,
            f"{pivot.iloc[i, j]:.3f}",
            ha="center",
            va="center",
            fontsize=7.5,
            color="white" if pivot.iloc[i, j] >= 0.965 else COLORS["ink"],
            fontweight="semibold",
        )
for split in (2.5, 5.5):
    ax.axvline(split, color="white", linewidth=2.2)
for center, p12 in zip((1, 4, 7), (1e-6, 1e-5, 5e-5)):
    ax.text(
        center,
        1.025,
        f"p12={p12:.0e}",
        transform=ax.get_xaxis_transform(),
        ha="center",
        va="bottom",
        fontsize=8,
        fontweight="bold",
        color=COLORS["ink"],
    )
prior_cbar = fig.colorbar(
    heat, ax=ax, fraction=0.025, pad=0.02, label="PP4"
)
force_vector_colorbar(prior_cbar)
fig.subplots_adjust(left=0.25, right=0.93, bottom=0.15, top=0.90)
save_figure(
    fig,
    SUPPLEMENT,
    "Figure_S2_coloc_prior_robustness",
    {"A": [ax, prior_cbar.ax]},
)

print(f"WROTE figures under {FIGURES}")
