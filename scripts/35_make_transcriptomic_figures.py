#!/usr/bin/env python3
"""Create editable transcriptomic Figure 6 and Human Genomics graphical abstract."""

from __future__ import annotations

import math
import textwrap
from pathlib import Path
from typing import Callable

import matplotlib as mpl

mpl.rcParams["svg.fonttype"] = "none"
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["text.usetex"] = False

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.path import Path as MplPath
from matplotlib.patches import (
    Circle,
    FancyArrowPatch,
    FancyBboxPatch,
    PathPatch,
    Rectangle,
)
import numpy as np
import pandas as pd
from lxml import etree


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive root")

SOURCE = ROOT / "tables" / "figure_sources"
FIGURES = ROOT / "figures"
PANEL_DIR = FIGURES / "panels" / "Figure_6"
GA_DIR = FIGURES / "graphical_abstract"
GA_PANEL_DIR = GA_DIR / "panels"
for directory in (PANEL_DIR, GA_DIR, GA_PANEL_DIR):
    directory.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 8,
        "axes.unicode_minus": True,
    }
)

INK = "#243447"
MUTED = "#5D6B78"
LIGHT = "#E9EEF2"
BLUE = "#2C7FB8"
BLUE_LIGHT = "#DCEEF7"
ORANGE = "#D95F0E"
ORANGE_LIGHT = "#FDE0C5"
PURPLE = "#756BB1"
PURPLE_LIGHT = "#E9E4F4"
GREEN = "#238B45"
GREEN_LIGHT = "#DDF1E3"
RED = "#B2182B"
WHITE = "#FFFFFF"
GRID = "#D5DCE2"

SVG_NS = "http://www.w3.org/2000/svg"
NSMAP = {"svg": SVG_NS}


def read_source(name: str) -> pd.DataFrame:
    path = SOURCE / name
    if not path.is_file():
        raise FileNotFoundError(path)
    return pd.read_csv(path, sep="\t")


panel_a_data = read_source("Figure_6A_epithelial_up_same_site.tsv")
panel_b_data = read_source("Figure_6B_active_signature_pass_counts.tsv")
panel_c_data = read_source("Figure_6C_SH2B3_bulk_tests.tsv")
panel_d_data = read_source("Figure_6D_recurrent_epithelial_leading_edge.tsv")


def gid(panel: str, category: str, name: str) -> str:
    safe = (
        str(name)
        .replace(" ", "_")
        .replace("/", "_")
        .replace("|", "_")
        .replace(":", "_")
        .replace(";", "_")
    )
    return f"sem__{panel}__{category}__{safe}"


def setup_axis(fig: plt.Figure, rect: list[float]) -> plt.Axes:
    ax = fig.add_axes(rect)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_axis_off()
    ax.patch.set_visible(False)
    return ax


def add_text(
    ax: plt.Axes,
    panel: str,
    category: str,
    name: str,
    x: float,
    y: float,
    text: str,
    **kwargs,
) -> plt.Text:
    artist = ax.text(x, y, text, clip_on=False, **kwargs)
    artist.set_gid(gid(panel, category, name))
    return artist


def add_line(
    ax: plt.Axes,
    panel: str,
    category: str,
    name: str,
    x: list[float],
    y: list[float],
    **kwargs,
) -> Line2D:
    artist = Line2D(x, y, clip_on=False, **kwargs)
    artist.set_gid(gid(panel, category, name))
    ax.add_line(artist)
    return artist


def add_rect(
    ax: plt.Axes,
    panel: str,
    category: str,
    name: str,
    xy: tuple[float, float],
    width: float,
    height: float,
    **kwargs,
) -> Rectangle:
    artist = Rectangle(xy, width, height, clip_on=False, **kwargs)
    artist.set_gid(gid(panel, category, name))
    ax.add_patch(artist)
    return artist


def add_circle(
    ax: plt.Axes,
    panel: str,
    category: str,
    name: str,
    xy: tuple[float, float],
    radius: float,
    **kwargs,
) -> Circle:
    artist = Circle(xy, radius, clip_on=False, **kwargs)
    artist.set_gid(gid(panel, category, name))
    ax.add_patch(artist)
    return artist


def add_path(
    ax: plt.Axes,
    panel: str,
    category: str,
    name: str,
    vertices: list[tuple[float, float]],
    codes: list[int],
    **kwargs,
) -> PathPatch:
    artist = PathPatch(
        MplPath(vertices, codes),
        clip_on=False,
        **kwargs,
    )
    artist.set_gid(gid(panel, category, name))
    ax.add_patch(artist)
    return artist


def add_round_box(
    ax: plt.Axes,
    panel: str,
    category: str,
    name: str,
    xy: tuple[float, float],
    width: float,
    height: float,
    **kwargs,
) -> FancyBboxPatch:
    artist = FancyBboxPatch(
        xy,
        width,
        height,
        boxstyle="round,pad=0.008,rounding_size=0.018",
        clip_on=False,
        **kwargs,
    )
    artist.set_gid(gid(panel, category, name))
    ax.add_patch(artist)
    return artist


def add_arrow(
    ax: plt.Axes,
    panel: str,
    category: str,
    name: str,
    start: tuple[float, float],
    end: tuple[float, float],
    **kwargs,
) -> FancyArrowPatch:
    artist = FancyArrowPatch(
        start,
        end,
        clip_on=False,
        arrowstyle="-|>",
        mutation_scale=10,
        **kwargs,
    )
    artist.set_gid(gid(panel, category, name))
    ax.add_patch(artist)
    return artist


def panel_header(
    ax: plt.Axes,
    panel: str,
    title: str,
    subtitle: str | None = None,
) -> None:
    add_text(
        ax,
        panel,
        "annotations",
        "panel_tag",
        0.0,
        1.0,
        panel,
        ha="left",
        va="top",
        fontsize=13,
        fontweight="bold",
        color=INK,
    )
    add_text(
        ax,
        panel,
        "labels",
        "title",
        0.055,
        1.0,
        title,
        ha="left",
        va="top",
        fontsize=10.5,
        fontweight="bold",
        color=INK,
    )
    if subtitle:
        add_text(
            ax,
            panel,
            "labels",
            "subtitle",
            0.055,
            0.952,
            subtitle,
            ha="left",
            va="top",
            fontsize=7.2,
            color=MUTED,
        )


def compact_contrast(value: str) -> str:
    mapping = {
        "CRSsNP_Eth_vs_Control": "CRSsNP ethmoid vs control",
        "CRSwNP_Eth_vs_Control": "CRSwNP ethmoid vs control",
        "CRSwNP_Eth_vs_CRSsNP_Eth": "CRSwNP vs CRSsNP ethmoid",
        "CRSsNP_UT_vs_Control_UT": "CRSsNP UT vs control UT",
        "CRSwNP_UT_vs_Control_UT": "CRSwNP UT vs control UT",
        "CRSwNP_UT_vs_CRSsNP_UT": "CRSwNP vs CRSsNP UT",
        "CRSwNP_IT_vs_Control_IT": "CRSwNP IT vs control IT",
        "CRSwNP_NP_vs_Control_IT": "CRSwNP polyp vs control IT",
        "CRSwNP_NP_vs_CRSwNP_IT": "CRSwNP polyp vs CRSwNP IT",
        "CRSwNP_NP_all_vs_Control_UT": "CRSwNP polyp vs control UT",
        "CRSwNP_polyp_vs_CRSwNP_UT_paired": "Paired polyp vs CRSwNP UT",
        "CRSwNP_polyp_vs_Control_UT": "CRSwNP polyp vs control UT",
    }
    return mapping.get(str(value), str(value).replace("_", " "))


def draw_panel_a(ax: plt.Axes, panel: str = "A") -> None:
    panel_header(
        ax,
        panel,
        "Active-CD epithelial-up signature across matched nasal comparisons",
        "All available same-site tests are shown; positive NES is direction-concordant",
    )
    data = panel_a_data.copy()
    order_key = {
        "CRSsNP_Eth_vs_Control": 0,
        "CRSsNP_UT_vs_Control_UT": 1,
        "CRSwNP_Eth_vs_Control": 2,
        "CRSwNP_UT_vs_Control_UT": 3,
        "CRSwNP_IT_vs_Control_IT": 4,
        "CRSwNP_Eth_vs_CRSsNP_Eth": 5,
        "CRSwNP_UT_vs_CRSsNP_UT": 6,
    }
    data["_order"] = data["contrast"].map(order_key).fillna(99)
    data = data.sort_values(
        ["_order", "modality", "NES"],
        ascending=[True, True, False],
    ).reset_index(drop=True)

    left, right = 0.45, 0.96
    bottom, top = 0.09, 0.89
    x_min, x_max = -3.0, 3.0

    def xmap(value: float) -> float:
        return left + (value - x_min) / (x_max - x_min) * (right - left)

    n = len(data)
    y_values = np.linspace(top, bottom, n)
    for tick in (-3, -2, -1, 0, 1, 2, 3):
        x = xmap(tick)
        add_line(
            ax,
            panel,
            "axis",
            f"x_grid_{tick}",
            [x, x],
            [bottom - 0.01, top + 0.01],
            color=INK if tick == 0 else GRID,
            linewidth=1.0 if tick == 0 else 0.5,
        )
        add_text(
            ax,
            panel,
            "labels",
            f"x_tick_{tick}",
            x,
            0.045,
            str(tick),
            ha="center",
            va="top",
            fontsize=6.7,
            color=MUTED,
        )
    add_text(
        ax,
        panel,
        "labels",
        "x_axis_label",
        (left + right) / 2,
        0.002,
        "Normalized enrichment score (NES)",
        ha="center",
        va="bottom",
        fontsize=7.2,
        color=INK,
    )

    contrast_colors = {
        "CRSsNP_Eth_vs_Control": BLUE,
        "CRSsNP_UT_vs_Control_UT": BLUE,
        "CRSwNP_Eth_vs_Control": ORANGE,
        "CRSwNP_UT_vs_Control_UT": ORANGE,
        "CRSwNP_IT_vs_Control_IT": ORANGE,
        "CRSwNP_Eth_vs_CRSsNP_Eth": PURPLE,
        "CRSwNP_UT_vs_CRSsNP_UT": PURPLE,
    }
    previous_order = None
    for index, row in data.iterrows():
        y = float(y_values[index])
        current_order = row["_order"]
        if (
            previous_order is not None
            and current_order != previous_order
        ):
            sep_y = (y + float(y_values[index - 1])) / 2
            add_line(
                ax,
                panel,
                "axis",
                f"group_separator_{index}",
                [0.01, right],
                [sep_y, sep_y],
                color=LIGHT,
                linewidth=0.7,
            )
        previous_order = current_order

        is_bulk = row["modality"] == "nasal_bulk"
        source = (
            str(row["dataset"])
            if is_bulk
            else str(row["celltype"])
        )
        label = f"{source} | {compact_contrast(row['contrast'])}"
        add_text(
            ax,
            panel,
            "labels",
            f"row_label_{index}",
            0.01,
            y,
            label,
            ha="left",
            va="center",
            fontsize=5.9,
            color=INK,
        )
        color = contrast_colors.get(row["contrast"], MUTED)
        passed = bool(row["primary_signature_pass"])
        if is_bulk:
            size = 0.019
            add_rect(
                ax,
                panel,
                "data",
                f"bulk_point_{index}",
                (xmap(float(row["NES"])) - size / 2, y - size / 2),
                size,
                size,
                facecolor=color if passed else WHITE,
                edgecolor=color,
                linewidth=1.1,
            )
        else:
            add_circle(
                ax,
                panel,
                "data",
                f"cell_point_{index}",
                (xmap(float(row["NES"])), y),
                0.0095,
                facecolor=color if passed else WHITE,
                edgecolor=color,
                linewidth=1.0,
            )
        if (
            not passed
            and
            float(row["q_value_bh_analysis_family"]) < 0.05
            and not bool(row["direction_concordant"])
        ):
            add_text(
                ax,
                panel,
                "annotations",
                f"opposite_marker_{index}",
                min(xmap(float(row["NES"])) + 0.016, 0.985),
                y,
                "†",
                ha="left",
                va="center",
                fontsize=6.8,
                color=PURPLE,
                fontweight="bold",
            )

    legend_y = 0.925
    add_circle(
        ax,
        panel,
        "legend",
        "legend_filled",
        (0.55, legend_y),
        0.008,
        facecolor=BLUE,
        edgecolor=BLUE,
    )
    add_text(
        ax,
        panel,
        "legend",
        "legend_filled_text",
        0.565,
        legend_y,
        "concordant family-FDR pass",
        ha="left",
        va="center",
        fontsize=6.3,
        color=MUTED,
    )
    add_circle(
        ax,
        panel,
        "legend",
        "legend_hollow",
        (0.75, legend_y),
        0.008,
        facecolor=WHITE,
        edgecolor=MUTED,
    )
    add_text(
        ax,
        panel,
        "legend",
        "legend_hollow_text",
        0.765,
        legend_y,
        "no concordant pass",
        ha="left",
        va="center",
        fontsize=6.3,
        color=MUTED,
    )
    add_rect(
        ax,
        panel,
        "legend",
        "legend_bulk",
        (0.91, legend_y - 0.008),
        0.016,
        0.016,
        facecolor=WHITE,
        edgecolor=INK,
    )
    add_text(
        ax,
        panel,
        "legend",
        "legend_bulk_text",
        0.93,
        legend_y,
        "bulk",
        ha="left",
        va="center",
        fontsize=6.3,
        color=MUTED,
    )


def draw_panel_b(ax: plt.Axes, panel: str = "B") -> None:
    panel_header(
        ax,
        panel,
        "Cell-type breadth of active-CD signature convergence",
        "Liao donor-level pseudobulk; each tile is family-FDR-positive / completed tests",
    )
    data = panel_b_data.loc[
        panel_b_data["modality"] == "nasal_single_cell_pseudobulk"
    ].copy()
    contrast_order = [
        "CRSsNP_Eth_vs_Control",
        "CRSwNP_Eth_vs_Control",
        "CRSwNP_Eth_vs_CRSsNP_Eth",
    ]
    signature_order = [
        "inflamed_CD__epithelial__up",
        "inflamed_CD__epithelial__down",
        "inflamed_CD__immune__up",
        "inflamed_CD__immune__down",
    ]
    signature_labels = {
        "inflamed_CD__epithelial__up": "Epithelial up",
        "inflamed_CD__epithelial__down": "Epithelial down",
        "inflamed_CD__immune__up": "Immune up",
        "inflamed_CD__immune__down": "Immune down",
    }
    contrast_labels = {
        "CRSsNP_Eth_vs_Control": "CRSsNP\nvs control",
        "CRSwNP_Eth_vs_Control": "CRSwNP\nvs control",
        "CRSwNP_Eth_vs_CRSsNP_Eth": "CRSwNP\nvs CRSsNP",
    }
    left, right = 0.30, 0.95
    bottom, top = 0.13, 0.82
    cell_w = (right - left) / len(contrast_order)
    cell_h = (top - bottom) / len(signature_order)
    cmap_low = np.array([239, 243, 246]) / 255
    cmap_high = np.array([35, 139, 69]) / 255

    for row_index, signature in enumerate(signature_order):
        y = top - (row_index + 1) * cell_h
        add_text(
            ax,
            panel,
            "labels",
            f"signature_label_{row_index}",
            left - 0.02,
            y + cell_h / 2,
            signature_labels[signature],
            ha="right",
            va="center",
            fontsize=7,
            color=INK,
        )
        for col_index, contrast in enumerate(contrast_order):
            x = left + col_index * cell_w
            subset = data.loc[
                (data["signature_name"] == signature)
                & (data["contrast"] == contrast)
            ]
            if subset.empty:
                n_pass, n_test = 0, 0
                ratio = 0.0
            else:
                n_pass = int(subset.iloc[0]["n_primary_pass"])
                n_test = int(subset.iloc[0]["n_tests"])
                ratio = n_pass / n_test if n_test else 0.0
            color = tuple(cmap_low * (1 - ratio) + cmap_high * ratio)
            add_rect(
                ax,
                panel,
                "data",
                f"tile_{row_index}_{col_index}",
                (x + 0.008, y + 0.008),
                cell_w - 0.016,
                cell_h - 0.016,
                facecolor=color,
                edgecolor=WHITE,
                linewidth=1.2,
            )
            add_text(
                ax,
                panel,
                "annotations",
                f"tile_text_{row_index}_{col_index}",
                x + cell_w / 2,
                y + cell_h / 2,
                f"{n_pass}/{n_test}",
                ha="center",
                va="center",
                fontsize=9,
                fontweight="bold",
                color=WHITE if ratio >= 0.5 else INK,
            )
    for col_index, contrast in enumerate(contrast_order):
        x = left + (col_index + 0.5) * cell_w
        add_text(
            ax,
            panel,
            "labels",
            f"contrast_label_{col_index}",
            x,
            top + 0.035,
            contrast_labels[contrast],
            ha="center",
            va="bottom",
            fontsize=7,
            color=INK,
        )
    add_line(
        ax,
        panel,
        "axis",
        "heatmap_baseline",
        [left, right],
        [bottom - 0.005, bottom - 0.005],
        color=INK,
        linewidth=0.7,
    )
    for index, ratio in enumerate((0.0, 0.5, 1.0)):
        x = 0.35 + index * 0.14
        color = tuple(cmap_low * (1 - ratio) + cmap_high * ratio)
        add_rect(
            ax,
            panel,
            "legend",
            f"ratio_swatch_{index}",
            (x, 0.04),
            0.035,
            0.025,
            facecolor=color,
            edgecolor=GRID,
            linewidth=0.5,
        )
        add_text(
            ax,
            panel,
            "legend",
            f"ratio_label_{index}",
            x + 0.043,
            0.0525,
            f"{int(ratio * 100)}%",
            ha="left",
            va="center",
            fontsize=6.5,
            color=MUTED,
        )
    add_text(
        ax,
        panel,
        "legend",
        "ratio_legend_title",
        0.30,
        0.0525,
        "pass rate",
        ha="right",
        va="center",
        fontsize=6.5,
        color=MUTED,
    )


def draw_panel_c(ax: plt.Axes, panel: str = "C") -> None:
    panel_header(
        ax,
        panel,
        "Targeted SH2B3 expression across three nasal bulk cohorts",
        "All 9 prespecified contrasts shown; site-confounded results cannot establish disease specificity",
    )
    data = panel_c_data.copy()
    data["_same_site"] = data["same_anatomical_site"].astype(bool)
    data["_q"] = pd.to_numeric(
        data["q_value_bh_frozen_4_gene_x_9_contrast_family"],
        errors="coerce",
    )
    data = data.sort_values(
        ["_same_site", "dataset", "log2_fold_change"],
        ascending=[False, True, False],
    ).reset_index(drop=True)
    left, right = 0.50, 0.95
    bottom, top = 0.12, 0.85
    x_min, x_max = -0.25, 1.45

    def xmap(value: float) -> float:
        return left + (value - x_min) / (x_max - x_min) * (right - left)

    y_values = np.linspace(top, bottom, len(data))
    for tick in (0.0, 0.5, 1.0, 1.5):
        x = xmap(tick)
        add_line(
            ax,
            panel,
            "axis",
            f"x_grid_{tick}",
            [x, x],
            [bottom - 0.02, top + 0.02],
            color=INK if tick == 0 else GRID,
            linewidth=0.9 if tick == 0 else 0.5,
        )
        add_text(
            ax,
            panel,
            "labels",
            f"x_tick_{tick}",
            x,
            0.073,
            f"{tick:g}",
            ha="center",
            va="top",
            fontsize=6.6,
            color=MUTED,
        )
    add_text(
        ax,
        panel,
        "labels",
        "x_axis_label",
        (left + right) / 2,
        0.015,
        "SH2B3 log2 fold change",
        ha="center",
        va="bottom",
        fontsize=7,
        color=INK,
    )
    for index, row in data.iterrows():
        y = float(y_values[index])
        label = f"{row['dataset']} | {compact_contrast(row['contrast'])}"
        add_text(
            ax,
            panel,
            "labels",
            f"row_label_{index}",
            0.01,
            y,
            label,
            ha="left",
            va="center",
            fontsize=6.2,
            color=INK,
        )
        color = GREEN if row["_same_site"] else ORANGE
        passed = bool(row["_q"] < 0.05)
        radius = 0.012 if passed else 0.009
        add_circle(
            ax,
            panel,
            "data",
            f"effect_point_{index}",
            (xmap(float(row["log2_fold_change"])), y),
            radius,
            facecolor=color if passed else WHITE,
            edgecolor=color,
            linewidth=1.1,
        )
        if passed:
            add_text(
                ax,
                panel,
                "annotations",
                f"q_annotation_{index}",
                min(xmap(float(row["log2_fold_change"])) + 0.02, 0.965),
                y,
                f"q={row['_q']:.3g}",
                ha="left",
                va="center",
                fontsize=6.2,
                color=ORANGE,
                fontweight="bold",
            )
    add_circle(
        ax,
        panel,
        "legend",
        "same_site_swatch",
        (0.57, 0.925),
        0.009,
        facecolor=WHITE,
        edgecolor=GREEN,
        linewidth=1.1,
    )
    add_text(
        ax,
        panel,
        "legend",
        "same_site_text",
        0.59,
        0.925,
        "same-site",
        ha="left",
        va="center",
        fontsize=6.4,
        color=MUTED,
    )
    add_circle(
        ax,
        panel,
        "legend",
        "confounded_swatch",
        (0.72, 0.925),
        0.009,
        facecolor=WHITE,
        edgecolor=ORANGE,
        linewidth=1.1,
    )
    add_text(
        ax,
        panel,
        "legend",
        "confounded_text",
        0.74,
        0.925,
        "site/tissue-confounded",
        ha="left",
        va="center",
        fontsize=6.4,
        color=MUTED,
    )
    add_circle(
        ax,
        panel,
        "legend",
        "fdr_swatch",
        (0.92, 0.925),
        0.011,
        facecolor=ORANGE,
        edgecolor=ORANGE,
    )
    add_text(
        ax,
        panel,
        "legend",
        "fdr_text",
        0.94,
        0.925,
        "FDR",
        ha="left",
        va="center",
        fontsize=6.4,
        color=MUTED,
    )


def draw_panel_d(ax: plt.Axes, panel: str = "D") -> None:
    panel_header(
        ax,
        panel,
        "Recurrent leading edge of the active-CD epithelial-up signature",
        "Frequency among 10 family-FDR-positive bulk or cell-type enrichment rows",
    )
    data = panel_d_data.sort_values(
        ["n_primary_pass_rows", "gene"],
        ascending=[True, False],
    ).reset_index(drop=True)
    left, right = 0.22, 0.95
    bottom, top = 0.11, 0.85
    max_count = max(10, int(data["n_primary_pass_rows"].max()))

    def xmap(value: float) -> float:
        return left + value / max_count * (right - left)

    y_values = np.linspace(bottom, top, len(data))
    for tick in range(0, max_count + 1, 2):
        x = xmap(tick)
        add_line(
            ax,
            panel,
            "axis",
            f"x_grid_{tick}",
            [x, x],
            [bottom - 0.02, top + 0.02],
            color=GRID,
            linewidth=0.5,
        )
        add_text(
            ax,
            panel,
            "labels",
            f"x_tick_{tick}",
            x,
            0.065,
            str(tick),
            ha="center",
            va="top",
            fontsize=6.5,
            color=MUTED,
        )
    for index, row in data.iterrows():
        y = float(y_values[index])
        count = int(row["n_primary_pass_rows"])
        add_text(
            ax,
            panel,
            "labels",
            f"gene_label_{index}",
            left - 0.018,
            y,
            str(row["gene"]),
            ha="right",
            va="center",
            fontsize=6.4,
            color=INK,
            fontstyle=(
                "italic"
                if not str(row["gene"]).startswith("HLA-")
                else "normal"
            ),
        )
        add_rect(
            ax,
            panel,
            "data",
            f"bar_{index}",
            (left, y - 0.012),
            xmap(count) - left,
            0.024,
            facecolor=BLUE,
            edgecolor=BLUE,
        )
        add_text(
            ax,
            panel,
            "annotations",
            f"count_{index}",
            min(xmap(count) + 0.012, 0.975),
            y,
            str(count),
            ha="left",
            va="center",
            fontsize=6.3,
            color=INK,
        )
    add_text(
        ax,
        panel,
        "labels",
        "x_axis_label",
        (left + right) / 2,
        0.012,
        "Number of family-FDR-positive rows containing the gene",
        ha="center",
        va="bottom",
        fontsize=7,
        color=INK,
    )
    add_rect(
        ax,
        panel,
        "legend",
        "legend_swatch",
        (0.62, 0.913),
        0.025,
        0.018,
        facecolor=BLUE,
        edgecolor=BLUE,
    )
    add_text(
        ax,
        panel,
        "legend",
        "legend_text",
        0.655,
        0.922,
        "antigen-presentation / interferon / mucosal-response leading edge",
        ha="left",
        va="center",
        fontsize=6.2,
        color=MUTED,
    )


def semanticize_svg(path: Path, panels: list[str]) -> None:
    parser = etree.XMLParser(remove_blank_text=False)
    tree = etree.parse(str(path), parser)
    root = tree.getroot()
    q_g = f"{{{SVG_NS}}}g"

    tagged: dict[tuple[str, str], list[etree._Element]] = {
        (panel, category): []
        for panel in panels
        for category in ("axis", "data", "labels", "legend", "annotations")
    }
    for element in list(root.xpath(".//*[@id]")):
        element_id = element.get("id", "")
        if not element_id.startswith("sem__"):
            continue
        parts = element_id.split("__", 3)
        if len(parts) != 4:
            continue
        _, panel, category, _ = parts
        key = (panel, category)
        if key in tagged:
            tagged[key].append(element)

    for key, elements in tagged.items():
        if not elements and key[1] != "annotations":
            raise RuntimeError(f"No SVG elements tagged for semantic group {key}")
        for element in elements:
            parent = element.getparent()
            if parent is not None:
                parent.remove(element)

    for child in list(root):
        if child.tag == q_g:
            root.remove(child)

    for panel in panels:
        panel_group = etree.Element(q_g)
        panel_group.set("id", f"panel_{panel}")
        for category in ("axis", "data", "labels", "legend", "annotations"):
            category_group = etree.SubElement(panel_group, q_g)
            category_group.set("id", f"panel_{panel}_{category}")
            for element in tagged[(panel, category)]:
                category_group.append(element)
        root.append(panel_group)

    # Remove unused clip paths created by Matplotlib. All artists in these
    # custom panels are explicitly unclipped.
    for clip_path in root.xpath(".//svg:clipPath", namespaces=NSMAP):
        parent = clip_path.getparent()
        if parent is not None:
            parent.remove(clip_path)
    for defs in root.xpath(".//svg:defs", namespaces=NSMAP):
        if len(defs) == 0 and not (defs.text or "").strip():
            parent = defs.getparent()
            if parent is not None:
                parent.remove(defs)

    tree.write(
        str(path),
        encoding="utf-8",
        xml_declaration=True,
        pretty_print=False,
    )


def save_figure(
    fig: plt.Figure,
    stem: Path,
    panels: list[str],
    dpi: int = 240,
    exact_pixels: tuple[int, int] | None = None,
) -> None:
    fig.patch.set_visible(False)
    svg_path = stem.with_suffix(".svg")
    pdf_path = stem.with_suffix(".pdf")
    png_path = stem.with_suffix(".png")
    fig.savefig(svg_path, format="svg", facecolor="none")
    fig.savefig(pdf_path, format="pdf", facecolor=WHITE)
    if exact_pixels is None:
        fig.savefig(png_path, format="png", dpi=dpi, facecolor=WHITE)
    else:
        width_px, height_px = exact_pixels
        dpi_exact = width_px / fig.get_size_inches()[0]
        if not math.isclose(
            height_px,
            fig.get_size_inches()[1] * dpi_exact,
            rel_tol=0,
            abs_tol=0.5,
        ):
            raise RuntimeError("Exact PNG aspect ratio does not match figure")
        fig.savefig(
            png_path,
            format="png",
            dpi=dpi_exact,
            facecolor=WHITE,
        )
    plt.close(fig)
    semanticize_svg(svg_path, panels)


PANEL_SPECS: dict[str, tuple[Callable[[plt.Axes, str], None], tuple[float, float]]] = {
    "A": (draw_panel_a, (8.3, 8.8)),
    "B": (draw_panel_b, (7.2, 5.0)),
    "C": (draw_panel_c, (8.0, 5.8)),
    "D": (draw_panel_d, (7.2, 5.8)),
}
for panel, (drawer, size) in PANEL_SPECS.items():
    fig = plt.figure(figsize=size)
    ax = setup_axis(fig, [0.035, 0.035, 0.93, 0.93])
    drawer(ax, panel)
    save_figure(
        fig,
        PANEL_DIR / f"Figure_6_panel_{panel}",
        [panel],
    )

# Assembled Figure 6 from the same panel drawing functions.
fig = plt.figure(figsize=(16.0, 12.0))
assembled_axes = {
    "A": setup_axis(fig, [0.035, 0.50, 0.48, 0.46]),
    "B": setup_axis(fig, [0.54, 0.54, 0.43, 0.42]),
    "C": setup_axis(fig, [0.035, 0.045, 0.48, 0.40]),
    "D": setup_axis(fig, [0.54, 0.045, 0.43, 0.40]),
}
for panel, ax in assembled_axes.items():
    PANEL_SPECS[panel][0](ax, panel)
save_figure(
    fig,
    FIGURES / "Figure_6_cross_organ_transcriptomic_convergence",
    ["A", "B", "C", "D"],
)


def draw_graphical_abstract(ax: plt.Axes, panel: str = "A") -> None:
    coral = "#D7675C"
    coral_light = "#F8D8D2"
    epithelial = "#FBE8E3"
    teal = "#148C82"
    teal_light = "#DDF2EF"
    violet = "#6941A5"

    add_text(
        ax,
        panel,
        "labels",
        "main_title",
        0.025,
        0.955,
        "IBD–CRS overlap is locally concentrated and linked to active mucosal inflammation",
        ha="left",
        va="top",
        fontsize=13.2,
        fontweight="bold",
        color=INK,
    )
    add_text(
        ax,
        panel,
        "labels",
        "subtitle",
        0.025,
        0.875,
        "Prespecified IBD/CD/UC × CRS/CRSwNP genetics with nasal bulk and donor-level single-cell transcriptomes",
        ha="left",
        va="top",
        fontsize=7.2,
        color=MUTED,
    )

    # Three evidence zones use whitespace and restrained separators rather
    # than generic rounded cards.
    add_line(
        ax,
        panel,
        "axis",
        "separator_1",
        [0.283, 0.283],
        [0.205, 0.79],
        color=GRID,
        linewidth=0.8,
    )
    add_line(
        ax,
        panel,
        "axis",
        "separator_2",
        [0.684, 0.684],
        [0.205, 0.79],
        color=GRID,
        linewidth=0.8,
    )
    for index, (x0, x1, color) in enumerate(
        [(0.025, 0.270, BLUE), (0.300, 0.668, ORANGE), (0.700, 0.975, GREEN)]
    ):
        add_line(
            ax,
            panel,
            "axis",
            f"zone_accent_{index}",
            [x0, x1],
            [0.805, 0.805],
            color=color,
            linewidth=2.4,
            solid_capstyle="round",
        )

    # Zone headers.
    for index, (x, color, title) in enumerate(
        [
            (0.040, BLUE, "Genome-wide signal"),
            (0.315, ORANGE, "Local genetic sharing"),
            (0.715, GREEN, "Active mucosal state"),
        ],
        start=1,
    ):
        add_circle(
            ax,
            panel,
            "annotations",
            f"step_badge_{index}",
            (x, 0.755),
            0.018,
            facecolor=color,
            edgecolor=color,
            linewidth=0.8,
        )
        add_text(
            ax,
            panel,
            "annotations",
            f"step_number_{index}",
            x,
            0.755,
            str(index),
            ha="center",
            va="center",
            fontsize=7.2,
            fontweight="bold",
            color=WHITE,
        )
        add_text(
            ax,
            panel,
            "labels",
            f"zone_title_{index}",
            x + 0.030,
            0.755,
            title,
            ha="left",
            va="center",
            fontsize=8.8,
            fontweight="bold",
            color=INK,
        )

    # A recognizable vector colon anchors the IBD side.
    colon_x = np.array(
        [0.105, 0.076, 0.064, 0.074, 0.107, 0.158, 0.207, 0.236, 0.238, 0.220, 0.190, 0.165]
    )
    colon_y = np.array(
        [0.365, 0.425, 0.560, 0.650, 0.690, 0.690, 0.665, 0.590, 0.455, 0.390, 0.382, 0.345]
    )
    colon_x = 0.040 + (colon_x - 0.064) * (0.120 / (0.238 - 0.064))
    add_line(
        ax,
        panel,
        "data",
        "colon_outer",
        colon_x.tolist(),
        colon_y.tolist(),
        color=coral,
        linewidth=11.5,
        solid_capstyle="round",
        solid_joinstyle="round",
    )
    add_line(
        ax,
        panel,
        "data",
        "colon_lumen",
        colon_x.tolist(),
        colon_y.tolist(),
        color=coral_light,
        linewidth=8.0,
        solid_capstyle="round",
        solid_joinstyle="round",
    )
    add_line(
        ax,
        panel,
        "data",
        "colon_active_segment",
        colon_x[8:].tolist(),
        colon_y[8:].tolist(),
        color="#E99A8F",
        linewidth=4.0,
        solid_capstyle="round",
        solid_joinstyle="round",
    )
    add_line(
        ax,
        panel,
        "data",
        "colon_appendix",
        [
            0.040 + (value - 0.064) * (0.120 / (0.238 - 0.064))
            for value in (0.079, 0.074, 0.078)
        ],
        [0.414, 0.365, 0.337],
        color=coral,
        linewidth=2.4,
        solid_capstyle="round",
    )

    add_text(
        ax,
        panel,
        "labels",
        "global_fraction",
        0.185,
        0.590,
        "6/6",
        ha="left",
        va="center",
        fontsize=21,
        fontweight="bold",
        color=BLUE,
    )
    add_text(
        ax,
        panel,
        "labels",
        "global_fraction_label",
        0.185,
        0.485,
        "global rg tests\nFDR-null",
        ha="left",
        va="top",
        fontsize=7.0,
        linespacing=1.18,
        color=INK,
    )
    add_text(
        ax,
        panel,
        "labels",
        "global_q",
        0.185,
        0.385,
        "q ≥ 0.532",
        ha="left",
        va="center",
        fontsize=6.8,
        color=MUTED,
    )
    add_text(
        ax,
        panel,
        "labels",
        "global_interpretation",
        0.180,
        0.305,
        "No diffuse\nsharing detected",
        ha="left",
        va="top",
        fontsize=6.0,
        linespacing=1.12,
        fontweight="bold",
        color=BLUE,
    )
    add_text(
        ax,
        panel,
        "labels",
        "ibd_phenotypes",
        0.040,
        0.305,
        "IBD / CD / UC",
        ha="left",
        va="top",
        fontsize=6.2,
        fontweight="bold",
        color=coral,
    )

    # Neutral association connectors: no direction is encoded.
    add_line(
        ax,
        panel,
        "axis",
        "local_link_left",
        [0.258, 0.305],
        [0.490, 0.490],
        color="#AAB5BF",
        linewidth=1.1,
        linestyle=(0, (2.5, 2.5)),
    )
    add_line(
        ax,
        panel,
        "axis",
        "local_link_right",
        [0.662, 0.708],
        [0.490, 0.490],
        color="#AAB5BF",
        linewidth=1.1,
        linestyle=(0, (2.5, 2.5)),
    )
    for name, x in (("left_link_node", 0.282), ("right_link_node", 0.685)):
        add_circle(
            ax,
            panel,
            "axis",
            name,
            (x, 0.490),
            0.007,
            facecolor=WHITE,
            edgecolor="#8F9BA6",
            linewidth=1.0,
        )

    # Four locally shared intervals as editable locus beacons.
    locus_specs = [
        ("BACH2", "polyp + asthma", 0.345, ORANGE, 0.520),
        ("SH2B3", "broad / non-polyp", 0.435, BLUE, 0.445),
        ("SMAD3", "polyp + asthma", 0.525, ORANGE, 0.505),
        ("ZFP90", "UC–polyp", 0.615, violet, 0.475),
    ]
    for index, (gene, context, x, color, locus_y) in enumerate(locus_specs):
        add_text(
            ax,
            panel,
            "labels",
            f"locus_gene_{index}",
            x,
            0.645,
            gene,
            ha="center",
            va="center",
            fontsize=7.0,
            fontweight="bold",
            fontstyle="italic",
            color=INK,
        )
        add_round_box(
            ax,
            panel,
            "data",
            f"locus_track_{index}",
            (x - 0.010, 0.385),
            0.020,
            0.205,
            facecolor=WHITE,
            edgecolor="#87939E",
            linewidth=0.9,
        )
        for band_index, band_y in enumerate((0.420, 0.455, 0.500, 0.545)):
            add_rect(
                ax,
                panel,
                "data",
                f"locus_band_{index}_{band_index}",
                (x - 0.009, band_y),
                0.018,
                0.010,
                facecolor="#D0D7DD" if band_index % 2 == 0 else "#77838E",
                edgecolor="none",
            )
        add_rect(
            ax,
            panel,
            "data",
            f"locus_highlight_{index}",
            (x - 0.012, locus_y),
            0.024,
            0.014,
            facecolor=color,
            edgecolor=color,
        )
        add_circle(
            ax,
            panel,
            "data",
            f"locus_beacon_{index}",
            (x, 0.605),
            0.008,
            facecolor=color,
            edgecolor=WHITE,
            linewidth=0.7,
        )
        add_text(
            ax,
            panel,
            "labels",
            f"locus_context_{index}",
            x,
            0.335,
            context,
            ha="center",
            va="top",
            fontsize=5.6,
            color=color,
        )
    add_round_box(
        ax,
        panel,
        "annotations",
        "four_interval_badge",
        (0.566, 0.704),
        0.092,
        0.043,
        facecolor=ORANGE_LIGHT,
        edgecolor=ORANGE,
        linewidth=0.8,
    )
    add_text(
        ax,
        panel,
        "annotations",
        "four_interval_text",
        0.612,
        0.725,
        "4 intervals",
        ha="center",
        va="center",
        fontsize=6.3,
        fontweight="bold",
        color=ORANGE,
    )

    # Nasal sagittal silhouette with an explicit cavity and turbinates.
    nasal_outer = [
        (0.955, 0.700),
        (0.925, 0.715),
        (0.887, 0.700),
        (0.862, 0.650),
        (0.846, 0.615),
        (0.828, 0.590),
        (0.806, 0.565),
        (0.793, 0.548),
        (0.798, 0.525),
        (0.822, 0.518),
        (0.837, 0.516),
        (0.850, 0.510),
        (0.858, 0.487),
        (0.883, 0.468),
        (0.925, 0.465),
        (0.956, 0.462),
        (0.955, 0.700),
        (0.955, 0.700),
    ]
    nasal_outer = [
        (0.835 + (x - 0.793) * 0.82, y) for x, y in nasal_outer
    ]
    nasal_outer_codes = [
        MplPath.MOVETO,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.LINETO,
        MplPath.CLOSEPOLY,
    ]
    add_path(
        ax,
        panel,
        "data",
        "nasal_profile",
        nasal_outer,
        nasal_outer_codes,
        facecolor=coral_light,
        edgecolor=coral,
        linewidth=1.1,
    )
    nasal_cavity = [
        (0.850, 0.640),
        (0.875, 0.670),
        (0.920, 0.661),
        (0.938, 0.625),
        (0.921, 0.615),
        (0.891, 0.610),
        (0.865, 0.585),
        (0.884, 0.575),
        (0.915, 0.565),
        (0.931, 0.540),
        (0.905, 0.526),
        (0.872, 0.530),
        (0.848, 0.548),
        (0.833, 0.575),
        (0.835, 0.610),
        (0.850, 0.640),
        (0.850, 0.640),
    ]
    nasal_cavity = [
        (0.835 + (x - 0.793) * 0.82, y) for x, y in nasal_cavity
    ]
    nasal_cavity_codes = [
        MplPath.MOVETO,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CLOSEPOLY,
    ]
    add_path(
        ax,
        panel,
        "data",
        "nasal_cavity",
        nasal_cavity,
        nasal_cavity_codes,
        facecolor=WHITE,
        edgecolor=coral,
        linewidth=0.8,
    )
    for index, (start, control_1, control_2, end) in enumerate(
        [
            ((0.858, 0.625), (0.881, 0.641), (0.910, 0.637), (0.927, 0.621)),
            ((0.855, 0.590), (0.880, 0.605), (0.908, 0.600), (0.925, 0.583)),
            ((0.862, 0.555), (0.884, 0.566), (0.905, 0.560), (0.917, 0.548)),
        ]
    ):
        start, control_1, control_2, end = [
            (0.835 + (point[0] - 0.793) * 0.82, point[1])
            for point in (start, control_1, control_2, end)
        ]
        add_path(
            ax,
            panel,
            "data",
            f"nasal_turbinate_{index}",
            [start, control_1, control_2, end],
            [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4],
            facecolor="none",
            edgecolor="#E99A8F",
            linewidth=1.25,
        )

    # Compact result counts beside the anatomy.
    add_text(
        ax,
        panel,
        "labels",
        "active_count",
        0.710,
        0.610,
        "30",
        ha="left",
        va="center",
        fontsize=19,
        fontweight="bold",
        color=GREEN,
    )
    add_text(
        ax,
        panel,
        "labels",
        "active_count_label",
        0.755,
        0.610,
        "matched active-CD\nFDR-positive tests",
        ha="left",
        va="center",
        fontsize=6.2,
        linespacing=1.15,
        color=INK,
    )
    add_text(
        ax,
        panel,
        "labels",
        "inactive_count",
        0.710,
        0.480,
        "0",
        ha="left",
        va="center",
        fontsize=15,
        fontweight="bold",
        color="#8A97A3",
    )
    add_text(
        ax,
        panel,
        "labels",
        "inactive_count_label",
        0.742,
        0.480,
        "significant matched\nuninflamed-CD tests",
        ha="left",
        va="center",
        fontsize=6.0,
        linespacing=1.12,
        color=INK,
    )
    add_text(
        ax,
        panel,
        "labels",
        "sinonasal_phenotypes",
        0.855,
        0.435,
        "CRS / CRSwNP",
        ha="left",
        va="center",
        fontsize=6.0,
        fontweight="bold",
        color=coral,
    )
    add_text(
        ax,
        panel,
        "labels",
        "active_compartments",
        0.710,
        0.365,
        "bulk  •  basal  •  CD8 Trm",
        ha="left",
        va="center",
        fontsize=5.8,
        fontweight="bold",
        color=GREEN,
    )

    # Intestinal and nasal epithelial strips, connected by a neutral
    # transcriptomic-match ribbon with no directional arrow.
    def draw_epithelium(
        x0: float,
        y0: float,
        width: float,
        prefix: str,
        cilia: bool,
    ) -> None:
        n_cells = 6
        gap = width * 0.018
        cell_width = (width - gap * (n_cells - 1)) / n_cells
        for cell_index in range(n_cells):
            cell_x = x0 + cell_index * (cell_width + gap)
            add_rect(
                ax,
                panel,
                "data",
                f"{prefix}_cell_{cell_index}",
                (cell_x, y0),
                cell_width,
                0.070,
                facecolor=epithelial,
                edgecolor="#D98B82",
                linewidth=0.55,
            )
            add_circle(
                ax,
                panel,
                "data",
                f"{prefix}_nucleus_{cell_index}",
                (cell_x + cell_width * 0.52, y0 + 0.017),
                0.0053,
                facecolor="#8071A8",
                edgecolor=WHITE,
                linewidth=0.35,
            )
            if cilia:
                for cilium_index in range(2):
                    cilium_x = cell_x + cell_width * (0.30 + cilium_index * 0.35)
                    add_line(
                        ax,
                        panel,
                        "data",
                        f"{prefix}_cilium_{cell_index}_{cilium_index}",
                        [cilium_x, cilium_x - 0.001],
                        [y0 + 0.070, y0 + 0.083],
                        color=coral,
                        linewidth=0.55,
                    )
        add_line(
            ax,
            panel,
            "data",
            f"{prefix}_basement",
            [x0, x0 + width],
            [y0 - 0.003, y0 - 0.003],
            color="#9B80AF",
            linewidth=1.0,
        )

    draw_epithelium(0.042, 0.145, 0.195, "intestinal", cilia=False)
    draw_epithelium(0.835, 0.145, 0.125, "nasal", cilia=True)
    add_text(
        ax,
        panel,
        "labels",
        "intestinal_barrier_label",
        0.042,
        0.238,
        "intestinal mucosa",
        ha="left",
        va="center",
        fontsize=5.8,
        color=coral,
    )
    add_text(
        ax,
        panel,
        "labels",
        "nasal_barrier_label",
        0.835,
        0.238,
        "nasal mucosa",
        ha="left",
        va="center",
        fontsize=5.8,
        color=GREEN,
    )
    add_circle(
        ax,
        panel,
        "data",
        "basal_cell",
        (0.862, 0.132),
        0.010,
        facecolor=teal_light,
        edgecolor=teal,
        linewidth=0.9,
    )
    add_circle(
        ax,
        panel,
        "data",
        "cd8_trm_cell",
        (0.928, 0.124),
        0.014,
        facecolor=GREEN_LIGHT,
        edgecolor=GREEN,
        linewidth=1.0,
    )
    for arm_index, angle in enumerate(np.linspace(0, 2 * math.pi, 6, endpoint=False)):
        add_line(
            ax,
            panel,
            "data",
            f"cd8_trm_arm_{arm_index}",
            [
                0.928 + 0.014 * math.cos(angle),
                0.928 + 0.022 * math.cos(angle),
            ],
            [
                0.124 + 0.014 * math.sin(angle),
                0.124 + 0.022 * math.sin(angle),
            ],
            color=GREEN,
            linewidth=0.7,
        )
    add_line(
        ax,
        panel,
        "axis",
        "transcriptomic_bridge_left",
        [0.237, 0.382],
        [0.180, 0.180],
        color=teal,
        linewidth=1.1,
        linestyle=(0, (2.0, 2.0)),
    )
    add_line(
        ax,
        panel,
        "axis",
        "transcriptomic_bridge_right",
        [0.618, 0.835],
        [0.180, 0.180],
        color=teal,
        linewidth=1.1,
        linestyle=(0, (2.0, 2.0)),
    )
    add_round_box(
        ax,
        panel,
        "annotations",
        "active_state_match",
        (0.382, 0.145),
        0.236,
        0.070,
        facecolor=teal_light,
        edgecolor=teal,
        linewidth=0.9,
    )
    add_text(
        ax,
        panel,
        "annotations",
        "active_state_match_text",
        0.500,
        0.180,
        "active-state transcriptomic match",
        ha="center",
        va="center",
        fontsize=6.4,
        fontweight="bold",
        color=teal,
    )

    add_rect(
        ax,
        panel,
        "legend",
        "boundary_strip",
        (0.025, 0.030),
        0.95,
        0.065,
        facecolor=INK,
        edgecolor=INK,
    )
    add_text(
        ax,
        panel,
        "legend",
        "boundary_text",
        0.50,
        0.0625,
        "Association-based convergence  •  not causal or directional  •  atopy independence not established",
        ha="center",
        va="center",
        fontsize=6.8,
        fontweight="bold",
        color=WHITE,
    )


fig = plt.figure(figsize=(9.2, 3.0))
ax = setup_axis(fig, [0.0, 0.0, 1.0, 1.0])
draw_graphical_abstract(ax, "A")
save_figure(
    fig,
    GA_PANEL_DIR / "Graphical_Abstract_panel_A_v2",
    ["A"],
    exact_pixels=(920, 300),
)

fig = plt.figure(figsize=(9.2, 3.0))
ax = setup_axis(fig, [0.0, 0.0, 1.0, 1.0])
draw_graphical_abstract(ax, "A")
save_figure(
    fig,
    GA_DIR / "Graphical_Abstract_Human_Genomics_920x300_v2",
    ["A"],
    exact_pixels=(920, 300),
)

print(
    "Created editable Figure 6 panels/assembly and 920x300 Human Genomics graphical abstract."
)
