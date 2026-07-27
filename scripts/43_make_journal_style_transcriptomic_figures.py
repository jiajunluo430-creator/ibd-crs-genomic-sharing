#!/usr/bin/env python3
"""Build journal-style transcriptomic Figures 5 and 6.

The figures intentionally omit global titles, panel-heading sentences, and
bottom-of-canvas notes. Interpretive and statistical boundaries belong in the
formal figure legends. All inferential panels use frozen result tables; UMAPs
are deterministic display down-samples of the official nasal atlas objects.
"""

from __future__ import annotations

import math
import re
import textwrap
from pathlib import Path
from typing import Iterable

import matplotlib as mpl

mpl.rcParams["svg.fonttype"] = "none"
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["text.usetex"] = False

import matplotlib.pyplot as plt
from matplotlib import colors as mcolors
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.transforms import Bbox
import numpy as np
import pandas as pd
from lxml import etree


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive root")

RESULTS = ROOT / "results"
SC_SOURCE = RESULTS / "figure_sources"
FIGURES = ROOT / "figures"
TABLE_SOURCES = ROOT / "tables" / "figure_sources"
PANEL_5 = FIGURES / "panels" / "Figure_5_v2"
PANEL_6 = FIGURES / "panels" / "Figure_6_v2"
for directory in (FIGURES, TABLE_SOURCES, PANEL_5, PANEL_6):
    directory.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 7.5,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "legend.fontsize": 6.5,
    }
)

INK = "#243447"
MUTED = "#607080"
GRID = "#D9E0E5"
LIGHT = "#EEF2F5"
BLUE = "#2C7FB8"
BLUE_DARK = "#225EA8"
ORANGE = "#D95F0E"
ORANGE_DARK = "#B44606"
PURPLE = "#756BB1"
GREEN = "#238B45"
RED = "#B2182B"
GRAY = "#AAB4BD"
WHITE = "#FFFFFF"

GENES = ["BACH2", "SH2B3", "SMAD3", "ZFP90"]
GENE_COLORS = {
    "BACH2": "#2C7FB8",
    "SH2B3": "#D95F0E",
    "SMAD3": "#238B45",
    "ZFP90": "#756BB1",
}
SVG_NS = "http://www.w3.org/2000/svg"
NSMAP = {"svg": SVG_NS}


def read_tsv(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(path)
    return pd.read_csv(path, sep="\t")


def as_bool(series: pd.Series) -> pd.Series:
    if series.dtype == bool:
        return series
    return series.astype(str).str.strip().str.lower().isin(
        {"true", "1", "yes", "y"}
    )


def safe_name(value: object) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value)).strip("_")


def gid(panel: str, category: str, name: object) -> str:
    return f"sem__{panel}__{category}__{safe_name(name)}"


def tag(artist, panel: str, category: str, name: object):
    artist.set_gid(gid(panel, category, name))
    return artist


def panel_label(ax: plt.Axes, panel: str, x: float = -0.10, y: float = 1.04):
    return tag(
        ax.text(
            x,
            y,
            panel,
            transform=ax.transAxes,
            ha="left",
            va="bottom",
            fontsize=10,
            fontweight="bold",
            color=INK,
            clip_on=False,
        ),
        panel,
        "annotations",
        "panel_letter",
    )


def panel_descriptor(
    ax: plt.Axes,
    panel: str,
    text: str,
    x: float = 0.0,
    y: float = 1.035,
) -> None:
    """Add a concise, non-interpretive dataset/contrast identifier."""

    tag(
        ax.text(
            x,
            y,
            text,
            transform=ax.transAxes,
            ha="left",
            va="bottom",
            fontsize=7.4,
            fontweight="semibold",
            color=INK,
            clip_on=False,
        ),
        panel,
        "labels",
        "dataset_descriptor",
    )


def style_axis(
    ax: plt.Axes,
    panel: str,
    grid_axis: str | None = None,
    tag_prefix: str = "",
) -> None:
    for index, (name, spine) in enumerate(ax.spines.items()):
        tag(spine, panel, "axis", f"{tag_prefix}spine_{index}_{name}")
        spine.set_color(INK)
        spine.set_linewidth(0.75)
    if grid_axis:
        ax.grid(axis=grid_axis, color=GRID, linewidth=0.55, zorder=0)
    ax.tick_params(colors=INK, width=0.7, length=3)
    tag(ax.xaxis.label, panel, "labels", f"{tag_prefix}x_axis_label")
    tag(ax.yaxis.label, panel, "labels", f"{tag_prefix}y_axis_label")
    for index, tick in enumerate(ax.get_xticklabels()):
        tag(tick, panel, "labels", f"{tag_prefix}x_tick_{index}")
    for index, tick in enumerate(ax.get_yticklabels()):
        tag(tick, panel, "labels", f"{tag_prefix}y_tick_{index}")


def tag_legend(legend, panel: str, prefix: str = "legend") -> None:
    if legend is None:
        return
    tag(legend.get_frame(), panel, "legend", f"{prefix}_frame")
    for index, text in enumerate(legend.get_texts()):
        tag(text, panel, "legend", f"{prefix}_text_{index}")
    for index, handle in enumerate(legend.legend_handles):
        if hasattr(handle, "set_gid"):
            tag(handle, panel, "legend", f"{prefix}_handle_{index}")


def force_vector_colorbar(colorbar) -> None:
    """Keep continuous colorbar solids as editable vector objects."""

    solids = getattr(colorbar, "solids", None)
    if solids is not None:
        solids.set_rasterized(False)


def compact_contrast(value: str) -> str:
    mapping = {
        "CRSsNP_UT_vs_Control_UT": "CRSsNP UT / control UT",
        "CRSwNP_UT_vs_Control_UT": "CRSwNP UT / control UT",
        "CRSwNP_UT_vs_CRSsNP_UT": "CRSwNP / CRSsNP UT",
        "CRSwNP_IT_vs_Control_IT": "CRSwNP IT / control IT",
        "CRSsNP_Eth_vs_Control": "CRSsNP ethmoid / control",
        "CRSwNP_Eth_vs_Control": "CRSwNP ethmoid / control",
        "CRSwNP_Eth_vs_CRSsNP_Eth": "CRSwNP / CRSsNP ethmoid",
        "CRSwNP_NP_vs_Control": "CRSwNP polyp / control",
        "CRSwNP_NP_vs_Control_IT": "CRSwNP polyp / control IT",
        "CRSwNP_NP_vs_CRSwNP_IT": "CRSwNP polyp / CRSwNP IT",
        "CRSwNP_NP_all_vs_Control_UT": "CRSwNP polyp / control UT",
        "CRSwNP_polyp_vs_CRSwNP_UT_paired": "paired polyp / CRSwNP UT",
        "CRSwNP_polyp_vs_Control_UT": "CRSwNP polyp / control UT",
    }
    return mapping.get(str(value), str(value).replace("_", " "))


def semanticize_svg(path: Path, panels: Iterable[str]) -> None:
    """Move tagged artists into Illustrator-friendly semantic groups.

    Untagged Matplotlib axis wrappers are preserved so standard ticks, clipping,
    and transforms remain intact.
    """

    parser = etree.XMLParser(remove_blank_text=False)
    tree = etree.parse(str(path), parser)
    root = tree.getroot()
    q_g = f"{{{SVG_NS}}}g"
    panels = list(panels)
    categories = ("axis", "data", "labels", "legend", "annotations")
    tagged: dict[tuple[str, str], list[etree._Element]] = {
        (panel, category): [] for panel in panels for category in categories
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
        if key not in tagged:
            continue
        tagged[key].append(element)

    for elements in tagged.values():
        for element in elements:
            parent = element.getparent()
            if parent is not None:
                parent.remove(element)

    for panel in panels:
        panel_group = etree.Element(q_g)
        panel_group.set("id", f"panel_{panel}")
        for category in categories:
            category_group = etree.SubElement(panel_group, q_g)
            category_group.set("id", f"panel_{panel}_{category}")
            for element in tagged[(panel, category)]:
                category_group.append(element)
        root.append(panel_group)

    tree.write(
        str(path),
        encoding="utf-8",
        xml_declaration=True,
        pretty_print=False,
    )


def save_full_figure(
    fig: plt.Figure,
    stem: Path,
    panels: list[str],
    dpi: int = 260,
) -> None:
    fig.savefig(stem.with_suffix(".svg"), format="svg", facecolor=WHITE)
    fig.savefig(stem.with_suffix(".pdf"), format="pdf", facecolor=WHITE)
    fig.savefig(
        stem.with_suffix(".png"),
        format="png",
        dpi=dpi,
        facecolor=WHITE,
    )
    semanticize_svg(stem.with_suffix(".svg"), panels)


def union_bbox_inches(
    fig: plt.Figure,
    axes: Iterable[plt.Axes],
    pad_x: float = 0.16,
    pad_y: float = 0.12,
) -> Bbox:
    positions = [axis.get_position() for axis in axes]
    x0 = min(position.x0 for position in positions)
    y0 = min(position.y0 for position in positions)
    x1 = max(position.x1 for position in positions)
    y1 = max(position.y1 for position in positions)
    width, height = fig.get_size_inches()
    return Bbox.from_extents(
        max(0, x0 * width - pad_x),
        max(0, y0 * height - pad_y),
        min(width, x1 * width + pad_x),
        min(height, y1 * height + pad_y),
    )


def save_panel_crops(
    fig: plt.Figure,
    panel_axes: dict[str, list[plt.Axes]],
    output_dir: Path,
    stem_prefix: str,
) -> None:
    fig.canvas.draw()
    for panel, axes in panel_axes.items():
        bbox = union_bbox_inches(fig, axes)
        stem = output_dir / f"{stem_prefix}_panel_{panel}"
        fig.savefig(
            stem.with_suffix(".svg"),
            format="svg",
            facecolor=WHITE,
            bbox_inches=bbox,
        )
        fig.savefig(
            stem.with_suffix(".pdf"),
            format="pdf",
            facecolor=WHITE,
            bbox_inches=bbox,
        )
        fig.savefig(
            stem.with_suffix(".png"),
            format="png",
            dpi=240,
            facecolor=WHITE,
            bbox_inches=bbox,
        )


def deterministic_volcano_display(
    data: pd.DataFrame,
    q_column: str,
    gene_column: str,
    seed: int,
    max_background: int = 4500,
) -> pd.DataFrame:
    data = data.copy()
    data[q_column] = pd.to_numeric(data[q_column], errors="coerce")
    data["log2_fold_change"] = pd.to_numeric(
        data["log2_fold_change"], errors="coerce"
    )
    data = data.dropna(subset=[q_column, "log2_fold_change", gene_column])
    retained = (data[q_column] < 0.05) | data[gene_column].isin(GENES)
    foreground = data.loc[retained]
    background = data.loc[~retained]
    if len(background) > max_background:
        background = background.sample(
            n=max_background, random_state=seed, replace=False
        )
    display = pd.concat([background, foreground], ignore_index=True)
    display["display_sampling"] = np.where(
        display[q_column] < 0.05,
        "all_FDR_rows",
        np.where(
            display[gene_column].isin(GENES),
            "all_candidate_rows",
            "deterministic_background_sample",
        ),
    )
    return display


def plot_volcano(
    ax: plt.Axes,
    data: pd.DataFrame,
    panel: str,
    q_column: str,
    gene_column: str = "gene",
    show_legend: bool = False,
    label_n_each_direction: int = 2,
) -> None:
    q_values = np.clip(
        pd.to_numeric(data[q_column], errors="coerce").to_numpy(dtype=float),
        1e-300,
        1,
    )
    log_fc = pd.to_numeric(
        data["log2_fold_change"], errors="coerce"
    ).to_numpy(dtype=float)
    y = -np.log10(q_values)
    significant = q_values < 0.05
    up = significant & (log_fc > 0)
    down = significant & (log_fc < 0)
    background = ~significant

    for name, mask, color, size, zorder in (
        ("background", background, "#C8D0D7", 5, 1),
        ("fdr_down", down, BLUE, 8, 2),
        ("fdr_up", up, ORANGE, 8, 2),
    ):
        collection = ax.scatter(
            log_fc[mask],
            y[mask],
            s=size,
            c=color,
            alpha=0.72,
            linewidths=0,
            rasterized=False,
            zorder=zorder,
        )
        tag(collection, panel, "data", name)

    candidate_mask = data[gene_column].isin(GENES).to_numpy()
    if candidate_mask.any():
        candidate = ax.scatter(
            log_fc[candidate_mask],
            y[candidate_mask],
            s=34,
            facecolors="none",
            edgecolors=INK,
            linewidths=0.9,
            marker="D",
            zorder=4,
        )
        tag(candidate, panel, "data", "candidate_genes")

    threshold = tag(
        ax.axhline(
            -math.log10(0.05),
            color=MUTED,
            linestyle=(0, (3, 2)),
            linewidth=0.8,
            zorder=0,
        ),
        panel,
        "axis",
        "fdr_threshold",
    )
    del threshold
    zero = tag(
        ax.axvline(0, color=INK, linewidth=0.75, zorder=0),
        panel,
        "axis",
        "zero_line",
    )
    del zero

    label_rows = []
    significant_frame = data.loc[significant].copy()
    if not significant_frame.empty:
        for direction in (-1, 1):
            direction_frame = significant_frame.loc[
                np.sign(significant_frame["log2_fold_change"]) == direction
            ].nsmallest(label_n_each_direction, q_column)
            label_rows.append(direction_frame)
    # Candidate genes remain visible as open diamonds, but only receive a text
    # label when they pass the same within-contrast FDR threshold. This avoids
    # dense stacks of labels near y=0 in null candidate-gene panels.
    label_rows.append(
        data.loc[
            data[gene_column].isin(GENES)
            & (pd.to_numeric(data[q_column], errors="coerce") < 0.05)
        ]
    )
    labels = (
        pd.concat(label_rows, ignore_index=True)
        .drop_duplicates(subset=[gene_column])
        .copy()
    )
    labels = labels.sort_values(q_column, ascending=True).reset_index(drop=True)
    side_rank = {-1: 0, 1: 0}
    for index, row in labels.iterrows():
        q_value = max(float(row[q_column]), 1e-300)
        x_value = float(row["log2_fold_change"])
        y_value = -math.log10(q_value)
        side = 1 if x_value >= 0 else -1
        vertical_offset = 4 + 11 * side_rank[side]
        side_rank[side] += 1
        text = tag(
            ax.annotate(
                str(row[gene_column]),
                xy=(x_value, y_value),
                xytext=(4 if x_value >= 0 else -4, vertical_offset),
                textcoords="offset points",
                ha="left" if x_value >= 0 else "right",
                va="bottom",
                fontsize=5.7,
                color=INK,
                clip_on=False,
            ),
            panel,
            "annotations",
            f"gene_label_{index}_{row[gene_column]}",
        )
        del text

    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("−log10 within-contrast FDR")
    finite_y = y[np.isfinite(y)]
    max_y = float(finite_y.max()) if finite_y.size else 1.5
    ax.set_ylim(-0.03 * max(1.0, max_y), max(2.2, 1.12 * max_y))
    ax.margins(x=0.05)
    style_axis(ax, panel, grid_axis="y")
    panel_label(ax, panel)

    if show_legend:
        handles = [
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="none",
                color=ORANGE,
                label="FDR up",
                markersize=4,
            ),
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="none",
                color=BLUE,
                label="FDR down",
                markersize=4,
            ),
            Line2D(
                [0],
                [0],
                marker="D",
                linestyle="none",
                markerfacecolor="none",
                markeredgecolor=INK,
                label="candidate locus gene",
                markersize=4,
            ),
        ]
        legend = ax.legend(
            handles=handles,
            frameon=False,
            loc="upper left",
            borderaxespad=0.2,
        )
        tag_legend(legend, panel, "volcano")


def draw_figure_5() -> tuple[plt.Figure, dict[str, list[plt.Axes]]]:
    dge = read_tsv(RESULTS / "ibdverse_candidate_dge.tsv")
    dge["qvalue_bh_allcelltypes"] = pd.to_numeric(
        dge["qvalue_bh_allcelltypes"], errors="coerce"
    )
    dge["pvalue"] = pd.to_numeric(dge["pvalue"], errors="coerce")
    dge["log2fc"] = pd.to_numeric(dge["log2fc"], errors="coerce")
    dge_sig = dge.loc[
        dge["cohort"].eq("Full")
        & (dge["qvalue_bh_allcelltypes"] < 0.05)
    ].copy()
    dge_sig = (
        dge_sig.sort_values("pvalue")
        .groupby(["gene_symbol", "contrast"], group_keys=False)
        .head(4)
        .reset_index(drop=True)
    )
    dge_sig.to_csv(
        TABLE_SOURCES / "Figure_5A_IBDverse_candidate_DGE.tsv",
        sep="\t",
        index=False,
    )

    sceqtl = read_tsv(RESULTS / "ibdverse_candidate_sceqtl_coloc.tsv")
    interval_support = as_bool(sceqtl["orthogonal_frozen_interval_support"])
    support = sceqtl.loc[interval_support].copy()
    support["PP.H4.abf"] = pd.to_numeric(
        support["PP.H4.abf"], errors="coerce"
    )
    support_summary = pd.DataFrame({"gene_symbol": GENES})
    if not support.empty:
        summarized = (
            support.groupby("gene_symbol")
            .agg(max_PP4=("PP.H4.abf", "max"), n_rows=("PP.H4.abf", "size"))
            .reset_index()
        )
        support_summary = support_summary.merge(
            summarized, how="left", on="gene_symbol"
        )
    support_summary[["max_PP4", "n_rows"]] = support_summary[
        ["max_PP4", "n_rows"]
    ].fillna(0)
    support_summary.to_csv(
        TABLE_SOURCES / "Figure_5B_IBDverse_interval_sc_eQTL.tsv",
        sep="\t",
        index=False,
    )

    bulk = read_tsv(
        RESULTS / "nasal_bulk_all_gene_differential_expression.tsv.gz"
    )
    bulk["q_value_all_genes_within_contrast"] = pd.to_numeric(
        bulk["q_value_all_genes_within_contrast"], errors="coerce"
    )
    bulk["log2_fold_change"] = pd.to_numeric(
        bulk["log2_fold_change"], errors="coerce"
    )
    bulk_specs = {
        "C": ("GSE136825", "CRSwNP_IT_vs_Control_IT", 2026072603),
        "D": ("GSE36830", "CRSsNP_UT_vs_Control_UT", 2026072604),
        "E": ("GSE36830", "CRSwNP_UT_vs_Control_UT", 2026072605),
    }
    bulk_display: dict[str, pd.DataFrame] = {}
    for panel, (dataset, contrast, seed) in bulk_specs.items():
        full = bulk.loc[
            bulk["dataset"].eq(dataset) & bulk["contrast"].eq(contrast)
        ].copy()
        display = deterministic_volcano_display(
            full,
            "q_value_all_genes_within_contrast",
            "gene",
            seed=seed,
        )
        display["full_tested_genes"] = len(full)
        display["full_fdr_genes"] = int(
            (full["q_value_all_genes_within_contrast"] < 0.05).sum()
        )
        bulk_display[panel] = display
        display.to_csv(
            TABLE_SOURCES / f"Figure_5{panel}_bulk_volcano_display.tsv",
            sep="\t",
            index=False,
        )

    sample_expression = read_tsv(
        RESULTS / "nasal_bulk_candidate_sample_expression.tsv"
    )
    sh2b3_expression = sample_expression.loc[
        sample_expression["gene"].eq("SH2B3")
    ].copy()
    sh2b3_expression.to_csv(
        TABLE_SOURCES / "Figure_5F_SH2B3_sample_expression.tsv",
        sep="\t",
        index=False,
    )

    enrichment = read_tsv(
        RESULTS / "cross_organ_transcriptomic_enrichment.tsv"
    )
    enrichment["same_anatomical_site"] = as_bool(
        enrichment["same_anatomical_site"]
    )
    enrichment["family_fdr_concordant"] = as_bool(
        enrichment["family_fdr_concordant"]
    )
    matched = enrichment.loc[enrichment["same_anatomical_site"]].copy()

    def matrix_row_label(row: pd.Series) -> str:
        contrast_label = {
            "CRSwNP_IT_vs_Control_IT": "CRSwNP IT / ctrl",
            "CRSsNP_UT_vs_Control_UT": "CRSsNP UT / ctrl",
            "CRSwNP_UT_vs_CRSsNP_UT": "CRSwNP / CRSsNP UT",
            "CRSwNP_UT_vs_Control_UT": "CRSwNP UT / ctrl",
            "CRSsNP_Eth_vs_Control": "CRSsNP ethmoid / ctrl",
            "CRSwNP_Eth_vs_CRSsNP_Eth": "CRSwNP / CRSsNP ethmoid",
            "CRSwNP_Eth_vs_Control": "CRSwNP ethmoid / ctrl",
        }.get(str(row["contrast"]), compact_contrast(row["contrast"]))
        if row["modality"] == "nasal_bulk":
            dataset = str(row["dataset"]).replace("GSE", "")
            return f"Bulk {dataset} · {contrast_label}"
        prefix = "Epi" if row["compartment"] == "epithelial" else "Imm"
        return f"{prefix} · {contrast_label}"

    matched["matrix_row"] = matched.apply(matrix_row_label, axis=1)
    pass_matrix = (
        matched.groupby(
            ["matrix_row", "modality", "compartment", "dataset", "contrast", "signature_name"],
            dropna=False,
        )
        .agg(
            n_tests=("family_fdr_concordant", "size"),
            n_family_fdr_pass=("family_fdr_concordant", "sum"),
        )
        .reset_index()
    )
    pass_matrix["pass_rate"] = (
        pass_matrix["n_family_fdr_pass"] / pass_matrix["n_tests"]
    )
    pass_matrix.to_csv(
        TABLE_SOURCES / "Figure_5G_cross_modal_signature_breadth.tsv",
        sep="\t",
        index=False,
    )

    figure = plt.figure(figsize=(16.0, 11.8))
    grid = figure.add_gridspec(
        3,
        6,
        height_ratios=[0.95, 1.0, 1.28],
        hspace=0.72,
        wspace=0.88,
        left=0.135,
        right=0.985,
        top=0.97,
        bottom=0.085,
    )
    ax_a = figure.add_subplot(grid[0, 0:4])
    ax_b = figure.add_subplot(grid[0, 4:6])
    ax_c = figure.add_subplot(grid[1, 0:2])
    ax_d = figure.add_subplot(grid[1, 2:4])
    ax_e = figure.add_subplot(grid[1, 4:6])
    subgrid_f = grid[2, 0:2].subgridspec(1, 2, wspace=0.26)
    ax_f1 = figure.add_subplot(subgrid_f[0, 0])
    ax_f2 = figure.add_subplot(subgrid_f[0, 1], sharey=ax_f1)
    ax_g = figure.add_subplot(grid[2, 3:6])

    # A: intestinal candidate differential-expression support.
    a_data = dge_sig.sort_values(
        ["gene_symbol", "log2fc", "cell_label"]
    ).reset_index(drop=True)
    contrast_short = {
        "CD_inflamed_vs_healthy": "active CD",
        "CD_uninflamed_vs_healthy": "uninflamed CD",
    }
    cell_short = (
        a_data["cell_label"]
        .astype(str)
        .str.replace("_", " ", regex=False)
        .str.replace("plus", "+", regex=False)
        .str.replace("B cells memory FCRL2+", "memory B FCRL2+", regex=False)
        .str.replace("Plasma B cell XBP1CD38++++", "plasma B XBP1+CD38hi", regex=False)
        .str.replace("Macrophages CCL34+ CXCL910+", "macrophage CCL3/4+ CXCL9/10+", regex=False)
        .str.replace("T cells CD4+ ", "CD4 ", regex=False)
    )
    a_data["row_label"] = (
        a_data["gene_symbol"].astype(str)
        + " · "
        + a_data["contrast"].map(contrast_short).fillna(a_data["contrast"])
        + " · "
        + cell_short
    )
    a_data["row_label"] = a_data["row_label"].map(
        lambda value: "\n".join(textwrap.wrap(value, width=43))
    )
    y_positions = np.arange(len(a_data))[::-1]
    a_colors = plt.get_cmap("RdBu_r")(
        mcolors.TwoSlopeNorm(vmin=-0.85, vcenter=0, vmax=0.35)(
            a_data["log2fc"].to_numpy(dtype=float)
        )
    )
    a_sizes = 22 + 18 * np.clip(
        -np.log10(
            np.clip(
                a_data["qvalue_bh_allcelltypes"].to_numpy(dtype=float),
                1e-8,
                1,
            )
        ),
        0,
        8,
    )
    scatter_a = ax_a.scatter(
        a_data["log2fc"],
        y_positions,
        s=a_sizes,
        c=a_colors,
        edgecolors=WHITE,
        linewidths=0.45,
        zorder=3,
    )
    tag(scatter_a, "A", "data", "candidate_DGE_rows")
    tag(
        ax_a.axvline(0, color=INK, linewidth=0.75),
        "A",
        "axis",
        "zero_line",
    )
    ax_a.set_yticks(y_positions)
    ax_a.set_yticklabels(a_data["row_label"])
    ax_a.set_xlabel("IBDverse log2 fold change")
    ax_a.set_ylabel("")
    style_axis(ax_a, "A", grid_axis="x")
    panel_label(ax_a, "A", x=-0.055)
    panel_descriptor(ax_a, "A", "IBDverse · full cohort")

    # B: interval-matched single-cell eQTL colocalization.
    x_b = np.arange(len(GENES))
    bars = ax_b.bar(
        x_b,
        support_summary.set_index("gene_symbol").loc[GENES, "max_PP4"],
        color=[GENE_COLORS[gene] for gene in GENES],
        edgecolor=INK,
        linewidth=0.55,
        width=0.68,
        zorder=2,
    )
    for index, bar in enumerate(bars):
        tag(bar, "B", "data", f"PP4_bar_{GENES[index]}")
    tag(
        ax_b.axhline(
            0.8,
            color=RED,
            linewidth=0.8,
            linestyle=(0, (2, 2)),
        ),
        "B",
        "axis",
        "PP4_threshold",
    )
    summary_indexed = support_summary.set_index("gene_symbol")
    for index, gene in enumerate(GENES):
        value = float(summary_indexed.loc[gene, "max_PP4"])
        n_rows = int(summary_indexed.loc[gene, "n_rows"])
        tag(
            ax_b.text(
                index,
                min(1.01, value + 0.035),
                f"n={n_rows}",
                ha="center",
                va="bottom",
                fontsize=6.2,
                color=INK,
            ),
            "B",
            "annotations",
            f"row_count_{gene}",
        )
    ax_b.set_xticks(x_b)
    ax_b.set_xticklabels(GENES)
    ax_b.set_ylim(0, 1.08)
    ax_b.set_ylabel("Maximum interval-matched PP4")
    style_axis(ax_b, "B", grid_axis="y")
    panel_label(ax_b, "B")
    panel_descriptor(ax_b, "B", "IBDverse sc-eQTL · interval-matched")

    # C-E: genome-wide nasal bulk differential-expression landscapes.
    for panel, axis in zip(("C", "D", "E"), (ax_c, ax_d, ax_e)):
        plot_volcano(
            axis,
            bulk_display[panel],
            panel,
            "q_value_all_genes_within_contrast",
            show_legend=(panel == "C"),
        )
    panel_descriptor(ax_c, "C", "GSE136825 · CRSwNP IT vs control IT")
    panel_descriptor(ax_d, "D", "GSE36830 · CRSsNP UT vs control UT")
    panel_descriptor(ax_e, "E", "GSE36830 · CRSwNP UT vs control UT")

    # F: sample-level SH2B3 expression in two cohorts with stored values.
    f_specs = [
        (
            ax_f1,
            "GSE36830",
            ["Control_UT", "CRSsNP_UT", "CRSwNP_UT", "CRSwNP_polyp"],
        ),
        (
            ax_f2,
            "GSE179265",
            ["Control_UT", "CRSwNP_NP"],
        ),
    ]
    group_colors = {
        "Control_UT": "#AAB4BD",
        "CRSsNP_UT": BLUE,
        "CRSwNP_UT": PURPLE,
        "CRSwNP_polyp": ORANGE,
        "CRSwNP_NP": ORANGE,
    }
    display_group_labels = {
        "Control_UT": "Control\nmucosa",
        "CRSsNP_UT": "CRSsNP\nmucosa",
        "CRSwNP_UT": "CRSwNP\nmucosa",
        "CRSwNP_polyp": "CRSwNP\npolyp",
        "CRSwNP_NP": "CRSwNP\npolyp",
    }
    rng = np.random.default_rng(2026072606)
    for facet_index, (axis, dataset, groups) in enumerate(f_specs):
        subset = sh2b3_expression.loc[
            sh2b3_expression["dataset"].eq(dataset)
            & sh2b3_expression["group"].isin(groups)
        ].copy()
        values = [
            pd.to_numeric(
                subset.loc[subset["group"].eq(group), "log2_expression"],
                errors="coerce",
            )
            .dropna()
            .to_numpy()
            for group in groups
        ]
        box = axis.boxplot(
            values,
            positions=np.arange(len(groups)),
            widths=0.58,
            patch_artist=True,
            showfliers=False,
            medianprops={"color": INK, "linewidth": 1.0},
            whiskerprops={"color": INK, "linewidth": 0.7},
            capprops={"color": INK, "linewidth": 0.7},
            boxprops={"edgecolor": INK, "linewidth": 0.7},
        )
        for index, patch in enumerate(box["boxes"]):
            patch.set_facecolor(
                mcolors.to_rgba(group_colors[groups[index]], 0.24)
            )
            tag(patch, "F", "data", f"{dataset}_box_{groups[index]}")
        for key in ("medians", "whiskers", "caps"):
            for index, artist in enumerate(box[key]):
                tag(artist, "F", "data", f"{dataset}_{key}_{index}")
        for group_index, (group, group_values) in enumerate(zip(groups, values)):
            jitter = rng.uniform(-0.16, 0.16, size=len(group_values))
            points = axis.scatter(
                group_index + jitter,
                group_values,
                s=10,
                color=group_colors[group],
                alpha=0.78,
                edgecolors=WHITE,
                linewidths=0.25,
                zorder=3,
            )
            tag(points, "F", "data", f"{dataset}_points_{group}")
        axis.set_xticks(np.arange(len(groups)))
        axis.set_xticklabels(
            [display_group_labels[group] for group in groups],
            rotation=0,
        )
        axis.set_xlabel(dataset)
        if facet_index == 0:
            axis.set_ylabel("Normalized SH2B3 expression")
            panel_label(axis, "F", x=-0.16)
            panel_descriptor(axis, "F", "SH2B3 sample expression")
        else:
            axis.tick_params(labelleft=False)
            axis.set_ylabel("")
        style_axis(
            axis,
            "F",
            grid_axis="y",
            tag_prefix=f"facet_{facet_index}_",
        )

    # G: same-site cross-modal signature breadth.
    signature_order = [
        "inflamed_CD__epithelial__up",
        "inflamed_CD__epithelial__down",
        "inflamed_CD__immune__up",
        "inflamed_CD__immune__down",
        "uninflamed_CD__epithelial__up",
        "uninflamed_CD__epithelial__down",
        "uninflamed_CD__immune__up",
        "uninflamed_CD__immune__down",
    ]
    signature_labels = [
        "Active\nEpi ↑",
        "Active\nEpi ↓",
        "Active\nImm ↑",
        "Active\nImm ↓",
        "Uninflamed\nEpi ↑",
        "Uninflamed\nEpi ↓",
        "Uninflamed\nImm ↑",
        "Uninflamed\nImm ↓",
    ]
    row_order = []
    for modality in ("nasal_bulk", "nasal_single_cell_pseudobulk"):
        modality_rows = pass_matrix.loc[pass_matrix["modality"].eq(modality)]
        for compartment in (
            ["epithelial"]
            if modality == "nasal_bulk"
            else ["epithelial", "immune"]
        ):
            compartment_rows = modality_rows.loc[
                modality_rows["compartment"].eq(compartment)
            ]
            candidates = (
                compartment_rows[
                    ["matrix_row", "dataset", "contrast"]
                ]
                .drop_duplicates()
                .sort_values(["dataset", "contrast"])
            )
            for row_label in candidates["matrix_row"]:
                if row_label not in row_order:
                    row_order.append(row_label)
    # Ensure all rows, including bulk rows represented only by immune signatures.
    for row_label in pass_matrix["matrix_row"]:
        if row_label not in row_order:
            row_order.append(row_label)

    x_positions = {signature: index for index, signature in enumerate(signature_order)}
    y_positions_g = {
        row_label: len(row_order) - 1 - index
        for index, row_label in enumerate(row_order)
    }
    pass_cmap = mcolors.LinearSegmentedColormap.from_list(
        "pass_rate", ["#EDF2F4", "#9CC8B2", "#238B45"]
    )
    pass_norm = mcolors.Normalize(0, 1)
    for index, row in pass_matrix.iterrows():
        if row["signature_name"] not in x_positions:
            continue
        x_value = x_positions[row["signature_name"]]
        y_value = y_positions_g[row["matrix_row"]]
        rate = float(row["pass_rate"])
        n_tests = int(row["n_tests"])
        n_pass = int(row["n_family_fdr_pass"])
        point = ax_g.scatter(
            x_value,
            y_value,
            s=115 + min(n_tests, 15) * 8,
            color=pass_cmap(pass_norm(rate)),
            edgecolor=INK if n_pass > 0 else "#B8C1C8",
            linewidth=0.65,
            zorder=2,
        )
        tag(point, "G", "data", f"bubble_{index}")
        tag(
            ax_g.text(
                x_value,
                y_value,
                f"{n_pass}/{n_tests}",
                ha="center",
                va="center",
                fontsize=5.4,
                fontweight="bold",
                color=WHITE if rate >= 0.62 else INK,
                zorder=3,
            ),
            "G",
            "annotations",
            f"count_{index}",
        )
    ax_g.set_xticks(range(len(signature_order)))
    ax_g.set_xticklabels(signature_labels, rotation=27, ha="right")
    ax_g.set_yticks(
        [y_positions_g[row_label] for row_label in row_order]
    )
    ax_g.set_yticklabels(row_order)
    ax_g.set_xlim(-0.7, len(signature_order) - 0.3)
    ax_g.set_ylim(-0.7, len(row_order) - 0.3)
    ax_g.set_xlabel("")
    ax_g.set_ylabel("")
    style_axis(ax_g, "G", grid_axis=None)
    ax_g.spines["left"].set_visible(False)
    ax_g.spines["bottom"].set_visible(False)
    ax_g.tick_params(length=0)
    panel_label(ax_g, "G", x=-0.16)
    panel_descriptor(
        ax_g,
        "G",
        "Same-site cross-modal signature enrichment",
        y=1.03,
    )
    colorbar_axis = ax_g.inset_axes([0.78, 1.015, 0.22, 0.032])
    scalar = mpl.cm.ScalarMappable(norm=pass_norm, cmap=pass_cmap)
    colorbar = figure.colorbar(
        scalar,
        cax=colorbar_axis,
        orientation="horizontal",
        ticks=[0, 0.5, 1],
    )
    force_vector_colorbar(colorbar)
    colorbar.set_label("Family-FDR pass rate", fontsize=6.2, labelpad=1)
    colorbar.ax.tick_params(labelsize=5.8, length=2)
    tag(colorbar.outline, "G", "legend", "pass_rate_colorbar")
    tag(colorbar.ax.xaxis.label, "G", "legend", "pass_rate_label")
    for index, tick in enumerate(colorbar.ax.get_xticklabels()):
        tag(tick, "G", "legend", f"pass_rate_tick_{index}")

    panel_axes = {
        "A": [ax_a],
        "B": [ax_b],
        "C": [ax_c],
        "D": [ax_d],
        "E": [ax_e],
        "F": [ax_f1, ax_f2],
        "G": [ax_g, colorbar_axis],
    }
    return figure, panel_axes


def abbreviated_celltype(value: str) -> str:
    mapping = {
        "FOXJ1low Ciliated cells": "FOXJ1low ciliated",
        "Intermediate ciliated cells": "Intermediate ciliated",
        "Cycling basal cells": "Cycling basal",
        "Deuterosomal cells": "Deuterosomal",
        "Mono/Macrophages": "Mono/macrophages",
        "Regulatory T cells": "Treg",
    }
    return mapping.get(value, value)


def plot_umap(
    ax: plt.Axes,
    data: pd.DataFrame,
    panel: str,
    palette_name: str,
) -> None:
    celltypes = list(
        data.groupby("celltype")
        .size()
        .sort_values(ascending=False)
        .index
    )
    cmap = plt.get_cmap(palette_name)
    colors = {
        celltype: cmap(index / max(1, len(celltypes) - 1))
        for index, celltype in enumerate(celltypes)
    }
    for index, celltype in enumerate(celltypes):
        subset = data.loc[data["celltype"].eq(celltype)]
        points = ax.scatter(
            subset["UMAP_1"],
            subset["UMAP_2"],
            s=2.0,
            color=colors[celltype],
            alpha=0.72,
            linewidths=0,
            rasterized=False,
            zorder=1,
        )
        tag(points, panel, "data", f"umap_{index}_{celltype}")
        center_x = float(subset["UMAP_1"].median())
        center_y = float(subset["UMAP_2"].median())
        tag(
            ax.text(
                center_x,
                center_y,
                abbreviated_celltype(celltype),
                ha="center",
                va="center",
                fontsize=5.7,
                color=INK,
                zorder=3,
            ),
            panel,
            "labels",
            f"centroid_label_{index}_{celltype}",
        )
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    for spine in ax.spines.values():
        spine.set_visible(False)
    tag(ax.xaxis.label, panel, "axis", "umap_x_axis")
    tag(ax.yaxis.label, panel, "axis", "umap_y_axis")
    panel_label(ax, panel, x=-0.04)


def draw_figure_6() -> tuple[plt.Figure, dict[str, list[plt.Axes]]]:
    ep_umap = read_tsv(
        SC_SOURCE / "nasal_sc_epithelial_umap_display.tsv.gz"
    )
    im_umap = read_tsv(
        SC_SOURCE / "nasal_sc_immune_umap_display.tsv.gz"
    )
    dot = read_tsv(SC_SOURCE / "nasal_sc_candidate_dotplot.tsv")
    ep_umap.to_csv(
        TABLE_SOURCES / "Figure_6A_epithelial_UMAP_display.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    im_umap.to_csv(
        TABLE_SOURCES / "Figure_6B_immune_UMAP_display.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    dot.to_csv(
        TABLE_SOURCES / "Figure_6C_candidate_gene_dotplot.tsv",
        sep="\t",
        index=False,
    )

    epithelial_de = read_tsv(
        RESULTS / "nasal_epithelial_genomewide_pseudobulk_de.tsv.gz"
    )
    immune_de = read_tsv(
        RESULTS / "nasal_immune_genomewide_pseudobulk_de.tsv.gz"
    )
    sc_specs = {
        "D": (
            epithelial_de,
            "Basal cells",
            "CRSwNP_Eth_vs_Control",
            2026072607,
        ),
        "E": (
            immune_de,
            "CD8_Trm_ITGA1",
            "CRSwNP_Eth_vs_Control",
            2026072608,
        ),
    }
    sc_display: dict[str, pd.DataFrame] = {}
    for panel, (frame, celltype, contrast, seed) in sc_specs.items():
        subset = frame.loc[
            frame["celltype"].eq(celltype)
            & frame["contrast"].eq(contrast)
        ].copy()
        display = deterministic_volcano_display(
            subset,
            "q_value_bh_within_celltype_contrast",
            "gene",
            seed=seed,
            max_background=5000,
        )
        display["full_tested_genes"] = len(subset)
        display["full_fdr_genes"] = int(
            (
                pd.to_numeric(
                    subset["q_value_bh_within_celltype_contrast"],
                    errors="coerce",
                )
                < 0.05
            ).sum()
        )
        display["selected_celltype"] = celltype
        display["selected_contrast"] = contrast
        sc_display[panel] = display
        display.to_csv(
            TABLE_SOURCES / f"Figure_6{panel}_pseudobulk_volcano_display.tsv",
            sep="\t",
            index=False,
        )

    figure = plt.figure(figsize=(14.8, 9.4))
    grid = figure.add_gridspec(
        2,
        3,
        width_ratios=[1.03, 1.03, 1.10],
        height_ratios=[1.0, 0.92],
        hspace=0.46,
        wspace=0.38,
        left=0.045,
        right=0.985,
        top=0.945,
        bottom=0.09,
    )
    ax_a = figure.add_subplot(grid[0, 0])
    ax_b = figure.add_subplot(grid[0, 1])
    ax_c = figure.add_subplot(grid[:, 2])
    ax_d = figure.add_subplot(grid[1, 0])
    ax_e = figure.add_subplot(grid[1, 1])

    plot_umap(ax_a, ep_umap, "A", "turbo")
    plot_umap(ax_b, im_umap, "B", "gist_rainbow")
    panel_descriptor(
        ax_a,
        "A",
        "Liao et al. 2025 nasal atlas · epithelial · 21,833 cells",
    )
    panel_descriptor(
        ax_b,
        "B",
        "Liao et al. 2025 nasal atlas · immune · 32,775 cells",
    )

    # C: descriptive cellular localization of four candidate genes.
    dot = dot.copy()
    dot["mean_linear_normalized"] = pd.to_numeric(
        dot["mean_linear_normalized"], errors="coerce"
    )
    dot["percent_expressing"] = pd.to_numeric(
        dot["percent_expressing"], errors="coerce"
    )
    dot["log_mean"] = np.log1p(dot["mean_linear_normalized"])
    dot["expression_z"] = dot.groupby("gene")["log_mean"].transform(
        lambda values: (
            (values - values.mean()) / values.std(ddof=0)
            if values.std(ddof=0) > 0
            else values * 0
        )
    )
    epithelial_order = [
        "Basal cells",
        "Cycling basal cells",
        "Suprabasal cells",
        "Secretory cells",
        "Goblet cells",
        "Mucous cell",
        "Serous cells",
        "MUC5B+ Serous cells",
        "Ciliated cells",
        "FOXJ1low Ciliated cells",
        "Intermediate ciliated cells",
        "Deuterosomal cells",
        "Ionocytes",
        "Tuft cells",
    ]
    immune_order = [
        "Naive T cells",
        "T cells",
        "CD8 T cells",
        "Regulatory T cells",
        "γδ T cells",
        "NK cells",
        "NKT cells",
        "B cells",
        "Plasma cells",
        "Mono/Macrophages",
        "Macrophages",
        "Neutrophils",
        "pDCs",
        "Mast cells",
    ]
    available_ep = [
        value
        for value in epithelial_order
        if value in set(dot.loc[dot["compartment"].eq("epithelial"), "celltype"])
    ]
    available_im = [
        value
        for value in immune_order
        if value in set(dot.loc[dot["compartment"].eq("immune"), "celltype"])
    ]
    celltype_order = available_ep + available_im
    y_map = {
        celltype: len(celltype_order) - 1 - index
        for index, celltype in enumerate(celltype_order)
    }
    x_map = {gene: index for index, gene in enumerate(GENES)}
    cmap_c = plt.get_cmap("RdBu_r")
    norm_c = mcolors.TwoSlopeNorm(vmin=-1.8, vcenter=0, vmax=1.8)
    for index, row in dot.iterrows():
        if row["celltype"] not in y_map or row["gene"] not in x_map:
            continue
        size = 9 + 1.9 * max(0, float(row["percent_expressing"]))
        point = ax_c.scatter(
            x_map[row["gene"]],
            y_map[row["celltype"]],
            s=size,
            color=cmap_c(norm_c(float(row["expression_z"]))),
            edgecolor=INK,
            linewidth=0.25,
            zorder=2,
        )
        tag(point, "C", "data", f"dot_{index}")
    boundary_y = len(available_im) - 0.5
    tag(
        ax_c.axhline(boundary_y, color=INK, linewidth=0.8),
        "C",
        "axis",
        "compartment_boundary",
    )
    ax_c.set_xticks(range(len(GENES)))
    ax_c.set_xticklabels(GENES)
    ax_c.set_yticks([y_map[value] for value in celltype_order])
    prefixed_labels = [
        ("E · " if value in available_ep else "I · ") + value
        for value in celltype_order
    ]
    ax_c.set_yticklabels(prefixed_labels)
    ax_c.set_xlim(-0.6, len(GENES) - 0.4)
    ax_c.set_ylim(-0.7, len(celltype_order) - 0.3)
    ax_c.tick_params(length=0)
    style_axis(ax_c, "C", grid_axis=None)
    ax_c.spines["left"].set_visible(False)
    ax_c.spines["bottom"].set_visible(False)
    panel_label(ax_c, "C", x=-0.23, y=1.01)
    panel_descriptor(
        ax_c,
        "C",
        "Liao et al. 2025 nasal atlas · candidate-gene localization",
        y=1.01,
    )
    colorbar_axis = ax_c.inset_axes([0.10, 0.972, 0.50, 0.022])
    scalar = mpl.cm.ScalarMappable(norm=norm_c, cmap=cmap_c)
    colorbar = figure.colorbar(
        scalar,
        cax=colorbar_axis,
        orientation="horizontal",
        ticks=[-1.5, 0, 1.5],
    )
    force_vector_colorbar(colorbar)
    colorbar.set_label(
        "Within-gene mean-expression z score",
        fontsize=6.0,
        labelpad=1,
    )
    colorbar.ax.tick_params(labelsize=5.5, length=2)
    tag(colorbar.outline, "C", "legend", "expression_colorbar")
    tag(colorbar.ax.xaxis.label, "C", "legend", "expression_colorbar_label")
    for index, tick in enumerate(colorbar.ax.get_xticklabels()):
        tag(tick, "C", "legend", f"expression_colorbar_tick_{index}")
    size_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markerfacecolor="#B8CAD8",
            markeredgecolor=INK,
            markeredgewidth=0.25,
            markersize=math.sqrt(9 + 1.9 * value),
            label=f"{value}%",
        )
        for value in (10, 40, 70)
    ]
    size_legend = ax_c.legend(
        handles=size_handles,
        title="Expressing cells",
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.06),
        ncol=3,
        handletextpad=0.4,
        columnspacing=0.8,
    )
    size_legend.get_title().set_fontsize(6.2)
    tag(size_legend.get_title(), "C", "legend", "size_legend_title")
    tag_legend(size_legend, "C", "size")

    plot_volcano(
        ax_d,
        sc_display["D"],
        "D",
        "q_value_bh_within_celltype_contrast",
        show_legend=True,
        label_n_each_direction=2,
    )
    plot_volcano(
        ax_e,
        sc_display["E"],
        "E",
        "q_value_bh_within_celltype_contrast",
        show_legend=False,
        label_n_each_direction=2,
    )
    panel_descriptor(
        ax_d,
        "D",
        "Basal cells · CRSwNP ethmoid vs control",
    )
    panel_descriptor(
        ax_e,
        "E",
        "CD8 Trm ITGA1 · CRSwNP ethmoid vs control",
    )

    panel_axes = {
        "A": [ax_a],
        "B": [ax_b],
        "C": [ax_c, colorbar_axis],
        "D": [ax_d],
        "E": [ax_e],
    }
    return figure, panel_axes


def main() -> None:
    figure_5, panel_axes_5 = draw_figure_5()
    save_panel_crops(
        figure_5,
        panel_axes_5,
        PANEL_5,
        "Figure_5_v2",
    )
    save_full_figure(
        figure_5,
        FIGURES / "Figure_5_orthogonal_bulk_transcriptomics_v2",
        list(panel_axes_5),
    )
    plt.close(figure_5)

    figure_6, panel_axes_6 = draw_figure_6()
    save_panel_crops(
        figure_6,
        panel_axes_6,
        PANEL_6,
        "Figure_6_v2",
    )
    save_full_figure(
        figure_6,
        FIGURES / "Figure_6_nasal_single_cell_atlas_v2",
        list(panel_axes_6),
    )
    plt.close(figure_6)

    print(
        "Created journal-style editable Figures 5 and 6 with "
        "bulk volcano/sample panels and real nasal single-cell UMAPs."
    )


if __name__ == "__main__":
    main()
