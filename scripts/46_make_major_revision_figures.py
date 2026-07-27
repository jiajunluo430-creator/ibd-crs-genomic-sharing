#!/usr/bin/env python3
"""Build revised main Figures 5–6 and transcriptomic supplementary figures."""

from __future__ import annotations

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
from matplotlib import colors as mcolors
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
EXPECTED_ROOT = Path(
    r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP"
).resolve()
if ROOT != EXPECTED_ROOT or str(ROOT).lower().startswith("d:\\"):
    raise RuntimeError("Refusing to write outside the frozen F-drive root")

base_path = ROOT / "scripts" / "43_make_journal_style_transcriptomic_figures.py"
spec = importlib.util.spec_from_file_location("journal_figures_base", base_path)
if spec is None or spec.loader is None:
    raise RuntimeError("Could not load the established figure-style module")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

RESULTS = ROOT / "results"
TABLES = ROOT / "tables"
FIGURES = ROOT / "figures"
TABLE_SOURCES = TABLES / "figure_sources"
PANEL_5 = FIGURES / "panels" / "Figure_5_revision"
PANEL_6 = FIGURES / "panels" / "Figure_6_revision"
PANEL_S4 = FIGURES / "panels" / "Figure_S4_bulk_landscapes"
PANEL_S5 = FIGURES / "panels" / "Figure_S5_single_cell_atlas"
for directory in (
    FIGURES,
    TABLE_SOURCES,
    PANEL_5,
    PANEL_6,
    PANEL_S4,
    PANEL_S5,
):
    directory.mkdir(parents=True, exist_ok=True)

INK = base.INK
MUTED = base.MUTED
GRID = base.GRID
LIGHT = base.LIGHT
BLUE = base.BLUE
BLUE_DARK = base.BLUE_DARK
ORANGE = base.ORANGE
ORANGE_DARK = base.ORANGE_DARK
PURPLE = base.PURPLE
GREEN = base.GREEN
RED = base.RED
GRAY = base.GRAY
WHITE = base.WHITE
GENES = base.GENES
GENE_COLORS = base.GENE_COLORS


def read_tsv(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(path)
    return pd.read_csv(path, sep="\t")


def export_figure(
    figure: plt.Figure,
    panel_axes: dict[str, list[plt.Axes]],
    panel_dir: Path,
    panel_stem: str,
    figure_stem: Path,
) -> None:
    base.save_panel_crops(
        figure,
        panel_axes,
        panel_dir,
        panel_stem,
    )
    for panel in panel_axes:
        panel_svg = panel_dir / f"{panel_stem}_panel_{panel}.svg"
        base.semanticize_svg(panel_svg, [panel])
    base.save_full_figure(
        figure,
        figure_stem,
        list(panel_axes),
    )


def prepare_intestinal_dge() -> pd.DataFrame:
    dge = read_tsv(RESULTS / "ibdverse_candidate_dge.tsv")
    for column in ("qvalue_bh_allcelltypes", "pvalue", "log2fc"):
        dge[column] = pd.to_numeric(dge[column], errors="coerce")
    selected = dge.loc[
        dge["cohort"].eq("Full")
        & (dge["qvalue_bh_allcelltypes"] < 0.05)
    ].copy()
    selected = (
        selected.sort_values("pvalue")
        .groupby(["gene_symbol", "contrast"], group_keys=False)
        .head(4)
        .reset_index(drop=True)
    )
    selected.to_csv(
        TABLE_SOURCES / "Figure_5A_IBDverse_candidate_DGE_revision.tsv",
        sep="\t",
        index=False,
    )
    return selected


def plot_intestinal_dge(
    axis: plt.Axes,
    data: pd.DataFrame,
    panel: str,
) -> None:
    data = data.sort_values(
        ["gene_symbol", "log2fc", "cell_label"]
    ).reset_index(drop=True)
    contrast_short = {
        "CD_inflamed_vs_healthy": "active CD",
        "CD_uninflamed_vs_healthy": "uninflamed CD",
    }
    cell_short = (
        data["cell_label"]
        .astype(str)
        .str.replace("_", " ", regex=False)
        .str.replace("plus", "+", regex=False)
        .str.replace(
            "B cells memory FCRL2+",
            "memory B FCRL2+",
            regex=False,
        )
        .str.replace(
            "Plasma B cell XBP1CD38++++",
            "plasma B XBP1+CD38hi",
            regex=False,
        )
        .str.replace(
            "Macrophages CCL34+ CXCL910+",
            "macrophage CCL3/4+ CXCL9/10+",
            regex=False,
        )
        .str.replace("T cells CD4+ ", "CD4 ", regex=False)
    )
    data["row_label"] = (
        data["gene_symbol"].astype(str)
        + " · "
        + data["contrast"].map(contrast_short).fillna(data["contrast"])
        + " · "
        + cell_short
    )
    data["row_label"] = data["row_label"].map(
        lambda value: "\n".join(textwrap.wrap(value, width=48))
    )
    y = np.arange(len(data))[::-1]
    color_values = plt.get_cmap("RdBu_r")(
        mcolors.TwoSlopeNorm(vmin=-0.85, vcenter=0, vmax=0.35)(
            data["log2fc"].to_numpy(dtype=float)
        )
    )
    sizes = 22 + 18 * np.clip(
        -np.log10(
            np.clip(
                data["qvalue_bh_allcelltypes"].to_numpy(dtype=float),
                1e-8,
                1,
            )
        ),
        0,
        8,
    )
    points = axis.scatter(
        data["log2fc"],
        y,
        s=sizes,
        c=color_values,
        edgecolors=WHITE,
        linewidths=0.45,
        zorder=3,
    )
    base.tag(points, panel, "data", "candidate_DGE_rows")
    base.tag(
        axis.axvline(0, color=INK, linewidth=0.75),
        panel,
        "axis",
        "zero_line",
    )
    axis.set_yticks(y)
    axis.set_yticklabels(data["row_label"])
    axis.set_xlabel("IBDverse log2 fold change")
    axis.set_ylabel("")
    base.style_axis(axis, panel, grid_axis="x")
    base.panel_label(axis, panel, x=-0.055)
    base.panel_descriptor(
        axis,
        panel,
        "IBDverse · full cohort differential expression",
    )


def prepare_zfp90_eqtl() -> pd.DataFrame:
    data = read_tsv(RESULTS / "ibdverse_candidate_sceqtl_coloc.tsv")
    supported = data.loc[
        base.as_bool(data["orthogonal_frozen_interval_support"])
        & data["gene_symbol"].eq("ZFP90")
    ].copy()
    supported["PP.H4.abf"] = pd.to_numeric(
        supported["PP.H4.abf"],
        errors="coerce",
    )
    if len(supported) != 113:
        raise RuntimeError(
            f"Expected 113 eGene-matched ZFP90 rows, found {len(supported)}"
        )
    if not supported["phenotype_id"].eq("ENSG00000184939").all():
        raise RuntimeError("ZFP90 eGene Ensembl identifier mismatch")
    supported.to_csv(
        TABLE_SOURCES / "Figure_5B_ZFP90_eGene_matched_sc_eQTL.tsv",
        sep="\t",
        index=False,
    )
    return supported


def plot_zfp90_eqtl(
    axis: plt.Axes,
    data: pd.DataFrame,
    panel: str,
) -> None:
    tissue_order = [
        value
        for value in (
            "cross_tissue",
            "terminal_ileum",
            "rectum",
            "blood",
        )
        if value in set(data["tissue"])
    ]
    tissue_colors = {
        "cross_tissue": PURPLE,
        "terminal_ileum": GREEN,
        "rectum": ORANGE,
        "blood": BLUE,
    }
    rng = np.random.default_rng(20260726051)
    for index, tissue in enumerate(tissue_order):
        values = (
            data.loc[data["tissue"].eq(tissue), "PP.H4.abf"]
            .dropna()
            .to_numpy(dtype=float)
        )
        jitter = rng.uniform(-0.17, 0.17, len(values))
        points = axis.scatter(
            index + jitter,
            values,
            s=13,
            color=mcolors.to_rgba(tissue_colors[tissue], 0.62),
            edgecolors=WHITE,
            linewidths=0.25,
            zorder=2,
        )
        base.tag(points, panel, "data", f"{tissue}_rows")
        median = float(np.median(values))
        line = axis.plot(
            [index - 0.22, index + 0.22],
            [median, median],
            color=INK,
            linewidth=1.2,
            zorder=3,
        )[0]
        base.tag(line, panel, "data", f"{tissue}_median")
        label = axis.text(
            index,
            0.939,
            f"n={len(values)}",
            ha="center",
            va="bottom",
            fontsize=6.1,
            color=INK,
        )
        base.tag(label, panel, "annotations", f"{tissue}_count")
    threshold = axis.axhline(
        0.8,
        color=RED,
        linewidth=0.8,
        linestyle=(0, (2, 2)),
    )
    base.tag(threshold, panel, "axis", "PP4_threshold")
    axis.set_xticks(range(len(tissue_order)))
    axis.set_xticklabels(
        [value.replace("_", "\n") for value in tissue_order]
    )
    axis.set_ylim(0.79, 0.95)
    axis.set_ylabel("Single-cell eQTL colocalization PP4")
    axis.set_xlabel("")
    base.style_axis(axis, panel, grid_axis="y")
    base.panel_label(axis, panel, x=-0.13)
    base.panel_descriptor(
        axis,
        panel,
        "IBDverse · ZFP90 eGene-matched rows",
    )


def prepare_chr16_interval_genes() -> pd.DataFrame:
    genes = read_tsv(TABLES / "Table_S12_full_interval_genes_grch37.tsv")
    selected = genes.loc[
        genes["interval_id"].eq("L4_chr16_68069645_69091230")
        & genes["gene_biotype"].eq("protein_coding")
    ].copy()
    selected = selected.sort_values(
        ["gene_start_grch37", "gene_end_grch37", "gene_symbol"]
    )
    selected.to_csv(
        TABLE_SOURCES / "Figure_5C_chr16_protein_coding_genes.tsv",
        sep="\t",
        index=False,
    )
    if not {"ZFP90", "CDH1"}.issubset(set(selected["gene_symbol"])):
        raise RuntimeError("The chr16 figure source lacks ZFP90 or CDH1")
    return selected


def plot_chr16_interval(
    axis: plt.Axes,
    data: pd.DataFrame,
    panel: str,
) -> None:
    data = data.reset_index(drop=True)
    y = np.arange(len(data))[::-1]
    for index, row in data.iterrows():
        symbol = str(row["gene_symbol"])
        if symbol == "ZFP90":
            color = PURPLE
        elif symbol == "CDH1":
            color = ORANGE
        else:
            color = "#A7B3BC"
        start = float(row["gene_start_grch37"]) / 1e6
        end = float(row["gene_end_grch37"]) / 1e6
        rectangle = Rectangle(
            (start, y[index] - 0.22),
            max(end - start, 0.003),
            0.44,
            facecolor=mcolors.to_rgba(color, 0.78),
            edgecolor=INK,
            linewidth=0.45,
            zorder=2,
        )
        axis.add_patch(rectangle)
        base.tag(rectangle, panel, "data", f"gene_{symbol}")
    lead = float(data["lead_bp_grch37"].iloc[0]) / 1e6
    lead_line = axis.axvline(
        lead,
        color=RED,
        linewidth=0.9,
        linestyle=(0, (3, 2)),
        zorder=1,
    )
    base.tag(lead_line, panel, "annotations", "lead_snp_rs1170445")
    lead_text = axis.text(
        lead,
        len(data) - 0.15,
        "rs1170445",
        ha="left",
        va="bottom",
        fontsize=6.0,
        color=RED,
        rotation=90,
    )
    base.tag(lead_text, panel, "annotations", "lead_snp_label")
    axis.set_yticks(y)
    axis.set_yticklabels(data["gene_symbol"].astype(str))
    axis.set_xlabel("Chromosome 16 position (Mb, GRCh37)")
    axis.set_ylabel("")
    axis.set_ylim(-0.8, len(data) - 0.15)
    axis.set_xlim(
        float(data["interval_start_grch37"].iloc[0]) / 1e6,
        float(data["interval_end_grch37"].iloc[0]) / 1e6,
    )
    base.style_axis(axis, panel, grid_axis="x")
    base.panel_label(axis, panel, x=-0.10)
    base.panel_descriptor(
        axis,
        panel,
        "Ensembl GRCh37 · chr16 interval genes",
    )
    handles = [
        Line2D(
            [0],
            [0],
            color=PURPLE,
            linewidth=5,
            label="project-nominated ZFP90",
        ),
        Line2D(
            [0],
            [0],
            color=ORANGE,
            linewidth=5,
            label="interval member CDH1",
        ),
        Line2D(
            [0],
            [0],
            color=RED,
            linewidth=1,
            linestyle=(0, (3, 2)),
            label="lead variant",
        ),
    ]
    legend = axis.legend(
        handles=handles,
        frameon=False,
        loc="upper right",
        ncol=1,
        borderaxespad=0.2,
    )
    base.tag_legend(legend, panel, "interval")


def draw_figure_5() -> tuple[plt.Figure, dict[str, list[plt.Axes]]]:
    dge = prepare_intestinal_dge()
    eqtl = prepare_zfp90_eqtl()
    interval_genes = prepare_chr16_interval_genes()
    figure = plt.figure(figsize=(14.5, 7.8))
    grid = figure.add_gridspec(
        2,
        2,
        width_ratios=[0.93, 1.37],
        height_ratios=[0.78, 1.22],
        hspace=0.46,
        wspace=0.47,
        left=0.235,
        right=0.985,
        top=0.925,
        bottom=0.10,
    )
    ax_a = figure.add_subplot(grid[:, 0])
    ax_b = figure.add_subplot(grid[0, 1])
    ax_c = figure.add_subplot(grid[1, 1])
    plot_intestinal_dge(ax_a, dge, "A")
    plot_zfp90_eqtl(ax_b, eqtl, "B")
    plot_chr16_interval(ax_c, interval_genes, "C")
    return figure, {"A": [ax_a], "B": [ax_b], "C": [ax_c]}


def prepare_bulk_volcanoes() -> dict[str, pd.DataFrame]:
    bulk = read_tsv(
        RESULTS / "nasal_bulk_all_gene_differential_expression.tsv.gz"
    )
    bulk["q_value_all_genes_within_contrast"] = pd.to_numeric(
        bulk["q_value_all_genes_within_contrast"],
        errors="coerce",
    )
    bulk["log2_fold_change"] = pd.to_numeric(
        bulk["log2_fold_change"],
        errors="coerce",
    )
    specifications = {
        "A": ("GSE136825", "CRSwNP_IT_vs_Control_IT", 2026072603),
        "B": ("GSE36830", "CRSsNP_UT_vs_Control_UT", 2026072604),
        "C": ("GSE36830", "CRSwNP_UT_vs_Control_UT", 2026072605),
    }
    output: dict[str, pd.DataFrame] = {}
    for panel, (dataset, contrast, seed) in specifications.items():
        full = bulk.loc[
            bulk["dataset"].eq(dataset)
            & bulk["contrast"].eq(contrast)
        ].copy()
        display = base.deterministic_volcano_display(
            full,
            "q_value_all_genes_within_contrast",
            "gene",
            seed=seed,
        )
        display["full_tested_genes"] = len(full)
        display["full_fdr_genes"] = int(
            (full["q_value_all_genes_within_contrast"] < 0.05).sum()
        )
        display.to_csv(
            TABLE_SOURCES / f"Figure_6{panel}_bulk_volcano_display.tsv",
            sep="\t",
            index=False,
        )
        output[panel] = display
    return output


def plot_sh2b3_expression(
    axes: list[plt.Axes],
    panel: str,
) -> None:
    sample_expression = read_tsv(
        RESULTS / "nasal_bulk_candidate_sample_expression.tsv"
    )
    data = sample_expression.loc[
        sample_expression["gene"].eq("SH2B3")
    ].copy()
    data.to_csv(
        TABLE_SOURCES / "Figure_6D_SH2B3_sample_expression.tsv",
        sep="\t",
        index=False,
    )
    specifications = [
        (
            axes[0],
            "GSE36830",
            ["Control_UT", "CRSsNP_UT", "CRSwNP_UT", "CRSwNP_polyp"],
        ),
        (
            axes[1],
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
    display_labels = {
        "Control_UT": "Control\nmucosa",
        "CRSsNP_UT": "CRSsNP\nmucosa",
        "CRSwNP_UT": "CRSwNP\nmucosa",
        "CRSwNP_polyp": "CRSwNP\npolyp",
        "CRSwNP_NP": "CRSwNP\npolyp",
    }
    rng = np.random.default_rng(2026072606)
    for facet_index, (axis, dataset, groups) in enumerate(specifications):
        subset = data.loc[
            data["dataset"].eq(dataset)
            & data["group"].isin(groups)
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
            base.tag(
                patch,
                panel,
                "data",
                f"{dataset}_box_{groups[index]}",
            )
        for key in ("medians", "whiskers", "caps"):
            for index, artist in enumerate(box[key]):
                base.tag(
                    artist,
                    panel,
                    "data",
                    f"{dataset}_{key}_{index}",
                )
        for group_index, (group, group_values) in enumerate(
            zip(groups, values)
        ):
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
            base.tag(
                points,
                panel,
                "data",
                f"{dataset}_points_{group}",
            )
        axis.set_xticks(np.arange(len(groups)))
        axis.set_xticklabels(
            [display_labels[group] for group in groups]
        )
        axis.set_xlabel(dataset)
        if facet_index == 0:
            axis.set_ylabel("Normalized SH2B3 expression")
            base.panel_label(axis, panel, x=-0.17)
            base.panel_descriptor(
                axis,
                panel,
                "SH2B3 · nasal bulk sample expression",
            )
            note = axis.text(
                0.02,
                0.96,
                "Active-CD intestine: log2FC −0.374",
                transform=axis.transAxes,
                ha="left",
                va="top",
                fontsize=6.2,
                color=MUTED,
            )
            base.tag(note, panel, "annotations", "intestinal_direction")
        else:
            axis.tick_params(labelleft=False)
            axis.set_ylabel("")
        base.style_axis(
            axis,
            panel,
            grid_axis="y",
            tag_prefix=f"facet_{facet_index}_",
        )


def prepare_gene_set_summary() -> pd.DataFrame:
    data = read_tsv(
        TABLES / "Table_S13_correlation_aware_transcriptomic_robustness.tsv"
    )
    data["family_fdr_concordant"] = base.as_bool(
        data["family_fdr_concordant"]
    )
    data["state"] = np.select(
        [
            data["signature_definition"].eq(
                "strict_two_celltype_consensus"
            )
            & data["ibd_state"].eq("inflamed_CD"),
            data["signature_definition"].eq(
                "strict_two_celltype_consensus"
            )
            & data["ibd_state"].eq("uninflamed_CD"),
            data["signature_definition"].eq(
                "non_gut_psoriasis_size_matched_control"
            ),
        ],
        ["Active CD", "Uninflamed CD", "Psoriasis"],
        default="exclude",
    )
    data = data.loc[data["state"].ne("exclude")].copy()
    summary = (
        data.groupby(
            ["gene_set_method", "state", "modality"],
            dropna=False,
        )
        .agg(
            n_tests=("family_fdr_concordant", "size"),
            n_pass=("family_fdr_concordant", "sum"),
        )
        .reset_index()
    )
    summary["pass_fraction"] = summary["n_pass"] / summary["n_tests"]
    summary.to_csv(
        TABLE_SOURCES / "Figure_6E_correlation_aware_summary.tsv",
        sep="\t",
        index=False,
    )
    return summary


def plot_gene_set_summary(
    axis: plt.Axes,
    summary: pd.DataFrame,
    panel: str,
) -> None:
    row_order = [
        ("Active CD", "nasal_bulk"),
        ("Uninflamed CD", "nasal_bulk"),
        ("Psoriasis", "nasal_bulk"),
        ("Active CD", "nasal_single_cell_pseudobulk"),
        ("Uninflamed CD", "nasal_single_cell_pseudobulk"),
        ("Psoriasis", "nasal_single_cell_pseudobulk"),
    ]
    row_labels = [
        "Active CD · bulk",
        "Uninflamed CD · bulk",
        "Psoriasis · bulk",
        "Active CD · sc pseudobulk",
        "Uninflamed CD · sc pseudobulk",
        "Psoriasis · sc pseudobulk",
    ]
    methods = [
        (
            "fry_self_contained_rotation",
            "fry self-contained",
            ORANGE,
            0.13,
        ),
        (
            "camera_competitive",
            "camera competitive",
            BLUE_DARK,
            -0.13,
        ),
    ]
    y_base = np.arange(len(row_order))[::-1]
    for method, label, color, offset in methods:
        method_data = summary.loc[
            summary["gene_set_method"].eq(method)
        ].set_index(["state", "modality"])
        x_values = []
        n_values = []
        for key in row_order:
            row = method_data.loc[key]
            x_values.append(float(row["pass_fraction"]))
            n_values.append((int(row["n_pass"]), int(row["n_tests"])))
        points = axis.scatter(
            x_values,
            y_base + offset,
            s=30,
            color=color,
            edgecolor=WHITE,
            linewidth=0.4,
            label=label,
            zorder=3,
        )
        base.tag(points, panel, "data", method)
        for index, (value, (n_pass, n_tests)) in enumerate(
            zip(x_values, n_values)
        ):
            text = axis.text(
                min(value + 0.012, 0.285),
                y_base[index] + offset,
                f"{n_pass}/{n_tests}",
                ha="left",
                va="center",
                fontsize=5.8,
                color=color,
            )
            base.tag(
                text,
                panel,
                "annotations",
                f"{method}_{index}_count",
            )
    axis.axhline(2.5, color=GRID, linewidth=0.65)
    axis.set_yticks(y_base)
    axis.set_yticklabels(row_labels)
    axis.set_xlim(-0.01, 0.31)
    axis.set_xlabel("Direction-concordant family-FDR pass fraction")
    axis.set_ylabel("")
    base.style_axis(axis, panel, grid_axis="x")
    base.panel_label(axis, panel, x=-0.18)
    base.panel_descriptor(
        axis,
        panel,
        "Same-site gene-set tests · two null hypotheses",
    )
    legend = axis.legend(
        frameon=False,
        loc="lower right",
        borderaxespad=0.2,
    )
    base.tag_legend(legend, panel, "gene_set_methods")


def prepare_resampling() -> pd.DataFrame:
    data = read_tsv(
        RESULTS / "revision_size_matched_paired_comparison.tsv"
    )
    data["active_pass"] = pd.to_numeric(
        data["active_pass"],
        errors="raise",
    ).astype(int)
    data["uninflamed_pass"] = pd.to_numeric(
        data["uninflamed_pass"],
        errors="raise",
    ).astype(int)
    if len(data) != 1000:
        raise RuntimeError(f"Expected 1000 resamples, found {len(data)}")
    data.to_csv(
        TABLE_SOURCES / "Figure_6F_size_matched_resampling.tsv",
        sep="\t",
        index=False,
    )
    return data


def plot_resampling(
    axis: plt.Axes,
    data: pd.DataFrame,
    panel: str,
) -> None:
    counts = data["active_pass"].value_counts().sort_index()
    x_values = np.arange(
        min(0, int(counts.index.min())),
        int(counts.index.max()) + 1,
    )
    frequencies = np.array(
        [counts.get(value, 0) / len(data) for value in x_values]
    )
    bars = axis.bar(
        x_values,
        frequencies,
        color=mcolors.to_rgba(PURPLE, 0.72),
        edgecolor=INK,
        linewidth=0.55,
        width=0.78,
        zorder=2,
    )
    for index, bar in enumerate(bars):
        base.tag(bar, panel, "data", f"pass_count_{x_values[index]}")
    median = float(data["active_pass"].median())
    median_line = axis.axvline(
        median,
        color=ORANGE_DARK,
        linewidth=1.0,
        zorder=3,
    )
    base.tag(median_line, panel, "annotations", "active_median")
    uninflamed = int(data["uninflamed_pass"].median())
    comparison_line = axis.axvline(
        uninflamed,
        color=BLUE_DARK,
        linewidth=1.0,
        linestyle=(0, (3, 2)),
        zorder=3,
    )
    base.tag(
        comparison_line,
        panel,
        "annotations",
        "uninflamed_observed",
    )
    annotation = axis.text(
        0.98,
        0.96,
        "Median active=1; uninflamed=0\n"
        "exact paired p<0.05 in 0/1000 draws",
        transform=axis.transAxes,
        ha="right",
        va="top",
        fontsize=6.2,
        color=INK,
    )
    base.tag(annotation, panel, "annotations", "summary")
    axis.set_xticks(x_values)
    axis.set_xlabel("FDR-positive active-CD tests per size-matched draw")
    axis.set_ylabel("Fraction of 1,000 draws")
    axis.set_ylim(0, max(frequencies) * 1.18)
    base.style_axis(axis, panel, grid_axis="y")
    base.panel_label(axis, panel, x=-0.14)
    base.panel_descriptor(
        axis,
        panel,
        "Active-CD size-matched resampling · paired test units",
    )


def prepare_bulk_contrast_breadth() -> pd.DataFrame:
    bulk = read_tsv(
        RESULTS / "nasal_bulk_all_gene_differential_expression.tsv.gz"
    )
    registry = read_tsv(RESULTS / "nasal_bulk_contrast_registry.tsv")
    bulk["q_value_all_genes_within_contrast"] = pd.to_numeric(
        bulk["q_value_all_genes_within_contrast"],
        errors="coerce",
    )
    summary = (
        bulk.groupby(["dataset", "contrast"], dropna=False)
        .agg(
            tested_genes=("gene", "size"),
            fdr_genes=(
                "q_value_all_genes_within_contrast",
                lambda value: int((value < 0.05).sum()),
            ),
        )
        .reset_index()
        .merge(
            registry[
                [
                    "dataset",
                    "contrast",
                    "same_anatomical_site",
                    "paired_design",
                    "evidence_role",
                ]
            ],
            on=["dataset", "contrast"],
            how="left",
            validate="one_to_one",
        )
    )
    summary["same_anatomical_site"] = base.as_bool(
        summary["same_anatomical_site"]
    )
    summary["paired_design"] = base.as_bool(summary["paired_design"])
    summary["fdr_fraction"] = summary["fdr_genes"] / summary["tested_genes"]
    display = {
        ("GSE36830", "CRSsNP_UT_vs_Control_UT"):
            "GSE36830 · CRSsNP UT vs control UT",
        ("GSE36830", "CRSwNP_UT_vs_Control_UT"):
            "GSE36830 · CRSwNP UT vs control UT",
        ("GSE36830", "CRSwNP_UT_vs_CRSsNP_UT"):
            "GSE36830 · CRSwNP vs CRSsNP UT",
        ("GSE36830", "CRSwNP_polyp_vs_CRSwNP_UT_paired"):
            "GSE36830 · polyp vs CRSwNP UT (paired)",
        ("GSE36830", "CRSwNP_polyp_vs_Control_UT"):
            "GSE36830 · polyp vs control UT",
        ("GSE136825", "CRSwNP_IT_vs_Control_IT"):
            "GSE136825 · CRSwNP IT vs control IT",
        ("GSE136825", "CRSwNP_NP_vs_Control_IT"):
            "GSE136825 · polyp vs control IT",
        ("GSE136825", "CRSwNP_NP_vs_CRSwNP_IT"):
            "GSE136825 · polyp vs CRSwNP IT",
        ("GSE179265", "CRSwNP_NP_all_vs_Control_UT"):
            "GSE179265 · polyp vs control UT",
    }
    summary["display_label"] = [
        display[(row.dataset, row.contrast)]
        for row in summary.itertuples(index=False)
    ]
    order = {label: index for index, label in enumerate(display.values())}
    summary["display_order"] = summary["display_label"].map(order)
    summary = summary.sort_values("display_order").reset_index(drop=True)
    summary.to_csv(
        TABLE_SOURCES / "Figure_6A_bulk_contrast_breadth.tsv",
        sep="\t",
        index=False,
    )
    return summary


def plot_bulk_contrast_breadth(
    axis: plt.Axes,
    data: pd.DataFrame,
    panel: str,
) -> None:
    y = np.arange(len(data))[::-1]
    colors = []
    for row in data.itertuples(index=False):
        if (
            row.dataset == "GSE136825"
            and row.contrast == "CRSwNP_IT_vs_Control_IT"
        ):
            colors.append(ORANGE)
        elif row.same_anatomical_site:
            colors.append(BLUE)
        elif row.paired_design:
            colors.append(PURPLE)
        else:
            colors.append(GRAY)
    bars = axis.barh(
        y,
        100 * data["fdr_fraction"],
        color=[mcolors.to_rgba(color, 0.80) for color in colors],
        edgecolor=INK,
        linewidth=0.45,
        height=0.66,
        zorder=2,
    )
    for index, bar in enumerate(bars):
        base.tag(bar, panel, "data", f"contrast_{index}")
        row = data.iloc[index]
        label = axis.text(
            100 * row["fdr_fraction"] + 0.28,
            y[index],
            f"{int(row['fdr_genes']):,}/{int(row['tested_genes']):,}",
            ha="left",
            va="center",
            fontsize=5.8,
            color=INK,
        )
        base.tag(label, panel, "annotations", f"count_{index}")
    axis.set_yticks(y)
    axis.set_yticklabels(data["display_label"])
    axis.set_xlabel("Genes passing within-contrast FDR (%)")
    axis.set_ylabel("")
    axis.set_xlim(0, max(40, 100 * data["fdr_fraction"].max() * 1.16))
    base.style_axis(axis, panel, grid_axis="x")
    base.panel_label(axis, panel, x=-0.29)
    base.panel_descriptor(
        axis,
        panel,
        "Nasal bulk · genome-wide response breadth",
    )
    annotation = axis.text(
        0.98,
        0.98,
        "Matched-site outlier:\nGSE136825 · 1,481/16,479 genes",
        transform=axis.transAxes,
        ha="right",
        va="top",
        fontsize=6.2,
        color=ORANGE_DARK,
    )
    base.tag(annotation, panel, "annotations", "matched_site_outlier")
    legend_handles = [
        Rectangle((0, 0), 1, 1, facecolor=BLUE, edgecolor="none",
                  label="same anatomical site"),
        Rectangle((0, 0), 1, 1, facecolor=PURPLE, edgecolor="none",
                  label="paired tissue-state"),
        Rectangle((0, 0), 1, 1, facecolor=GRAY, edgecolor="none",
                  label="site-confounded"),
    ]
    legend = axis.legend(
        handles=legend_handles,
        frameon=False,
        loc="lower right",
        borderaxespad=0.2,
        ncol=1,
    )
    base.tag_legend(legend, panel, "contrast_class")


def prepare_family_fdr_positives() -> pd.DataFrame:
    data = read_tsv(
        TABLES / "Table_S13_correlation_aware_transcriptomic_robustness.tsv"
    )
    data["family_fdr_concordant"] = base.as_bool(
        data["family_fdr_concordant"]
    )
    positives = data.loc[data["family_fdr_concordant"]].copy()
    if len(positives) != 5:
        raise RuntimeError(
            f"Expected five family-FDR positives, found {len(positives)}"
        )
    positives["q_value_bh_analysis_family"] = pd.to_numeric(
        positives["q_value_bh_analysis_family"],
        errors="raise",
    )
    positives["minus_log10_q"] = -np.log10(
        positives["q_value_bh_analysis_family"]
    )
    positives["same_hyperresponsive_bulk_contrast"] = (
        positives["dataset"].eq("GSE136825")
        & positives["contrast"].eq("CRSwNP_IT_vs_Control_IT")
    )
    if int(positives["same_hyperresponsive_bulk_contrast"].sum()) != 4:
        raise RuntimeError("The expected 4/5 concentration was not recovered.")

    def row_label(row: pd.Series) -> str:
        definition = {
            "strict_two_celltype_consensus": "Strict",
            "relaxed_one_celltype_sensitivity": "Relaxed",
            "non_gut_psoriasis_size_matched_control": "Psoriasis",
        }[row["signature_definition"]]
        state = {
            "inflamed_CD": "active CD",
            "uninflamed_CD": "uninflamed CD",
            "psoriasis_active": "active skin",
        }[row["ibd_state"]]
        compartment = str(row["signature_compartment"]).replace(
            "generic_inflammation", "generic"
        )
        direction = str(row["signature_direction"])
        source_n = int(row["source_gene_count"])
        if row["modality"] == "nasal_single_cell_pseudobulk":
            destination = f"sc · {row['celltype']}"
        else:
            destination = "bulk · GSE136825"
        return (
            f"{definition} · {state} · {compartment} {direction} "
            f"({source_n} genes)\n{destination}"
        )

    positives["display_label"] = positives.apply(row_label, axis=1)
    positives["state_color"] = positives["ibd_state"].map(
        {
            "inflamed_CD": ORANGE,
            "uninflamed_CD": BLUE,
            "psoriasis_active": GRAY,
        }
    )
    positives["display_order"] = np.where(
        positives["same_hyperresponsive_bulk_contrast"],
        np.arange(len(positives)),
        99,
    )
    positives = positives.sort_values(
        ["same_hyperresponsive_bulk_contrast", "display_order"],
        ascending=[False, True],
    ).reset_index(drop=True)
    positives.to_csv(
        TABLE_SOURCES / "Figure_6B_family_FDR_positives.tsv",
        sep="\t",
        index=False,
    )
    return positives


def plot_family_fdr_positives(
    axis: plt.Axes,
    data: pd.DataFrame,
    panel: str,
) -> None:
    y = np.arange(len(data))[::-1]
    threshold = -math.log10(0.05)
    line = axis.axvline(
        threshold,
        color=INK,
        linewidth=0.75,
        linestyle=(0, (3, 2)),
        zorder=1,
    )
    base.tag(line, panel, "axis", "family_fdr_threshold")
    for index, row in data.iterrows():
        stem = axis.hlines(
            y[index],
            threshold,
            row["minus_log10_q"],
            color=mcolors.to_rgba(row["state_color"], 0.65),
            linewidth=1.3,
            zorder=2,
        )
        base.tag(stem, panel, "data", f"positive_{index}_stem")
        marker = "D" if row["modality"] == "nasal_single_cell_pseudobulk" else "o"
        point = axis.scatter(
            row["minus_log10_q"],
            y[index],
            s=42,
            marker=marker,
            color=row["state_color"],
            edgecolor=WHITE,
            linewidth=0.5,
            zorder=3,
        )
        base.tag(point, panel, "data", f"positive_{index}_point")
        q_label = axis.text(
            row["minus_log10_q"] + 0.06,
            y[index],
            f"q={row['q_value_bh_analysis_family']:.4f}",
            ha="left",
            va="center",
            fontsize=5.7,
            color=row["state_color"],
        )
        base.tag(q_label, panel, "annotations", f"positive_{index}_q")
    axis.set_yticks(y)
    axis.set_yticklabels(data["display_label"])
    axis.set_xlabel("−log10 family-adjusted q value")
    axis.set_ylabel("")
    axis.set_xlim(
        threshold - 0.10,
        max(5.2, float(data["minus_log10_q"].max()) + 0.65),
    )
    base.style_axis(axis, panel, grid_axis="x")
    base.panel_label(axis, panel, x=-0.37)
    base.panel_descriptor(
        axis,
        panel,
        "Five correlation-aware positives · exact destinations",
    )
    annotation = axis.text(
        0.98,
        0.98,
        "4/5 positives arise from one contrast:\n"
        "GSE136825 · CRSwNP IT vs control IT",
        transform=axis.transAxes,
        ha="right",
        va="top",
        fontsize=6.2,
        color=ORANGE_DARK,
    )
    base.tag(annotation, panel, "annotations", "four_of_five")


def prepare_family_outcome_matrix() -> pd.DataFrame:
    data = read_tsv(
        TABLES / "Table_S13_correlation_aware_transcriptomic_robustness.tsv"
    )
    data["family_fdr_concordant"] = base.as_bool(
        data["family_fdr_concordant"]
    )
    conditions = [
        (
            data["signature_definition"].eq(
                "strict_two_celltype_consensus"
            )
            & data["ibd_state"].eq("inflamed_CD")
        ),
        (
            data["signature_definition"].eq(
                "strict_two_celltype_consensus"
            )
            & data["ibd_state"].eq("uninflamed_CD")
        ),
        (
            data["signature_definition"].eq(
                "relaxed_one_celltype_sensitivity"
            )
            & data["ibd_state"].eq("inflamed_CD")
        ),
        (
            data["signature_definition"].eq(
                "relaxed_one_celltype_sensitivity"
            )
            & data["ibd_state"].eq("uninflamed_CD")
        ),
        data["signature_definition"].eq(
            "non_gut_psoriasis_size_matched_control"
        ),
    ]
    names = [
        "Strict active CD",
        "Strict uninflamed CD",
        "Relaxed active CD",
        "Relaxed uninflamed CD",
        "Psoriasis control",
    ]
    data["source_family"] = np.select(conditions, names, default="exclude")
    data = data.loc[data["source_family"].ne("exclude")].copy()
    data["modality_short"] = data["modality"].map(
        {
            "nasal_bulk": "bulk",
            "nasal_single_cell_pseudobulk": "single-cell",
        }
    )
    data["method_short"] = data["gene_set_method"].map(
        {
            "fry_self_contained_rotation": "fry",
            "camera_competitive": "camera",
        }
    )
    summary = (
        data.groupby(
            ["source_family", "method_short", "modality_short"],
            dropna=False,
        )
        .agg(
            n_tests=("family_fdr_concordant", "size"),
            n_pass=("family_fdr_concordant", "sum"),
        )
        .reset_index()
    )
    summary["pass_fraction"] = summary["n_pass"] / summary["n_tests"]
    summary.to_csv(
        TABLE_SOURCES / "Figure_6C_family_outcome_matrix.tsv",
        sep="\t",
        index=False,
    )
    return summary


def plot_family_outcome_matrix(
    axis: plt.Axes,
    data: pd.DataFrame,
    panel: str,
) -> None:
    rows = [
        "Strict active CD",
        "Strict uninflamed CD",
        "Relaxed active CD",
        "Relaxed uninflamed CD",
        "Psoriasis control",
    ]
    columns = [
        ("fry", "bulk", "fry\nbulk"),
        ("fry", "single-cell", "fry\nsingle-cell"),
        ("camera", "bulk", "camera\nbulk"),
        ("camera", "single-cell", "camera\nsingle-cell"),
    ]
    lookup = data.set_index(
        ["source_family", "method_short", "modality_short"]
    )
    cmap = mcolors.LinearSegmentedColormap.from_list(
        "pass_fraction",
        ["#F7F9FA", "#B9D7E8", BLUE_DARK],
    )
    norm = mcolors.Normalize(vmin=0, vmax=0.25)
    for row_index, row_name in enumerate(rows):
        y = len(rows) - 1 - row_index
        for column_index, (method, modality, _) in enumerate(columns):
            values = lookup.loc[(row_name, method, modality)]
            n_pass = int(values["n_pass"])
            n_tests = int(values["n_tests"])
            fraction = n_pass / n_tests
            rectangle = Rectangle(
                (column_index - 0.47, y - 0.40),
                0.94,
                0.80,
                facecolor=cmap(norm(fraction)),
                edgecolor=WHITE,
                linewidth=1.0,
            )
            axis.add_patch(rectangle)
            base.tag(
                rectangle,
                panel,
                "data",
                f"cell_{row_index}_{column_index}",
            )
            text = axis.text(
                column_index,
                y,
                f"{n_pass}/{n_tests}",
                ha="center",
                va="center",
                fontsize=7.0,
                color=WHITE if fraction >= 0.16 else INK,
                fontweight="bold" if n_pass else "normal",
            )
            base.tag(
                text,
                panel,
                "annotations",
                f"count_{row_index}_{column_index}",
            )
    axis.set_xlim(-0.5, len(columns) - 0.5)
    axis.set_ylim(-0.5, len(rows) - 0.5)
    axis.set_xticks(range(len(columns)))
    axis.set_xticklabels([column[2] for column in columns])
    axis.set_yticks(range(len(rows)))
    axis.set_yticklabels(rows[::-1])
    axis.tick_params(
        axis="x",
        top=False,
        labeltop=False,
        bottom=True,
        labelbottom=True,
        pad=5,
    )
    for spine in axis.spines.values():
        spine.set_visible(False)
    axis.tick_params(length=0)
    base.panel_label(axis, panel, x=-0.25)
    base.panel_descriptor(
        axis,
        panel,
        "Family-FDR outcomes · all tested source families",
    )


def draw_figure_6() -> tuple[plt.Figure, dict[str, list[plt.Axes]]]:
    breadth = prepare_bulk_contrast_breadth()
    positives = prepare_family_fdr_positives()
    outcome_matrix = prepare_family_outcome_matrix()
    resampling = prepare_resampling()
    figure = plt.figure(figsize=(14.4, 8.2))
    grid = figure.add_gridspec(
        2,
        2,
        height_ratios=[1.04, 0.96],
        width_ratios=[1.08, 0.92],
        hspace=0.47,
        wspace=0.64,
        left=0.205,
        right=0.985,
        top=0.95,
        bottom=0.10,
    )
    ax_a = figure.add_subplot(grid[0, 0])
    ax_b = figure.add_subplot(grid[0, 1])
    ax_c = figure.add_subplot(grid[1, 0])
    ax_d = figure.add_subplot(grid[1, 1])
    plot_bulk_contrast_breadth(ax_a, breadth, "A")
    plot_family_fdr_positives(ax_b, positives, "B")
    plot_family_outcome_matrix(ax_c, outcome_matrix, "C")
    plot_resampling(ax_d, resampling, "D")
    return figure, {
        "A": [ax_a],
        "B": [ax_b],
        "C": [ax_c],
        "D": [ax_d],
    }


def draw_supplementary_bulk_landscapes(
) -> tuple[plt.Figure, dict[str, list[plt.Axes]]]:
    volcanoes = prepare_bulk_volcanoes()
    figure = plt.figure(figsize=(14.5, 7.8))
    grid = figure.add_gridspec(
        2,
        6,
        height_ratios=[1.0, 1.0],
        hspace=0.48,
        wspace=0.64,
        left=0.08,
        right=0.985,
        top=0.95,
        bottom=0.10,
    )
    ax_a = figure.add_subplot(grid[0, 0:2])
    ax_b = figure.add_subplot(grid[0, 2:4])
    ax_c = figure.add_subplot(grid[0, 4:6])
    d_grid = grid[1, 0:6].subgridspec(1, 2, wspace=0.25)
    ax_d1 = figure.add_subplot(d_grid[0, 0])
    ax_d2 = figure.add_subplot(d_grid[0, 1], sharey=ax_d1)
    for panel, axis in zip(("A", "B", "C"), (ax_a, ax_b, ax_c)):
        base.plot_volcano(
            axis,
            volcanoes[panel],
            panel,
            "q_value_all_genes_within_contrast",
            show_legend=(panel == "A"),
        )
    base.panel_descriptor(
        ax_a,
        "A",
        "GSE136825 · CRSwNP IT vs control IT",
    )
    base.panel_descriptor(
        ax_b,
        "B",
        "GSE36830 · CRSsNP UT vs control UT",
    )
    base.panel_descriptor(
        ax_c,
        "C",
        "GSE36830 · CRSwNP UT vs control UT",
    )
    plot_sh2b3_expression([ax_d1, ax_d2], "D")
    return figure, {
        "A": [ax_a],
        "B": [ax_b],
        "C": [ax_c],
        "D": [ax_d1, ax_d2],
    }


def main() -> None:
    figure_5, axes_5 = draw_figure_5()
    export_figure(
        figure_5,
        axes_5,
        PANEL_5,
        "Figure_5_revision",
        FIGURES / "Figure_5_intestinal_functional_triangulation",
    )
    plt.close(figure_5)

    figure_6, axes_6 = draw_figure_6()
    export_figure(
        figure_6,
        axes_6,
        PANEL_6,
        "Figure_6_revision",
        FIGURES / "Figure_6_nasal_bulk_and_signature_robustness",
    )
    plt.close(figure_6)

    figure_s4, axes_s4 = draw_supplementary_bulk_landscapes()
    export_figure(
        figure_s4,
        axes_s4,
        PANEL_S4,
        "Figure_S4_bulk_landscapes",
        FIGURES / "supplementary" / "Figure_S4_nasal_bulk_landscapes",
    )
    plt.close(figure_s4)

    figure_s5, axes_s5 = base.draw_figure_6()
    export_figure(
        figure_s5,
        axes_s5,
        PANEL_S5,
        "Figure_S5_single_cell_atlas",
        FIGURES / "supplementary" / "Figure_S5_nasal_single_cell_atlas",
    )
    plt.close(figure_s5)

    print(
        "Created editable revised Figures 5–6 and supplementary "
        "Figures S4–S5 with separate panel SVG/PDF/PNG exports."
    )


if __name__ == "__main__":
    main()
