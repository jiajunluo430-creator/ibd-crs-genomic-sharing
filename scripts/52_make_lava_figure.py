#!/usr/bin/env python
"""Create the editable supplementary LAVA figure from verified outputs."""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import matplotlib as mpl

mpl.rcParams["svg.fonttype"] = "none"
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["text.usetex"] = False

import matplotlib.pyplot as plt
from matplotlib import colors as mcolors
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


ROOT = Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve()
if ROOT != Path(r"F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP").resolve():
    raise RuntimeError("Unexpected project root")

base_path = ROOT / "scripts" / "43_make_journal_style_transcriptomic_figures.py"
spec = importlib.util.spec_from_file_location("journal_figures_base", base_path)
if spec is None or spec.loader is None:
    raise RuntimeError("Could not load established vector figure utilities")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

RESULTS = ROOT / "results" / "lava"
FIGURES = ROOT / "figures" / "supplementary"
PANELS = ROOT / "figures" / "panels" / "Figure_S3_lava"
SOURCES = ROOT / "tables" / "figure_sources"
for directory in (FIGURES, PANELS, SOURCES):
    directory.mkdir(parents=True, exist_ok=True)

INK = base.INK
MUTED = base.MUTED
GRID = base.GRID
WHITE = base.WHITE
BLUE = base.BLUE
BLUE_DARK = base.BLUE_DARK
ORANGE = base.ORANGE
ORANGE_DARK = base.ORANGE_DARK
PURPLE = base.PURPLE
GREEN = base.GREEN
RED = base.RED
GRAY = base.GRAY

PAIR_ORDER = [
    "IBD__CRS_FINNGEN",
    "CD__CRS_FINNGEN",
    "UC__CRS_FINNGEN",
    "IBD__CRSWNP_META",
    "CD__CRSWNP_META",
    "UC__CRSWNP_META",
]
PAIR_LABEL = {
    "IBD__CRS_FINNGEN": "IBD–broad CRS",
    "CD__CRS_FINNGEN": "CD–broad CRS",
    "UC__CRS_FINNGEN": "UC–broad CRS",
    "IBD__CRSWNP_META": "IBD–CRSwNP",
    "CD__CRSWNP_META": "CD–CRSwNP",
    "UC__CRSWNP_META": "UC–CRSwNP",
}
PAIR_COLOR = {
    "IBD__CRS_FINNGEN": "#2B6F9D",
    "CD__CRS_FINNGEN": "#4F91BA",
    "UC__CRS_FINNGEN": "#83B8D2",
    "IBD__CRSWNP_META": "#C85816",
    "CD__CRSWNP_META": "#E27F36",
    "UC__CRSWNP_META": "#F1AD73",
}
INTERVAL_LABEL = {
    "L1_chr6_90441289_91511673": "chr6 · BACH2 interval",
    "L2_chr12_111384608_112384608": "chr12 · SH2B3 interval",
    "L3_chr15_66942596_67942596": "chr15 · SMAD3 interval",
    "L4_chr16_68069645_69091230": "chr16 · ZFP90 interval",
}


def read_tsv(name: str) -> pd.DataFrame:
    path = RESULTS / name
    if not path.is_file():
        raise FileNotFoundError(path)
    return pd.read_csv(path, sep="\t")


def prepare_pair_summary() -> pd.DataFrame:
    data = read_tsv("lava_pair_summary.tsv")
    if set(data["pair_id"]) != set(PAIR_ORDER):
        raise RuntimeError("LAVA pair summary does not contain the six core pairs")
    data["pair_order"] = data["pair_id"].map(
        {pair: index for index, pair in enumerate(PAIR_ORDER)}
    )
    data["pair_label"] = data["pair_id"].map(PAIR_LABEL)
    data = data.sort_values("pair_order").reset_index(drop=True)
    data.to_csv(
        SOURCES / "Figure_S3A_lava_pair_summary.tsv",
        sep="\t",
        index=False,
    )
    return data


def plot_pair_summary(
    axis: plt.Axes,
    data: pd.DataFrame,
    panel: str,
) -> None:
    y = np.arange(len(data))[::-1]
    nominal = data["nominal_filter_bivariate_tests"].to_numpy(dtype=float)
    strict = data["strict_1e4_filter_tests"].to_numpy(dtype=float)
    colors = [PAIR_COLOR[pair] for pair in data["pair_id"]]
    bars = axis.barh(
        y,
        nominal,
        height=0.66,
        color=[mcolors.to_rgba(color, 0.45) for color in colors],
        edgecolor=colors,
        linewidth=0.8,
        zorder=2,
    )
    strict_bars = axis.barh(
        y,
        strict,
        height=0.28,
        color=colors,
        edgecolor="none",
        zorder=3,
    )
    for index, (bar, strict_bar) in enumerate(zip(bars, strict_bars)):
        base.tag(bar, panel, "data", f"nominal_{index}")
        base.tag(strict_bar, panel, "data", f"strict_{index}")
        label = axis.text(
            nominal[index] + max(0.4, nominal.max() * 0.02),
            y[index],
            f"{int(nominal[index])}/2,495",
            ha="left",
            va="center",
            fontsize=5.8,
            color=INK,
        )
        base.tag(label, panel, "annotations", f"count_{index}")
    axis.set_yticks(y)
    axis.set_yticklabels(data["pair_label"])
    axis.set_xlabel("Blocks eligible for bivariate LAVA")
    axis.set_ylabel("")
    axis.set_xlim(0, max(1, nominal.max() * 1.24))
    base.style_axis(axis, panel, grid_axis="x")
    base.panel_label(axis, panel, x=-0.22)
    base.panel_descriptor(
        axis,
        panel,
        "Two-stage testability · 2,495 standard blocks",
    )
    legend = axis.legend(
        handles=[
            Line2D(
                [0], [0], color=GRAY, linewidth=5, alpha=0.5,
                label="both local-h2 P<0.05",
            ),
            Line2D(
                [0], [0], color=INK, linewidth=2.5,
                label="both local-h2 P<1e-4",
            ),
        ],
        frameon=False,
        loc="lower right",
        borderaxespad=0.2,
    )
    base.tag_legend(legend, panel, "eligibility")


def prepare_bivariate() -> pd.DataFrame:
    data = read_tsv("lava_bivariate_all.tsv")
    if len(data) == 0:
        raise RuntimeError("No LAVA bivariate results are available")
    for column in ("rho", "p", "q_bh_core_family"):
        data[column] = pd.to_numeric(data[column], errors="raise")
    data["minus_log10_p"] = -np.log10(
        np.clip(data["p"].to_numpy(dtype=float), 1e-300, 1)
    )
    data["candidate_block"] = data["candidate_interval_ids"].fillna("").ne("")
    data["fdr_significant"] = base.as_bool(
        data["significant_bh_core_family"]
    )
    data.to_csv(
        SOURCES / "Figure_S3B_lava_bivariate_all.tsv",
        sep="\t",
        index=False,
    )
    return data


def plot_bivariate(
    axis: plt.Axes,
    data: pd.DataFrame,
    panel: str,
) -> None:
    for pair_id in PAIR_ORDER:
        subset = data.loc[data["pair_id"].eq(pair_id)]
        if subset.empty:
            continue
        background = subset.loc[~subset["candidate_block"]]
        points = axis.scatter(
            background["rho"],
            background["minus_log10_p"],
            s=18,
            color=mcolors.to_rgba(PAIR_COLOR[pair_id], 0.62),
            edgecolors=WHITE,
            linewidths=0.30,
            zorder=2,
        )
        base.tag(points, panel, "data", f"{pair_id}_background")
        candidate = subset.loc[subset["candidate_block"]]
        if not candidate.empty:
            candidate_points = axis.scatter(
                candidate["rho"],
                candidate["minus_log10_p"],
                s=42,
                marker="D",
                facecolors=PAIR_COLOR[pair_id],
                edgecolors=INK,
                linewidths=0.55,
                zorder=4,
            )
            base.tag(
                candidate_points,
                panel,
                "data",
                f"{pair_id}_candidate_blocks",
            )
    significant = data.loc[data["fdr_significant"]]
    if not significant.empty:
        rings = axis.scatter(
            significant["rho"],
            significant["minus_log10_p"],
            s=68,
            facecolors="none",
            edgecolors=RED,
            linewidths=1.0,
            zorder=5,
        )
        base.tag(rings, panel, "annotations", "fdr_significant_rings")

    n_tests = len(data)
    bonferroni_y = -math.log10(0.05 / n_tests)
    line = axis.axhline(
        bonferroni_y,
        color=INK,
        linewidth=0.75,
        linestyle=(0, (3, 2)),
        zorder=1,
    )
    base.tag(line, panel, "axis", "bonferroni_threshold")
    zero = axis.axvline(0, color=GRID, linewidth=0.7, zorder=1)
    base.tag(zero, panel, "axis", "rho_zero")
    axis.set_xlim(-1.03, 1.03)
    axis.set_xlabel("Local genetic correlation (rho)")
    axis.set_ylabel("−log10 P")
    base.style_axis(axis, panel, grid_axis="y")
    base.panel_label(axis, panel, x=-0.13)
    base.panel_descriptor(
        axis,
        panel,
        "All nominal-filter bivariate tests · six-pair family",
    )
    annotation = axis.text(
        0.98,
        0.98,
        f"{n_tests} finite tests\n"
        f"{int(data['fdr_significant'].sum())} FDR-significant",
        transform=axis.transAxes,
        ha="right",
        va="top",
        fontsize=6.1,
        color=INK,
    )
    base.tag(annotation, panel, "annotations", "test_summary")
    handles = [
        Line2D(
            [0], [0], marker="o", linestyle="none",
            markerfacecolor=PAIR_COLOR[pair], markeredgecolor=WHITE,
            markersize=5, label=PAIR_LABEL[pair],
        )
        for pair in PAIR_ORDER
    ]
    handles.extend(
        [
            Line2D(
                [0], [0], marker="D", linestyle="none",
                markerfacecolor=WHITE, markeredgecolor=INK,
                markersize=5, label="candidate-overlapping block",
            ),
            Line2D(
                [0], [0], marker="o", linestyle="none",
                markerfacecolor="none", markeredgecolor=RED,
                markersize=6, label="core-family FDR<0.05",
            ),
        ]
    )
    legend = axis.legend(
        handles=handles,
        frameon=False,
        loc="upper left",
        bbox_to_anchor=(0, 0.95),
        ncol=2,
        columnspacing=0.8,
        handletextpad=0.35,
        borderaxespad=0.2,
    )
    base.tag_legend(legend, panel, "pairs")


def prepare_candidate_rows() -> pd.DataFrame:
    data = read_tsv("lava_candidate_interval_results.tsv")
    data["candidate_supporting_pair"] = base.as_bool(
        data["candidate_supporting_pair"]
    )
    data = data.loc[data["candidate_supporting_pair"]].copy()
    if data.empty:
        raise RuntimeError("No supporting candidate-pair LAVA rows were found")
    data["candidate_interval_ids"] = data[
        "candidate_interval_ids"
    ].astype(str).str.split(";")
    data = data.explode("candidate_interval_ids", ignore_index=True)
    data = data.loc[
        data["candidate_interval_ids"].isin(INTERVAL_LABEL)
    ].copy()
    for column in (
        "rho",
        "rho.lower",
        "rho.upper",
        "p",
        "q_bh_core_family",
        "q_bh_candidate_targeted_family",
    ):
        data[column] = pd.to_numeric(data[column], errors="coerce")
    data["interval_order"] = data["candidate_interval_ids"].map(
        {key: index for index, key in enumerate(INTERVAL_LABEL)}
    )
    data["pair_order"] = data["pair_id"].map(
        {pair: index for index, pair in enumerate(PAIR_ORDER)}
    )
    interval_short = {
        key: label.split("·", 1)[1].strip().replace(" interval", "")
        for key, label in INTERVAL_LABEL.items()
    }
    data["row_label"] = (
        data["candidate_interval_ids"].map(interval_short)
        + " · "
        + data["pair_id"].map(PAIR_LABEL)
        + "\nchr"
        + data["chr"].astype(int).astype(str)
        + ":"
        + data["start"].astype(float).map(lambda value: f"{value / 1e6:.1f}")
        + "–"
        + data["stop"].astype(float).map(lambda value: f"{value / 1e6:.1f}")
        + " Mb"
    )
    data = data.sort_values(
        ["interval_order", "pair_order", "locus"]
    ).reset_index(drop=True)
    data.to_csv(
        SOURCES / "Figure_S3C_lava_candidate_blocks.tsv",
        sep="\t",
        index=False,
    )
    return data


def plot_candidate_rows(
    axis: plt.Axes,
    data: pd.DataFrame,
    panel: str,
) -> None:
    y = np.arange(len(data))[::-1]
    for index, y_value in enumerate(y):
        if index % 2 == 0:
            band = axis.axhspan(
                y_value - 0.5,
                y_value + 0.5,
                color=mcolors.to_rgba(GRID, 0.28),
                linewidth=0,
                zorder=0,
            )
            base.tag(band, panel, "background", f"row_band_{index}")
    zero = axis.axvline(0, color=INK, linewidth=0.7, zorder=1)
    base.tag(zero, panel, "axis", "rho_zero")
    for index, row in data.iterrows():
        color = PAIR_COLOR[row["pair_id"]]
        if np.isfinite(row["rho"]):
            lower = row["rho.lower"]
            upper = row["rho.upper"]
            if np.isfinite(lower) and np.isfinite(upper):
                bar = axis.hlines(
                    y[index],
                    lower,
                    upper,
                    color=color,
                    linewidth=1.2,
                    zorder=2,
                )
                base.tag(bar, panel, "data", f"ci_{index}")
            point = axis.scatter(
                row["rho"],
                y[index],
                s=38,
                marker=(
                    "D"
                    if row["q_bh_candidate_targeted_family"] < 0.05
                    else "o"
                ),
                color=color,
                edgecolor=(
                    PURPLE
                    if row["q_bh_candidate_targeted_family"] < 0.05
                    else WHITE
                ),
                linewidth=(
                    1.15
                    if row["q_bh_candidate_targeted_family"] < 0.05
                    else 0.45
                ),
                zorder=3,
            )
            base.tag(point, panel, "data", f"rho_{index}")
            note_text = (
                f"qG={row['q_bh_core_family']:.3g}; "
                f"qT={row['q_bh_candidate_targeted_family']:.3g}"
            )
        else:
            point = axis.scatter(
                0,
                y[index],
                s=34,
                marker="x",
                color=GRAY,
                linewidth=1.0,
                zorder=3,
            )
            base.tag(point, panel, "data", f"not_eligible_{index}")
            if "bivariate_failed" in str(row.get("process_status", "")):
                note_text = "numerical result unavailable"
            else:
                note_text = "paired local-h2 gate not met"
        note = axis.text(
            1.02,
            y[index],
            note_text,
            ha="left",
            va="center",
            fontsize=6.15,
            color=color if np.isfinite(row["rho"]) else MUTED,
        )
        base.tag(note, panel, "annotations", f"status_{index}")
    axis.set_yticks(y)
    axis.set_yticklabels(data["row_label"])
    axis.set_xlim(-1.05, 1.34)
    axis.set_xlabel("Local genetic correlation (rho)")
    axis.set_ylabel("")
    base.style_axis(axis, panel, grid_axis="x")
    axis.tick_params(axis="y", labelsize=6.25, pad=2)
    base.panel_label(axis, panel, x=-0.24)
    base.panel_descriptor(
        axis,
        panel,
        "Candidate-targeted secondary family · 10 bivariate tests",
    )


def prepare_sensitivity_rows() -> pd.DataFrame:
    data = read_tsv("lava_targeted_overlap_asthma_sensitivity.tsv")
    required = {
        "genomewide_discovery_selected_rows": 5,
        "candidate_targeted_secondary_family": 10,
    }
    observed = data.groupby("analysis_family").size().to_dict()
    if observed != required:
        raise RuntimeError(
            f"Unexpected targeted-sensitivity family counts: {observed}"
        )
    numeric_columns = [
        "overlap_rho",
        "asthma_conditioned_pcor",
        "asthma_conditioned_ci_lower",
        "asthma_conditioned_ci_upper",
        "q_bh_asthma_conditioned_within_family",
    ]
    for column in numeric_columns:
        data[column] = pd.to_numeric(data[column], errors="coerce")
    family_order = {
        "genomewide_discovery_selected_rows": 0,
        "candidate_targeted_secondary_family": 1,
    }
    family_label = {
        "genomewide_discovery_selected_rows": "Discovery",
        "candidate_targeted_secondary_family": "Candidate",
    }
    locus_label = {
        887: "chr5 multi-signal block",
        1022: "BACH2 block",
        1377: "chr9 JAK2 block",
        1545: "chr10 boundary block",
        1841: "SH2B3 block",
        2070: "SMAD3 flank",
        2071: "SMAD3 block",
        2146: "ZFP90 flank",
        2147: "ZFP90/CDH1 block",
    }
    data["family_order"] = data["analysis_family"].map(family_order)
    data["pair_order"] = data["pair_id"].map(
        {pair: index for index, pair in enumerate(PAIR_ORDER)}
    )
    data["row_label"] = (
        data["analysis_family"].map(family_label)
        + " · "
        + data["pair_id"].map(PAIR_LABEL)
        + "\n"
        + data["locus"].astype(int).map(locus_label)
    )
    data = data.sort_values(
        ["family_order", "locus", "pair_order"]
    ).reset_index(drop=True)
    data.to_csv(
        SOURCES / "Figure_S3D_lava_overlap_asthma_sensitivity.tsv",
        sep="\t",
        index=False,
    )
    return data


def plot_sensitivity_rows(
    axis: plt.Axes,
    data: pd.DataFrame,
    panel: str,
) -> None:
    y = np.arange(len(data))[::-1]
    for index, y_value in enumerate(y):
        if index % 2 == 0:
            band = axis.axhspan(
                y_value - 0.5,
                y_value + 0.5,
                color=mcolors.to_rgba(GRID, 0.28),
                linewidth=0,
                zorder=0,
            )
            base.tag(band, panel, "background", f"row_band_{index}")
    discovery_count = int(
        data["analysis_family"].eq(
            "genomewide_discovery_selected_rows"
        ).sum()
    )
    if 0 < discovery_count < len(data):
        separator_y = (y[discovery_count - 1] + y[discovery_count]) / 2
        separator = axis.axhline(
            separator_y,
            color=MUTED,
            linewidth=0.8,
            linestyle=(0, (3, 2)),
            zorder=1,
        )
        base.tag(separator, panel, "axis", "family_separator")
    zero = axis.axvline(0, color=INK, linewidth=0.7, zorder=1)
    base.tag(zero, panel, "axis", "rho_zero")
    for index, row in data.iterrows():
        color = (
            ORANGE_DARK
            if row["analysis_family"]
            == "candidate_targeted_secondary_family"
            else BLUE_DARK
        )
        overlap = row["overlap_rho"]
        conditioned = row["asthma_conditioned_pcor"]
        if np.isfinite(conditioned):
            connector = axis.hlines(
                y[index],
                min(overlap, conditioned),
                max(overlap, conditioned),
                color=mcolors.to_rgba(color, 0.45),
                linewidth=1.0,
                zorder=2,
            )
            base.tag(connector, panel, "data", f"connector_{index}")
            ci_lower = row["asthma_conditioned_ci_lower"]
            ci_upper = row["asthma_conditioned_ci_upper"]
            if np.isfinite(ci_lower) and np.isfinite(ci_upper):
                ci = axis.hlines(
                    y[index],
                    ci_lower,
                    ci_upper,
                    color=mcolors.to_rgba(color, 0.55),
                    linewidth=0.7,
                    zorder=1,
                )
                base.tag(ci, panel, "data", f"conditional_ci_{index}")
            conditional_point = axis.scatter(
                conditioned,
                y[index],
                marker="D",
                s=34,
                color=color,
                edgecolor=WHITE,
                linewidth=0.45,
                zorder=4,
            )
            base.tag(
                conditional_point,
                panel,
                "data",
                f"conditional_{index}",
            )
            q_value = row["q_bh_asthma_conditioned_within_family"]
            q_text = f"q={q_value:.3g}"
        else:
            unavailable = axis.scatter(
                overlap,
                y[index],
                marker="x",
                s=36,
                color=GRAY,
                linewidth=1.0,
                zorder=4,
            )
            base.tag(
                unavailable,
                panel,
                "data",
                f"conditional_unavailable_{index}",
            )
            q_text = "not estimable"
        overlap_point = axis.scatter(
            overlap,
            y[index],
            marker="o",
            s=30,
            facecolor=WHITE,
            edgecolor=color,
            linewidth=0.9,
            zorder=3,
        )
        base.tag(overlap_point, panel, "data", f"overlap_{index}")
        note = axis.text(
            1.02,
            y[index],
            q_text,
            ha="left",
            va="center",
            fontsize=6.15,
            color=color if np.isfinite(conditioned) else MUTED,
        )
        base.tag(note, panel, "annotations", f"status_{index}")
    axis.set_yticks(y)
    axis.set_yticklabels(data["row_label"])
    axis.set_xlim(-1.05, 1.34)
    axis.set_xlabel("Local correlation")
    axis.set_ylabel("")
    base.style_axis(axis, panel, grid_axis="x")
    axis.tick_params(axis="y", labelsize=6.25, pad=2)
    base.panel_label(axis, panel, x=-0.24)
    base.panel_descriptor(
        axis,
        panel,
        "LDSC-overlap-adjusted rho and asthma-conditioned partial rho",
    )
    legend = axis.legend(
        handles=[
            Line2D(
                [0], [0], marker="o", linestyle="none",
                markerfacecolor=WHITE, markeredgecolor=INK,
                markersize=5, label="overlap-adjusted rho",
            ),
            Line2D(
                [0], [0], marker="D", linestyle="none",
                markerfacecolor=INK, markeredgecolor=WHITE,
                markersize=5, label="asthma-conditioned partial rho",
            ),
        ],
        frameon=False,
        loc="lower right",
        borderaxespad=0.2,
    )
    base.tag_legend(legend, panel, "estimands")


def export(
    figure: plt.Figure,
    axes: dict[str, list[plt.Axes]],
) -> None:
    stem = "Figure_S3_lava_local_genetic_correlation"
    base.save_panel_crops(figure, axes, PANELS, stem)
    for panel in axes:
        base.semanticize_svg(PANELS / f"{stem}_panel_{panel}.svg", [panel])
    base.save_full_figure(figure, FIGURES / stem, list(axes))


def main() -> None:
    pair_summary = prepare_pair_summary()
    bivariate = prepare_bivariate()
    candidates = prepare_candidate_rows()
    sensitivity = prepare_sensitivity_rows()

    figure = plt.figure(figsize=(15.2, 10.8))
    grid = figure.add_gridspec(
        2,
        2,
        height_ratios=[0.78, 1.42],
        width_ratios=[0.94, 1.06],
        hspace=0.55,
        wspace=0.82,
        left=0.145,
        right=0.985,
        top=0.955,
        bottom=0.075,
    )
    ax_a = figure.add_subplot(grid[0, 0])
    ax_b = figure.add_subplot(grid[0, 1])
    ax_c = figure.add_subplot(grid[1, 0])
    ax_d = figure.add_subplot(grid[1, 1])
    plot_pair_summary(ax_a, pair_summary, "A")
    plot_bivariate(ax_b, bivariate, "B")
    plot_candidate_rows(ax_c, candidates, "C")
    plot_sensitivity_rows(ax_d, sensitivity, "D")
    axes = {"A": [ax_a], "B": [ax_b], "C": [ax_c], "D": [ax_d]}
    export(figure, axes)
    plt.close(figure)

    print(
        "Created editable Supplementary Figure S3 with selected-family and "
        "asthma-conditioned panels plus separate panel "
        "SVG/PDF/PNG exports."
    )


if __name__ == "__main__":
    main()
