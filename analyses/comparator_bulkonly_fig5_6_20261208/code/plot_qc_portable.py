"""Portable QC Figures (QC_Fig1 through QC_Fig9 + QC_Fig8A/B, QC_Fig9A/B) reproduction module.
Reads exclusively from bundled package-relative tables/ and plot_cache/.
No raw .h5ad files or external directories are required.
"""
import json
from pathlib import Path
import sys

PKG_ROOT = Path(__file__).resolve().parents[1]
if str(PKG_ROOT) not in sys.path:
    sys.path.insert(0, str(PKG_ROOT))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator, PercentFormatter, StrMethodFormatter

from style_5way import (
    PALETTE, SRC_COL,
    apply_publication_style, panel_label, panel_title, finalize_figure, FigureStyle,
)

TAB_DIR = PKG_ROOT / "tables"
CACHE_DIR = PKG_ROOT / "plot_cache"
DEFAULT_FIG_DIR = PKG_ROOT / "figures"

COHORT_LABELS = {"covid": "COVID-19", "sepsis": "Sepsis"}
UMI_COLUMNS = {"Real": "real_same_panel_median_umi", "scSemiProfiler": "scsemi_median_umi"}
MODELS = {"PBISC": "PBiSC", "Bulk2SC": "Bulk2SC", "bulk2scDiff_cal": "bulk2scDiff (cal)"}


def _plot_matched_depth(ax, cohort, samples, summary, title_size=13):
    group = samples[samples["cohort"] == cohort]
    stats_df = summary[summary["cohort"] == cohort].set_index("source")
    right = 1000 * np.ceil(samples[[UMI_COLUMNS["Real"], UMI_COLUMNS["scSemiProfiler"]]].max().max() / 1000)
    for source, line in [("Real", "-"), ("scSemiProfiler", "--")]:
        x, counts = np.unique(group[UMI_COLUMNS[source]], return_counts=True)
        fraction = np.cumsum(counts) / len(group)
        ax.step(np.r_[0, x, right], np.r_[0, fraction, 1], where="post",
                color=SRC_COL[source], linestyle=line, lw=2.4,
                label=f"{source} (CV {stats_df.loc[source, 'cv']:.2%})")
    ax.set(xlim=(0, right), ylim=(0, 1.04), ylabel="Samples (%)")
    ax.xaxis.set_major_locator(MultipleLocator(1000))
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ax.yaxis.set_major_locator(MultipleLocator(0.5))
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0, symbol=""))
    panel_title(ax, f"{COHORT_LABELS[cohort]} | {len(group)} samples, {int(stats_df.loc['Real', 'n_panel_genes']):,} genes", size=title_size)
    ax.legend(loc="lower right", fontsize=title_size - 1, handlelength=1.7)


def plot_qc_fig1(fig_dir=DEFAULT_FIG_DIR, formats=("png", "pdf", "svg")):
    apply_publication_style(FigureStyle(font_size=11, axes_linewidth=1.5))
    mat_df = pd.read_csv(TAB_DIR / "qc_matrix_summary_all_sources.csv")
    samples = pd.read_csv(TAB_DIR / "qc_matched_panel_umi_samples.csv")
    summary = pd.read_csv(TAB_DIR / "qc_matched_panel_umi_summary.csv")
    kde_cache = np.load(CACHE_DIR / "qc_kde_plot_cache.npz")

    fig = plt.figure(figsize=(16.5, 13.6))
    layout = fig.add_gridspec(3, 6, height_ratios=[1, 1, 0.88])
    axes = np.array([[fig.add_subplot(layout[row, 2 * col:2 * col + 2]) for col in range(3)] for row in range(2)])
    fig.subplots_adjust(wspace=0.52, hspace=0.51, top=0.92, bottom=0.075, left=0.065, right=0.98)

    sources_plot = [
        ("Real", "Real", "-", 2.2),
        ("PBISC", "PBISC", "-", 2.1),
        ("scSemiProfiler", "scSemiProfiler", "-", 1.8),
        ("Bulk2SC", "Bulk2SC", "-", 2.0),
        ("bulk2scDiff_cal", "bulk2scDiff (cal)", "-", 2.0),
        ("bulk2scDiff_measured", "bulk2scDiff (meas)", "--", 1.5),
    ]
    grid_u = kde_cache["grid_qc_umi"]
    grid_g = kde_cache["grid_qc_gpc"]

    for r_idx, (coh, coh_title) in enumerate([("sepsis", "Sepsis (Ye 2026)"), ("covid", "COVID-19 (Imperial ESKD)")]):
        ax = axes[r_idx, 0]
        for key, lab, ls, lw in sources_plot:
            med = float(kde_cache[f"{coh}__umi__{key}__med"][0])
            y = kde_cache[f"{coh}__umi__{key}__y_qc"]
            col = SRC_COL[key]
            ax.plot(grid_u, y, color=col, ls=ls, lw=lw, label=f"{lab} (med {int(med):,})")
            ax.axvline(np.log10(1.0 + med), color=col, ls=":", lw=1.0, alpha=0.65)
        ax.set_xlim(1.2, 6.1)
        ax.set_xticks([2, 3, 4, 5, 6])
        ax.set_xticklabels([r"$10^2$", r"$10^3$", r"$10^4$", r"$10^5$", r"$10^6$"])
        ax.set_xlabel("Panel UMI / cell (log scale)")
        ax.set_ylabel("Density")
        panel_title(ax, f"{coh_title} · UMI depth distribution", size=11.5)
        panel_label(ax, "a" if r_idx == 0 else "d", x=-0.16, y=1.06, size=15)
        ax.legend(loc="upper right", fontsize=8.3, handlelength=1.6, labelspacing=0.25)

        ax = axes[r_idx, 1]
        for key, lab, ls, lw in sources_plot[1:]:
            gmed = float(kde_cache[f"{coh}__gpc__{key}__med"][0])
            yg = kde_cache[f"{coh}__gpc__{key}__y_qc"]
            col = SRC_COL[key]
            ax.plot(grid_g, yg, color=col, ls=ls, lw=lw, label=f"{lab} (med {int(gmed)})")
            ax.axvline(gmed, color=col, ls=":", lw=1.0, alpha=0.65)
        ax.set_xlim(0, 1250)
        ax.set_xlabel("Detected genes / cell (panel counts > 0)")
        ax.set_ylabel("Density")
        panel_title(ax, f"{coh_title} · detected genes per cell", size=11.5)
        panel_label(ax, "b" if r_idx == 0 else "e", x=-0.16, y=1.06, size=15)
        ax.legend(loc="upper right", fontsize=8.3, handlelength=1.6, labelspacing=0.25)

        ax = axes[r_idx, 2]
        sub_m = mat_df[mat_df["cohort"] == coh].set_index("source")
        srcs_bar = ["Real", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff_cal", "bulk2scDiff_measured"]
        x = np.arange(len(srcs_bar))
        max_umis = [float(sub_m.loc[s, "umi_max"]) for s in srcs_bar]
        p99_umis = [float(sub_m.loc[s, "umi_p99"]) for s in srcs_bar]
        gt10k = [int(sub_m.loc[s, "cells_umi_gt10k"]) for s in srcs_bar]
        gt50k = [int(sub_m.loc[s, "cells_umi_gt50k"]) for s in srcs_bar]

        ax.bar(x, max_umis, width=0.58, color=[SRC_COL[s] for s in srcs_bar], edgecolor="#272727", lw=0.9, alpha=0.88)
        ax.scatter(x, p99_umis, marker="_", s=160, color="black", lw=2.2, zorder=5, label="99th percentile UMI")
        ax.set_yscale("log")
        ax.set_ylim(1e3, 4e6)
        ax.set_xticks(x)
        ax.set_xticklabels(["Real", "PBISC", "scSemi", "Bulk2SC", "b2scDiff\n(cal)", "b2scDiff\n(meas)"], fontsize=9.2)
        ax.set_ylabel("Max cell UMI (log scale)")
        for xi, mv, n10, n50 in zip(x, max_umis, gt10k, gt50k):
            tag = f"{mv/1e6:.2f}M" if mv >= 1e6 else f"{mv/1e3:.1f}k"
            sub_tag = f"\n>10k:{n10:,}" + (f"\n>50k:{n50:,}" if n50 > 0 else "")
            ax.text(xi, mv * 1.18, tag + sub_tag, ha="center", va="bottom", fontsize=7.6, color="#272727", linespacing=1.05)
        panel_title(ax, f"{coh_title} · extreme-UMI tail audit", size=11.5)
        panel_label(ax, "c" if r_idx == 0 else "f", x=-0.16, y=1.06, size=15)
        ax.legend(loc="upper left", fontsize=8.5)

    for cohort, letter, cols in [("sepsis", "g", slice(0, 3)), ("covid", "h", slice(3, 6))]:
        ax = fig.add_subplot(layout[2, cols])
        _plot_matched_depth(ax, cohort, samples, summary, title_size=12)
        ax.set_xlabel("Median UMI per sample (same gene panel)")
        panel_label(ax, letter, x=-0.08, y=1.04, size=15)

    fig.suptitle("QC Figure 1. Cell-level RNA depth and matched-sample UMI variation",
                 fontsize=14, fontweight="bold", x=0.065, y=0.977, ha="left", color=PALETTE["gray_3"])
    return finalize_figure(fig, Path(fig_dir) / "QC_Fig1_Depth_Sparsity_Outliers", formats=formats)


def plot_qc_fig2(fig_dir=DEFAULT_FIG_DIR, formats=("png", "pdf", "svg")):
    apply_publication_style(FigureStyle(font_size=11, axes_linewidth=1.5))
    mat_df = pd.read_csv(TAB_DIR / "qc_matrix_summary_all_sources.csv")
    ann_qc = pd.read_csv(TAB_DIR / "qc_annotation_transfer_summary.csv")
    bxp_all = json.loads((CACHE_DIR / "qc_transfer_conf_bxpstats.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(2, 3, figsize=(16.8, 9.8))
    plt.subplots_adjust(wspace=0.30, hspace=0.42, top=0.89, bottom=0.09, left=0.06, right=0.98)

    sources_plot = [
        ("PBISC", "PBISC", "-", 2.0),
        ("scSemiProfiler", "scSemiProfiler", "-", 1.7),
        ("Bulk2SC", "Bulk2SC", "-", 2.0),
        ("bulk2scDiff_cal", "bulk2scDiff (cal)", "-", 2.0),
        ("bulk2scDiff_measured", "bulk2scDiff (meas)", "--", 1.4),
    ]

    for r_idx, (coh, coh_title) in enumerate([("sepsis", "Sepsis (Ye 2026)"), ("covid", "COVID-19 (Imperial ESKD)")]):
        gm = pd.read_csv(TAB_DIR / f"qc_gene_means_{coh}.csv")
        sub_m = mat_df[mat_df["cohort"] == coh].set_index("source")

        ax = axes[r_idx, 0]
        rk = gm["rank_in_Real"].to_numpy()
        y_real = np.expm1(pd.Series(np.log1p(gm["Real"].to_numpy())).rolling(101, center=True, min_periods=15).mean())
        ax.plot(rk, y_real, color=SRC_COL["Real"], lw=2.3, label="Real (reference)", zorder=6)
        for key, lab, ls, lw in sources_plot:
            vals = gm[key].to_numpy(float)
            sm = np.expm1(pd.Series(np.log1p(vals)).rolling(101, center=True, min_periods=15).mean())
            r_val = float(sub_m.loc[key, "gene_mean_log1p_pearson_r_vs_Real"])
            ax.plot(rk, sm, color=SRC_COL[key], ls=ls, lw=lw, label=f"{lab} (r={r_val:.3f})", zorder=5 if key == "PBISC" else 4)
        ax.set_yscale("symlog", linthresh=1e-4)
        ax.set_ylim(-1e-5, 250)
        ax.set_xlim(1, len(gm))
        ax.set_xticks([1, 2000, 4000, len(gm)])
        ax.set_xlabel("Gene rank in Real")
        ax.set_ylabel("Mean UMI / cell (101-rank smooth)")
        panel_title(ax, f"{coh_title} · gene mean & low-expr cliff", size=11.5)
        panel_label(ax, "a" if r_idx == 0 else "d", x=-0.16, y=1.06, size=15)
        ax.legend(loc="lower left", fontsize=8.0, handlelength=1.5, labelspacing=0.22)

        ax = axes[r_idx, 1]
        srcs_g = ["PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff_cal", "bulk2scDiff_measured"]
        x = np.arange(len(srcs_g))
        w = 0.26
        tot_ref = len(gm)
        z_ref = [tot_ref - int(sub_m.loc[s, "genes_gt0_in_shared_ref"]) for s in srcs_g]
        z_hvg = [int(sub_m.loc[s, "n_zero_in_2000_hvgs"]) for s in srcs_g]
        z_deg = [int(sub_m.loc[s, "n_zero_in_deg_panel"]) for s in srcs_g]
        b1 = ax.bar(x - w, z_ref, width=w, color="#4C6E91", edgecolor="#272727", lw=0.7, label=f"Shared ref ({tot_ref})")
        b2 = ax.bar(x, z_deg, width=w, color="#C98A4B", edgecolor="#272727", lw=0.7, label="DEG-tested genes")
        b3 = ax.bar(x + w, z_hvg, width=w, color="#B64342", edgecolor="#272727", lw=0.7, label="2,000 HVGs")
        for bars in (b1, b2, b3):
            for rect in bars:
                h = rect.get_height()
                if h > 0:
                    ax.text(rect.get_x() + rect.get_width() / 2, h + 12, f"{int(h)}", ha="center", va="bottom", fontsize=7.5)
        ax.set_xticks(x)
        ax.set_xticklabels(["PBISC", "scSemi", "Bulk2SC", "b2scDiff\n(cal)", "b2scDiff\n(meas)"], fontsize=9.2)
        ax.set_ylabel("All-zero genes (count)")
        ax.set_ylim(0, max(max(z_ref) * 1.25, 250))
        panel_title(ax, f"{coh_title} · all-zero gene dropout", size=11.5)
        panel_label(ax, "b" if r_idx == 0 else "e", x=-0.16, y=1.06, size=15)
        ax.legend(loc="upper left", fontsize=8.3)

        ax = axes[r_idx, 2]
        srcs_c = ["Real B", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff_cal", "bulk2scDiff_measured"]
        sub_a = ann_qc[ann_qc["cohort"] == coh].set_index("source")
        bxp_stats = [bxp_all[coh][s] for s in srcs_c]
        bp = ax.bxp(
            bxp_stats, positions=np.arange(len(srcs_c)), widths=0.52, patch_artist=True,
            showfliers=False, medianprops=dict(color="black", lw=1.8),
            whiskerprops=dict(color="#4D4D4D", lw=1.1), capprops=dict(color="#4D4D4D", lw=1.1),
        )
        for patch, s in zip(bp["boxes"], srcs_c):
            patch.set_facecolor(SRC_COL[s]); patch.set_alpha(0.75)
            patch.set_edgecolor("#272727"); patch.set_linewidth(1.0)
        for xi, s in enumerate(srcs_c):
            nf = int(sub_a.loc[s, "n_fine_populated_60k"])
            nt = int(sub_a.loc[s, "n_ref_fine"])
            med = float(sub_a.loc[s, "conf_median"])
            ax.text(xi, 1.03, f"med {med:.2f}\n{nf}/{nt} fine*", ha="center", va="bottom", fontsize=7.6, color="#272727")
        ax.set_ylim(0.0, 1.22)
        ax.set_yticks([0.0, 0.25, 0.5, 0.75, 1.0])
        ax.axhline(0.5, color="#999999", ls="--", lw=0.9)
        ax.set_xticks(np.arange(len(srcs_c)))
        ax.set_xticklabels(["Real B", "PBISC", "scSemi", "Bulk2SC", "b2scDiff\n(cal)", "b2scDiff\n(meas)"], fontsize=9.0)
        ax.set_ylabel("30-NN transfer confidence")
        panel_title(ax, f"{coh_title} · transfer confidence & fine states", size=11.5)
        panel_label(ax, "c" if r_idx == 0 else "f", x=-0.16, y=1.06, size=15)

    fig.suptitle("QC Figure 2. Gene-expression fidelity, unmodelled-gene dropout, and 30-NN label-transfer confidence",
                 fontsize=14, fontweight="bold", x=0.06, y=0.97, ha="left", color=PALETTE["gray_3"])
    fig.text(0.06, 0.015, "* Fine states populated at the ~60k-cell scale (published 60k subset for PBISC, Bulk2SC and bulk2scDiff (cal); "
             "all cells for scSemiProfiler, bulk2scDiff (meas) and Real B). Confidence boxes use all annotated cells.",
             fontsize=8.6, color=PALETTE["gray_1"])
    return finalize_figure(fig, Path(fig_dir) / "QC_Fig2_GeneCoverage_Dropout_TransferConf", formats=formats)


def plot_qc_fig3(fig_dir=DEFAULT_FIG_DIR, formats=("png", "pdf", "svg")):
    samples = pd.read_csv(TAB_DIR / "qc_matched_panel_umi_samples.csv")
    summary = pd.read_csv(TAB_DIR / "qc_matched_panel_umi_summary.csv")
    apply_publication_style(FigureStyle(font_size=14, axes_linewidth=1.9))
    fig, axes = plt.subplots(2, 1, figsize=(7.6, 6.3), sharex=True)
    for ax, cohort, letter in zip(axes, ("covid", "sepsis"), "ab"):
        _plot_matched_depth(ax, cohort, samples, summary, title_size=15)
        panel_label(ax, letter, x=-0.13, y=1.03, size=17)
    axes[-1].set_xlabel("Median panel UMI per sample")
    fig.tight_layout(pad=1.25, h_pad=1.55)
    return finalize_figure(fig, Path(fig_dir) / "QC_Fig3_MatchedSample_PanelUMI", formats=formats)


def plot_qc_fig4(fig_dir=DEFAULT_FIG_DIR, formats=("png", "pdf", "svg")):
    overlap = pd.read_csv(TAB_DIR / "qc_common_panel_umi_overlap.csv")
    summary = pd.read_csv(TAB_DIR / "qc_common_panel_umi_summary.csv")
    samples = pd.read_csv(TAB_DIR / "qc_common_panel_umi_samples.csv")
    apply_publication_style(FigureStyle(font_size=13, axes_linewidth=1.75))
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.7), sharex=True, sharey=True)
    right = 1000 * np.ceil(samples.median_umi.max() / 1000)
    labels = {"Real": "Real", "scSemiProfiler": "scSemiProfiler", **MODELS}
    for row, (cohort, info) in enumerate(overlap.set_index("cohort").iterrows()):
        for col, (name, source_set) in enumerate([
            ("Real and scSemiProfiler", ("Real", "scSemiProfiler")), ("K4000 models", tuple(MODELS)),
        ]):
            ax = axes[row, col]
            cohort_label = COHORT_LABELS[cohort]
            for source, line in zip(source_set, ["-", "--", "-."]):
                keep = (samples.cohort == cohort) & (samples.source == source)
                x, ties = np.unique(samples.loc[keep, "median_umi"], return_counts=True)
                cv = summary.loc[(summary.cohort == cohort) & (summary.source == source), "cv"].iat[0]
                ax.step(np.r_[0, x, right], np.r_[0, np.cumsum(ties) / ties.sum(), 1], where="post",
                        color=SRC_COL[source], linestyle=line, lw=2.3, label=f"{labels[source]}  {cv:.2%}")
            n = info.real_scsemi_n_samples if col == 0 else info.k4000_n_samples
            panel_title(ax, f"{cohort_label} | {name}\n{n} samples, {info.n_panel_genes:,} genes", size=13)
            ax.set(xlim=(0, right), ylim=(0, 1.04))
            ax.xaxis.set_major_locator(MultipleLocator(1000))
            ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
            ax.yaxis.set_major_locator(MultipleLocator(0.5))
            ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0, symbol=""))
            ax.legend(loc="lower right", fontsize=10.5, handlelength=1.5)
    for ax in axes[:, 0]:
        ax.set_ylabel("Samples (%)")
    for ax in axes[1, :]:
        ax.set_xlabel("Median panel UMI per sample")
    fig.suptitle("Shared gene panels | Five-source sample overlap = 0", fontsize=17, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94), pad=1.2, h_pad=1.6)
    return finalize_figure(fig, Path(fig_dir) / "QC_Fig4_SharedGenePanel_SampleUMI", formats=formats)


def plot_qc_fig5(fig_dir=DEFAULT_FIG_DIR, formats=("png", "pdf", "svg")):
    depth = pd.read_csv(TAB_DIR / "qc_bulk2scdiff_panel_umi_spread.csv")
    sensitivity = pd.read_csv(TAB_DIR / "qc_bulk2sc_umi_cv_sensitivity.csv")
    apply_publication_style(FigureStyle(font_size=14, axes_linewidth=1.7))
    fig, (a, b) = plt.subplots(2, 1, figsize=(7.9, 6.2), height_ratios=[0.95, 1.05])
    panel_title(a, "bulk2scDiff (cal) | Common UMI scale", size=16)
    panel_label(a, "a", x=-0.15, y=1.04, size=16)
    colors = [PALETTE["violet_light"], PALETTE["violet"]]
    for y, (cohort, row) in enumerate(depth.set_index("cohort").iterrows()):
        a.hlines(y - 0.11, row.cell_p01, row.cell_p99, color=colors[0], linewidth=5.5)
        a.hlines(y + 0.11, row.median_min, row.median_max, color=colors[1], linewidth=2.9)
        a.scatter(row.cell_median, y - 0.11, marker="o", color=colors[0], edgecolor=colors[1], s=39, zorder=4)
        a.scatter(row.median_of_sample_medians, y + 0.11, marker="D", color=colors[1], s=23, zorder=4)
    left = 200 * np.floor(depth.cell_p01.min() / 200)
    right = 200 * (np.ceil(depth.cell_p99.max() / 200) + 1)
    a.set(xlabel="Panel UMI", ylim=(1.4, -0.66), xlim=(left, right))
    a.set_yticks(range(len(depth)), [COHORT_LABELS[c] for c in depth.cohort])
    a.xaxis.set_major_locator(MultipleLocator(400))
    a.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    a.legend(handles=[
        Line2D([0], [0], marker="o", color=colors[0], lw=4, label="Cells (P1–P99)"),
        Line2D([0], [0], marker="D", color=colors[1], lw=2.7, label="Sample medians (range)"),
    ], loc="upper right", ncol=2, fontsize=11, borderaxespad=0.25)

    panel_title(b, "Bulk2SC | CV sensitivity to cell-type composition", size=16)
    panel_label(b, "b", x=-0.15, y=1.04, size=16)
    scenarios = ["observed", "composition_only", "fixed_composition"]
    ylabels = ["Observed", "Composition only", "Fixed composition"]
    for offset, cohort in [(-0.15, "covid"), (0.15, "sepsis")]:
        data = sensitivity[sensitivity.cohort == cohort].set_index("scenario")
        levels = np.arange(len(scenarios)) + offset
        values = 100 * data.loc[scenarios, "cv"].to_numpy()
        color = PALETTE["red_2"] if cohort == "covid" else SRC_COL["Bulk2SC"]
        b.barh(levels, values, height=0.26, color=color, edgecolor="#4D4D4D", linewidth=0.65, label=COHORT_LABELS[cohort])
        for y, value in zip(levels, values):
            b.text(value + 0.3, y, f"{value:.2f}%", fontsize=11, va="center")
    b.set(xlabel="CV of sample-median panel UMI (%)", xlim=(0, 17.5), ylim=(2.5, -0.68))
    b.set_yticks(range(len(ylabels)), ylabels, fontsize=12)
    b.xaxis.set_major_locator(MultipleLocator(5))
    b.legend(loc="upper right", ncol=2, fontsize=11, borderaxespad=0.25)
    fig.tight_layout(pad=1.1, h_pad=1.45)
    return finalize_figure(fig, Path(fig_dir) / "QC_Fig5_Comparator_UMI_DepthVariation", formats=formats)


def plot_qc_fig6_and_7(fig_dir=DEFAULT_FIG_DIR, formats=("png", "pdf", "svg")):
    summary = pd.read_csv(TAB_DIR / "qc_pbisc_umi_depth_summary.csv")
    association = pd.read_csv(TAB_DIR / "qc_pbisc_umi_target_association.csv")
    n_rep = int(association["n_repeats"].iloc[0]) if "n_repeats" in association.columns else 20

    apply_publication_style(FigureStyle(font_size=13.5, axes_linewidth=1.7))
    fig, ax = plt.subplots(figsize=(8.35, 3.35))
    y = np.arange(len(association))
    for key, label, shift, color in [
        ("depth_only_oof_r2", "Assigned reads only", -0.16, PALETTE["gray_1"]),
        ("expression_pcs_oof_r2", "Normalized bulk expression", 0.16, PALETTE["blue_main"]),
    ]:
        values = association[key]
        lo, hi = association[f"{key}_min"], association[f"{key}_max"]
        ax.barh(y + shift, values, height=0.27, color=color, label=label,
                xerr=np.vstack([values - lo, hi - values]), error_kw=dict(ecolor="#333333", elinewidth=1.0, capsize=2.5))
        for value, yy, l_, h_ in zip(values, y + shift, lo, hi):
            x = (h_ + 0.025) if value > 0 else (l_ - 0.025)
            ax.text(x, yy, f"{value:.2f}".replace("-", "−"), va="center", ha="left" if value > 0 else "right", fontsize=12.5)
    ax.axvline(0, color="#6D7781", lw=1)
    ax.set(xlim=(-0.26, 0.95), ylim=(1.48, -0.72), xlabel=f"Donor-held-out $R^2$ (median, range of {n_rep} splits)")
    ax.set_yticks(y, [COHORT_LABELS[c] for c in association.cohort])
    ax.xaxis.set_major_locator(MultipleLocator(0.25))
    panel_title(ax, "PBiSC | Bulk features and generated depth", size=16)
    ax.legend(loc="upper right", ncol=2, fontsize=11.5, borderaxespad=0.1)
    fig.tight_layout(pad=1.05)
    saved = finalize_figure(fig, Path(fig_dir) / "QC_Fig6_PBiSC_BulkFeature_Depth", formats=formats)

    fig, ax = plt.subplots(figsize=(8.35, 3.6))
    scenario_keys = ["cv_observed", "cv_composition_only", "cv_fixed_composition"]
    y = np.arange(len(scenario_keys))
    s_idx = summary.set_index("cohort")
    for cohort, offset, color in [("covid", -0.15, PALETTE["blue_secondary"]), ("sepsis", 0.15, PALETTE["blue_main"])]:
        values = s_idx.loc[cohort, scenario_keys].to_numpy(float) * 100
        ax.barh(y + offset, values, height=0.25, color=color, label=COHORT_LABELS[cohort])
        for value, yy in zip(values, y + offset):
            ax.text(value + 0.3, yy, f"{value:.2f}%", va="center", fontsize=12.5)
    ax.set(xlim=(0, 17.7), ylim=(2.46, -0.72), xlabel="CV of sample-median panel UMI (%)")
    ax.set_yticks(y, ["Observed", "Composition only", "Fixed composition"])
    ax.xaxis.set_major_locator(MultipleLocator(5))
    panel_title(ax, "PBiSC | Cell-type reweighting", size=16)
    ax.legend(loc="upper right", ncol=2, fontsize=11.5, borderaxespad=0.1)
    fig.tight_layout(pad=1.05)
    saved += finalize_figure(fig, Path(fig_dir) / "QC_Fig7_PBiSC_Composition_Depth", formats=formats)
    return saved


def plot_qc_fig8_and_9(fig_dir=DEFAULT_FIG_DIR, formats=("png", "pdf", "svg")):
    apply_publication_style(FigureStyle(font_size=12, axes_linewidth=1.7))
    runs = pd.read_csv(TAB_DIR / "qc_pbisc_covid_reference_depth_archive.csv").set_index("archive")
    earlier = runs.loc["earlier_ceiling_d0"]
    latest = runs.loc["latest_ceiling_d1"]
    legacy = runs.loc[["legacy_k4000_poisson_d0", "legacy_target_bulk_x256_floor_d0"]]

    fig, (ceiling, checkpoint) = plt.subplots(1, 2, sharey=True, figsize=(9.4, 4.0), gridspec_kw={"width_ratios": [1.25, 1]})
    categories = np.arange(2)
    for row, offset, name, color in [(earlier, -0.18, "Earlier D0", PALETTE["gray_1"]), (latest, 0.18, "Latest D1", PALETTE["blue_main"])]:
        bars = ceiling.bar(categories + offset, [row.cv_pct, row.cv_both_ceiling_eligible_pct], width=0.33, label=name, color=color)
        ceiling.bar_label(bars, fmt="%.2f%%", padding=4, fontsize=11.5)
    ceiling.set_xticks(categories, [f"All {int(earlier.n_samples)}", f"Eligible in both\n(n = {int(earlier.n_both_ceiling_eligible)})"])
    ceiling.set_ylabel("CV of sample median panel UMI (%)")
    ceiling.legend(loc="upper left", ncol=2)
    panel_title(ceiling, "a   Ceiling runs", size=15)

    bars = checkpoint.bar(categories, legacy.cv_pct, width=0.57, color=[PALETTE["gray_1"], PALETTE["violet"]])
    checkpoint.bar_label(bars, fmt="%.2f%%", padding=4, fontsize=11.5)
    checkpoint.set_xticks(categories, ["Poisson", "Target bulk ×256\n+ floor"])
    checkpoint.text(0.02, 0.96, f"Same {int(earlier.n_samples)} target samples", transform=checkpoint.transAxes, va="top", fontsize=11, color=PALETTE["gray_2"])
    panel_title(checkpoint, "b   Same legacy checkpoint", size=15)
    ceiling.set_ylim(0, 34)
    ceiling.yaxis.set_major_locator(MultipleLocator(10))
    for ax in (ceiling, checkpoint):
        ax.tick_params(axis="x", length=0, pad=7)
    fig.tight_layout(pad=1.1, w_pad=2.4)
    saved = finalize_figure(fig, Path(fig_dir) / "QC_Fig8_PBiSC_ReferenceDepth_Archive", formats=formats)

    saved_df = pd.read_csv(TAB_DIR / "qc_matched_panel_umi_summary.csv")
    saved_df = saved_df[saved_df.source.eq("scSemiProfiler")].set_index("cohort")
    stage_meta = json.loads((CACHE_DIR / "qc_scsemi_export_stages.json").read_text(encoding="utf-8"))
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(9.4, 4.05))
    x = np.arange(3)
    for ax, (cohort, color) in zip(axes, [("covid", PALETTE["teal"]), ("sepsis", PALETTE["blue_main"])]):
        row = saved_df.loc[cohort]
        st = stage_meta[cohort]
        mapped = float(st["mapped_expected_cv_pct"])
        values = [0.0, mapped, 100 * row.cv]
        bars = ax.bar(x, values, width=0.57, color=[PALETTE["neutral"], PALETTE["gray_1"], color])
        ax.bar_label(bars, labels=["≈0", "≈0" if mapped == 0 else f"{mapped:.3f}", f"{values[-1]:.3f}"], padding=4, fontsize=11.5)
        ax.set_xticks(x, ["Export\nexpected", "Panel mapping\nexpected", "Poisson\nstored"])
        ax.tick_params(axis="x", length=0, pad=7)
        ax.text(0.02, 0.96, f"{int(row.n_samples)} samples  |  Export expected UMI {int(st['export_expected_umi']):,}",
                transform=ax.transAxes, ha="left", va="top", fontsize=11, color=PALETTE["gray_2"])
        panel_title(ax, st["title"], size=15)
    axes[0].set_ylabel("CV of sample median UMI (%)")
    axes[0].set_ylim(0, 4.45)
    axes[0].yaxis.set_major_locator(MultipleLocator(1))
    fig.tight_layout(pad=1.1, w_pad=2.4)
    saved += finalize_figure(fig, Path(fig_dir) / "QC_Fig9_scSemiProfiler_ExportPanelPoisson", formats=formats)
    return saved


def plot_qc_qa_mechanisms(fig_dir=DEFAULT_FIG_DIR, formats=("png", "pdf", "svg")):
    saved = []
    # QC_Fig8A: HSPC chunk bistability
    df_h = pd.read_csv(TAB_DIR / "qc_hspc_chunk_bistability_covid.csv")
    short_labs = df_h["chunk"].tolist()
    pb_arr = df_h["PBISC_HSPC_pct"].to_numpy(float)
    b2_arr = df_h["Bulk2SC_HSPC_pct"].to_numpy(float)
    lo_b2, hi_b2 = b2_arr[b2_arr < 0.1], b2_arr[b2_arr >= 0.1]

    apply_publication_style(FigureStyle(font_size=11.0, axes_linewidth=1.5))
    fig, ax = plt.subplots(figsize=(8.2, 3.35))
    fig.subplots_adjust(left=0.10, right=0.98, top=0.80, bottom=0.19)
    x = np.arange(len(short_labs))
    bw = 0.36
    ax.bar(x - bw / 2, pb_arr, width=bw, color=SRC_COL["PBISC"], edgecolor="none",
           label=f"PBiSC ({pb_arr.min():.2f}–{pb_arr.max():.2f}%, stable)")
    ax.bar(x + bw / 2, b2_arr, width=bw, color=SRC_COL["Bulk2SC"], edgecolor="none",
           label=f"Bulk2SC (bistable: {lo_b2.min():.2f}–{lo_b2.max():.2f}% vs {hi_b2.min():.2f}–{hi_b2.max():.2f}%)")
    for xi, v in zip(x + bw / 2, b2_arr):
        if v < 0.1:
            ax.text(xi + 0.03, v + 0.04, f"{v:.2f}%", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=SRC_COL["Bulk2SC"])
    ax.set_xticks(x)
    ax.set_xticklabels(short_labs, fontsize=10.0)
    ax.set_xlabel("Independent Harmony annotation chunk (COVID-19, ~60k cells each)", fontsize=10.5)
    ax.set_ylabel("HSPC-assigned (%)", fontsize=10.5)
    ax.set_ylim(0, 1.38)
    ax.set_yticks([0.0, 0.4, 0.8, 1.2])
    ax.set_title("COVID-19 | HSPC-assigned fraction across 11 Harmony chunks", fontsize=11.5, fontweight="bold", loc="left", pad=18, color="#163149")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 1.15), ncol=2, fontsize=9.2, frameon=False, handlelength=1.4)
    saved += finalize_figure(fig, Path(fig_dir) / "QC_Fig8A_HSPC_Chunk_Bistability", formats=formats)

    # QC_Fig8B: Pre-Harmony identity
    pre = json.loads((CACHE_DIR / "qc_hspc_preharmony_identity.json").read_text(encoding="utf-8"))
    pb_hspc = pre["PBISC"]["n_hspc"] / pre["PBISC"]["n_total"] * 100.0
    pb_other = 100.0 - pb_hspc
    b2_t = pre["Bulk2SC"]["n_t_cell"] / pre["Bulk2SC"]["n_total"] * 100.0
    b2_mono = pre["Bulk2SC"]["n_monocyte"] / pre["Bulk2SC"]["n_total"] * 100.0
    b2_other = 100.0 - b2_t - b2_mono

    fig, ax = plt.subplots(figsize=(8.2, 3.35))
    fig.subplots_adjust(left=0.23, right=0.97, top=0.77, bottom=0.22)
    y = np.array([1.0, 0.0])
    h = 0.50
    ax.barh(1.0, pb_hspc, height=h, color="#0F4D92", edgecolor="white", lw=0.8)
    ax.barh(1.0, pb_other, left=pb_hspc, height=h, color="#B8C4D0", edgecolor="white", lw=0.8)
    ax.text(pb_hspc / 2, 1.0, f"HSPC  {pb_hspc:.1f}%", ha="center", va="center", fontsize=10.5, fontweight="bold", color="white")
    ax.text(pb_hspc + pb_other / 2, 1.0, f"{pb_other:.1f}%", ha="center", va="center", fontsize=9.0, color="#163149", fontweight="bold")
    ax.barh(0.0, b2_t, height=h, color="#B64342", edgecolor="white", lw=0.8)
    ax.barh(0.0, b2_mono, left=b2_t, height=h, color="#6B9E78", edgecolor="white", lw=0.8)
    ax.barh(0.0, b2_other, left=b2_t + b2_mono, height=h, color="#B8C4D0", edgecolor="white", lw=0.8)
    ax.text(b2_t / 2, 0.0, f"T cell  {b2_t:.1f}%  (0.0% HSPC)", ha="center", va="center", fontsize=10.5, fontweight="bold", color="white")
    ax.text(b2_t + b2_mono / 2, 0.0, f"{b2_mono:.1f}%", ha="center", va="center", fontsize=8.3, color="white", fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels([f"PBiSC\n(n = {pre['PBISC']['n_total']:,})", f"Bulk2SC\n(n = {pre['Bulk2SC']['n_total']:,})"], fontsize=10.5, fontweight="bold")
    ax.get_yticklabels()[0].set_color("#0F4D92")
    ax.get_yticklabels()[1].set_color("#B64342")
    ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100]); ax.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax.set_xlabel("Pre-Harmony 30-NN identity in Real-A PCA space (%)", fontsize=10.5)
    ax.set_ylim(-0.55, 1.55)
    ax.set_title("COVID-19 | Pre-Harmony identity of Post-Harmony 'HSPC' cells", fontsize=11.5, fontweight="bold", loc="left", pad=18, color="#163149")
    leg_h = [
        Patch(facecolor="#0F4D92", label="HSPC"),
        Patch(facecolor="#B64342", label="T cell (CD4 Helper / CD8 Naive)"),
        Patch(facecolor="#6B9E78", label="Monocyte"),
        Patch(facecolor="#B8C4D0", label="Other"),
    ]
    ax.legend(handles=leg_h, loc="upper left", bbox_to_anchor=(0.0, 1.15), ncol=4, fontsize=8.8, frameon=False, handlelength=1.2, columnspacing=1.0)
    saved += finalize_figure(fig, Path(fig_dir) / "QC_Fig8B_HSPC_PreHarmony_Identity", formats=formats)

    # QC_Fig9A: bulk2scDiff calibrated vs measured DEG r
    deg = pd.read_csv(TAB_DIR / "fig5_deg_fidelity_5way.csv")
    groups = [
        ("sepsis", "T cell", "Sep\nT"), ("sepsis", "B cell", "Sep\nB"),
        ("sepsis", "NK cell", "Sep\nNK"), ("sepsis", "Monocyte", "Sep\nMono"),
        ("covid", "T cell", "COV\nT"), ("covid", "B cell", "COV\nB"),
        ("covid", "NK cell", "COV\nNK"), ("covid", "Monocyte", "COV\nMono"),
    ]
    def get_r(src):
        return [float(deg[(deg.cohort == c) & (deg.celltype == ct) & (deg.source == src)]["r"].iloc[0]) for c, ct, _ in groups]
    r_meas, r_cal, r_pb = get_r("bulk2scDiff_measured"), get_r("bulk2scDiff"), get_r("PBISC")

    apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=1.5))
    fig, ax = plt.subplots(figsize=(8.2, 3.35))
    fig.subplots_adjust(left=0.11, right=0.98, top=0.79, bottom=0.20)
    x = np.arange(len(groups)); bw = 0.27
    ax.axhline(0.0, color="#666666", lw=0.9)
    ax.axvline(3.5, color="#D0D8E0", ls="--", lw=1.1)
    ax.bar(x - bw, r_meas, width=bw * 0.92, color="#42949E", edgecolor="none", label="bulk2scDiff (measured)")
    ax.bar(x, r_cal, width=bw * 0.92, color="#9A4D8E", edgecolor="none", label="bulk2scDiff (calibrated)")
    ax.bar(x + bw, r_pb, width=bw * 0.92, color="#0F4D92", edgecolor="none", alpha=0.88, label="PBiSC (paired LoRA)")
    for xi, v in zip(x - bw, r_meas):
        ax.text(xi, v + (0.025 if v >= 0 else -0.025), f"{v:.2f}", ha="center", va="bottom" if v >= 0 else "top", fontsize=7.2, color="#2C6B73")
    for xi, v in zip(x, r_cal):
        ax.text(xi, v + 0.025, f"{v:.2f}", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#7A3670")
    for xi, v in zip(x + bw, r_pb):
        ax.text(xi, v + 0.025, f"{v:.2f}", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#0F4D92")
    ax.set_xticks(x); ax.set_xticklabels([g[2] for g in groups], fontsize=9.5)
    ax.set_ylabel("Unpaired logFC r vs Real", fontsize=10.2)
    ax.set_ylim(-0.15, 0.88); ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8])
    ax.set_title("60k Welch DEG | Calibration rescues Sepsis r, but large gap to PBiSC remains", fontsize=11.0, fontweight="bold", loc="left", pad=18, color="#163149")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 1.15), ncol=3, fontsize=8.8, frameon=False, handlelength=1.2, columnspacing=1.0)
    saved += finalize_figure(fig, Path(fig_dir) / "QC_Fig9A_Bulk2scDiff_Cal_vs_Meas_DEG", formats=formats)

    # QC_Fig9B: Gene-level calibration shifts
    gm_s = pd.read_csv(TAB_DIR / "qc_gene_means_sepsis.csv").set_index("gene")
    gm_c = pd.read_csv(TAB_DIR / "qc_gene_means_covid.csv").set_index("gene")
    genes = ["HBB", "JCHAIN", "MZB1", "TXNDC5", "DERL3", "DDX3Y", "USP9Y", "RPS4Y1"]
    lfc_s = [float(np.log2((gm_s.loc[g, "bulk2scDiff_cal"] + 1e-4) / (gm_s.loc[g, "bulk2scDiff_measured"] + 1e-4))) for g in genes]
    lfc_c = [float(np.log2((gm_c.loc[g, "bulk2scDiff_cal"] + 1e-4) / (gm_c.loc[g, "bulk2scDiff_measured"] + 1e-4))) for g in genes]

    fig, ax = plt.subplots(figsize=(8.2, 3.45))
    fig.subplots_adjust(left=0.14, right=0.97, top=0.79, bottom=0.19)
    y = np.arange(len(genes))[::-1]; bh = 0.36
    ax.axvline(0.0, color="#4D6274", lw=1.0); ax.axhline(2.5, color="#D0D8E0", ls="--", lw=1.0)
    ax.barh(y + bh / 2, lfc_s, height=bh, color="#9A4D8E", edgecolor="none", label="Sepsis (cal / measured)")
    ax.barh(y - bh / 2, lfc_c, height=bh, color="#42949E", edgecolor="none", label="COVID-19 (cal / measured)")
    for yi, vs, vc in zip(y, lfc_s, lfc_c):
        ax.text(vs + (0.12 if vs >= 0 else -0.12), yi + bh / 2, f"{vs:+.2f}", ha="left" if vs >= 0 else "right", va="center", fontsize=7.6, fontweight="bold", color="#7A3670")
        ax.text(vc + (0.12 if vc >= 0 else -0.12), yi - bh / 2, f"{vc:+.2f}", ha="left" if vc >= 0 else "right", va="center", fontsize=7.6, color="#2C6B73")
    ax.text(5.45, 5.2, "Plasma / Erythroid\nscale rescue", ha="right", va="center", fontsize=8.8, color="#4D6274", style="italic")
    ax.text(5.45, 1.0, "5-donor Y-chr\nover-shift (drift)", ha="right", va="center", fontsize=8.8, color="#B64342", style="italic")
    ax.set_yticks(y); ax.set_yticklabels(genes, fontsize=9.8, style="italic", fontweight="bold")
    ax.set_xlim(-3.3, 5.7)
    ax.set_xlabel(r"$\log_2$ (bulk2scDiff calibrated / measured mean UMI)", fontsize=10.2)
    ax.set_title("Gene-level calibration shifts: Ig/HBB rescue vs 5-donor sex-gene drift", fontsize=11.0, fontweight="bold", loc="left", pad=18, color="#163149")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 1.15), ncol=2, fontsize=9.0, frameon=False, handlelength=1.4)
    saved += finalize_figure(fig, Path(fig_dir) / "QC_Fig9B_Bulk2scDiff_Gene_Shifts", formats=formats)
    return saved


def render_all_qc(fig_dir=DEFAULT_FIG_DIR, formats=("png", "pdf", "svg")):
    saved = []
    saved += plot_qc_fig1(fig_dir, formats)
    saved += plot_qc_fig2(fig_dir, formats)
    saved += plot_qc_fig3(fig_dir, formats)
    saved += plot_qc_fig4(fig_dir, formats)
    saved += plot_qc_fig5(fig_dir, formats)
    saved += plot_qc_fig6_and_7(fig_dir, formats)
    saved += plot_qc_fig8_and_9(fig_dir, formats)
    saved += plot_qc_qa_mechanisms(fig_dir, formats)
    return saved


if __name__ == "__main__":
    out = render_all_qc()
    print(f"Rendered {len(out)} QC output files to {DEFAULT_FIG_DIR}")
