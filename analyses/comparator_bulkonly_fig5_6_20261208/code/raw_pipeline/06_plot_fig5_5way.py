"""Generate ALL 5-way Figure 5 (+ Supplementary Figs. 14-17) publication-ready figures
comparing Real, PBISC, scSemiProfiler, Bulk2SC, and bulk2scDiff.

Outputs under figures/ (PNG 300 DPI + vector PDF + vector SVG):
  1. Fig5_Part1_Manifold_Expression_Depth_iLISI
  2. Fig5_Part2_Donor_Fractions_All6Types
  3. Fig5_Part3A_Published_Disease_Programs
  4. Fig5_Part3B_12Gene_Disease_Heatmaps
  5. Fig5_Part4A_DEG_Fidelity_Summary
  6. Fig5_Part4B_Volcano_Grid_Sepsis
  7. Fig5_Part4C_Volcano_Grid_COVID
"""
import sys
from pathlib import Path

ROOT = Path(r"F:\PBISC")
sys.path.insert(0, str(ROOT / ".analysis_runtime"))
sys.path.insert(0, str(ROOT / "comparator_bulkonly_fig5_6_analysis_20261207/code"))

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from style_5way import (
    PALETTE, SRC_COL, SRC_SHORT, SRC_MK, SOURCES_5, SOURCES_5B, GEN_SOURCES_4,
    CT6_ORDER, CT6_SHORT, CT6_COL, CT4_ORDER,
    apply_publication_style, panel_label, panel_title, finalize_figure, FigureStyle,
)

ANN_PBISC = ROOT / "deliverables/annotated_h5ad_20261112"
OUT_ROOT = ROOT / "comparator_bulkonly_fig5_6_analysis_20261207"
TAB_DIR = OUT_ROOT / "tables"
DEG_DIR = TAB_DIR / "deg_5way"
UMAP_DIR = OUT_ROOT / "annotated/umaps"
FIG_DIR = OUT_ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

CT4_FILE = {"T cell": "Tcell", "B cell": "Bcell", "NK cell": "NKcell", "Monocyte": "Monocyte"}

FIXED12 = {
    ("sepsis", "T cell"): ["NFKBIA", "SOCS3", "NFKBIZ", "PIM1", "CISH", "STAT2", "GBP4", "IFIT1", "RASGRP1", "ITGAL", "SH2D1A", "CD3G"],
    ("sepsis", "B cell"): ["NFKBIA", "CDKN1A", "RHOB", "SOCS3", "SESN1", "FKBP5", "IFIT1", "MEF2C", "SYK", "TLR10", "PRKCB", "PLD4"],
    ("sepsis", "Monocyte"): ["C1QB", "IL1R2", "C1QA", "CXCL2", "HLA-DQB1", "HLA-DRA", "HLA-DQA1", "HLA-DPB1", "IFITM2", "STAT2", "GBP5", "STAT1"],
    ("sepsis", "NK cell"): ["CCL4", "NFKBIA", "CCL3", "TNF", "KIR2DL4", "TNFRSF18", "IL2RB", "IL18RAP", "RHOB", "ATF3", "CDKN1A", "FKBP5"],
    ("covid", "T cell"): ["IFI6", "ISG15", "IFI44L", "MX1", "XAF1", "IRF7", "IFIT3", "OAS1", "CISH", "LAG3", "PIM1", "NR4A2"],
    ("covid", "B cell"): ["IFI44L", "IFITM1", "IFI6", "ISG15", "XAF1", "MX1", "IFIT3", "STAT1", "CD38", "FCRL5", "GPR183", "NR4A2"],
    ("covid", "Monocyte"): ["IFI27", "IFITM1", "ISG15", "IFI6", "MX1", "IFIT3", "PLAC8", "S100A8", "S100A9", "CD163", "S100A12", "IL1B"],
    ("covid", "NK cell"): ["IFI6", "IFI44L", "MX1", "ISG15", "XAF1", "IFIT3", "OAS1", "IRF7", "LAG3", "FOS", "NR4A2", "NFKBIA"],
}

CMAP_DIV = LinearSegmentedColormap.from_list("pbisc_div", ["#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B"], N=256)


def _load_umap(coh, method):
    if method == "PBISC":
        df = pd.read_csv(ANN_PBISC / f"support/umap_{coh}_post_harmony.csv.gz")
        df["source"] = np.where(df["source"].astype(str) == "real_A", "Real A", "PBISC")
        if "six_type" not in df.columns:
            for c in ("six", "six_tr", "celltype_broad"):
                if c in df.columns:
                    df["six_type"] = df[c]
                    break
        return df[["source", "six_type", "fine", "umap1", "umap2"]].copy()
    fn = {"scSemiProfiler": "scSemiProfiler", "Bulk2SC": "bulk2sc", "bulk2scDiff": "bulk2scdiff_cal"}[method]
    df = pd.read_csv(UMAP_DIR / f"umap_{fn}_{coh}_post_harmony.csv.gz")
    df["source"] = np.where(df["source"].astype(str) == "Real A", "Real A", method)
    return df[["source", "six_type", "fine", "umap1", "umap2"]].copy()


def _clean_umap_ax(ax, df):
    x0, x1 = float(df["umap1"].min()), float(df["umap1"].max())
    y0, y1 = float(df["umap2"].min()), float(df["umap2"].max())
    xm, ym = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
    half = 0.54 * max(x1 - x0, y1 - y0)
    ax.set_xlim(xm - half, xm + half)
    ax.set_ylim(ym - half, ym + half)
    ax.set_box_aspect(1)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
    ax.annotate("", xy=(0.18, 0.02), xytext=(0.02, 0.02), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", lw=1.0, color="#333333", shrinkA=0, shrinkB=0))
    ax.annotate("", xy=(0.02, 0.18), xytext=(0.02, 0.02), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", lw=1.0, color="#333333", shrinkA=0, shrinkB=0))


# ==================== Fig 5 Part 1A: Post-Harmony UMAPs (Source & Six Cell Types) ====================
def plot_fig5_part1a_umaps():
    apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=1.4))
    fig, axes = plt.subplots(4, 4, figsize=(15.5, 15.8))
    plt.subplots_adjust(wspace=0.10, hspace=0.22, top=0.92, bottom=0.05, left=0.04, right=0.98)

    methods = ["PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]
    rng = np.random.default_rng(20261207)

    for c_idx, (coh, coh_lab) in enumerate([("sepsis", "Sepsis"), ("covid", "COVID-19")]):
        r_src = c_idx * 2
        r_ct = c_idx * 2 + 1
        for m_idx, meth in enumerate(methods):
            df = _load_umap(coh, meth)
            # Sample up to 25k per source for clean crisp scatter
            parts = []
            for _, g in df.groupby("source"):
                parts.append(g.sample(min(25000, len(g)), random_state=42))
            sub = pd.concat(parts, ignore_index=True).sample(frac=1.0, random_state=7)

            # Row: Source
            ax = axes[r_src, m_idx]
            cols = np.where(sub["source"] == "Real A", "#B5B5B5", SRC_COL[meth])
            ax.scatter(sub["umap1"], sub["umap2"], c=cols, s=0.7, alpha=0.45, lw=0, rasterized=True)
            _clean_umap_ax(ax, df)
            ax.set_title(f"{coh_lab} · Real A vs {meth}", fontsize=10.5, fontweight="bold", color=PALETTE["gray_3"], pad=4)
            if m_idx == 0:
                ax.text(-0.08, 0.5, f"{coh_lab}\nBy source", transform=ax.transAxes, rotation=90,
                        ha="center", va="center", fontsize=10.5, fontweight="bold", color=PALETTE["gray_3"])

            # Row: Six cell types
            ax2 = axes[r_ct, m_idx]
            ct_cols = sub["six_type"].astype(str).map(CT6_COL).fillna("#9A9A9A").to_numpy()
            ax2.scatter(sub["umap1"], sub["umap2"], c=ct_cols, s=0.7, alpha=0.55, lw=0, rasterized=True)
            _clean_umap_ax(ax2, df)
            ax2.set_title(f"{coh_lab} · {meth} (six types)", fontsize=10.0, color=PALETTE["gray_2"], pad=3)
            if m_idx == 0:
                ax2.text(-0.08, 0.5, f"{coh_lab}\nSix types", transform=ax2.transAxes, rotation=90,
                         ha="center", va="center", fontsize=10.5, fontweight="bold", color=PALETTE["gray_3"])

    # Legends at top & bottom
    src_h = [Line2D([], [], marker="o", ls="", color="#B5B5B5", ms=7, label="Real A")] + [
        Line2D([], [], marker="o", ls="", color=SRC_COL[m], ms=7, label=m) for m in methods
    ]
    fig.legend(handles=src_h, loc="upper center", bbox_to_anchor=(0.5, 0.962), ncol=5, fontsize=10.5, handletextpad=0.3)

    ct_h = [Patch(facecolor=CT6_COL[ct], label=CT6_SHORT[ct]) for ct in CT6_ORDER]
    fig.legend(handles=ct_h, loc="lower center", bbox_to_anchor=(0.5, 0.008), ncol=6, fontsize=10.5, handlelength=1.2)

    fig.suptitle("Figure 5 (Part 1A). Post-Harmony display UMAPs across all four bulk-to-single-cell generators vs Real A",
                 fontsize=13.5, fontweight="bold", x=0.04, y=0.988, ha="left", color=PALETTE["gray_3"])
    finalize_figure(fig, FIG_DIR / "Fig5_Part1A_PostHarmony_UMAPs_5way")


# ==================== Fig 5 Part 1B: Gene Profile, Depth, Pre-PCA iLISI, Stacked Composition ====================
def plot_fig5_part1b_expr_depth_ilisi_comp():
    apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=1.5))
    fig = plt.figure(figsize=(17.0, 12.2))
    gs = GridSpec(3, 4, figure=fig, height_ratios=[1.05, 0.95, 1.05], wspace=0.32, hspace=0.45,
                  top=0.90, bottom=0.07, left=0.06, right=0.98)

    mat_df = pd.read_csv(TAB_DIR / "qc_matrix_summary_all_sources.csv")
    ilisi_df = pd.read_csv(TAB_DIR / "fig5_pre_pca_ilisi_5way.csv")
    comp_sum = pd.read_csv(TAB_DIR / "fig5_composition_5way_summary.csv")
    l1_df = pd.read_csv(TAB_DIR / "fig5_composition_L1_vs_RealB.csv")

    src_map_qc = {"Real": "Real", "PBISC": "PBISC", "scSemiProfiler": "scSemiProfiler", "Bulk2SC": "Bulk2SC", "bulk2scDiff": "bulk2scDiff_cal"}

    # Row 0: Gene mean rank profile (Sepsis, COVID) & RNA depth KDE (Sepsis, COVID)
    for c_idx, (coh, coh_lab) in enumerate([("sepsis", "Sepsis"), ("covid", "COVID-19")]):
        gm = pd.read_csv(TAB_DIR / f"qc_gene_means_{coh}.csv")
        sub_m = mat_df[mat_df["cohort"] == coh].set_index("source")
        rk = gm["rank_in_Real"].to_numpy()

        # Gene profile (Fig 5f, h)
        ax = fig.add_subplot(gs[0, c_idx * 2])
        y_r = np.expm1(pd.Series(np.log1p(gm["Real"].to_numpy())).rolling(101, center=True, min_periods=15).mean())
        ax.plot(rk, y_r, color=SRC_COL["Real"], lw=2.3, label="Real", zorder=6)
        for src in GEN_SOURCES_4:
            qkey = src_map_qc[src]
            vals = gm[qkey].to_numpy(float)
            sm = np.expm1(pd.Series(np.log1p(vals)).rolling(101, center=True, min_periods=15).mean())
            rv = float(sub_m.loc[qkey, "gene_mean_log1p_pearson_r_vs_Real"])
            ax.plot(rk, sm, color=SRC_COL[src], lw=1.9, label=f"{SRC_SHORT[src]} (r={rv:.3f})", zorder=5 if src == "PBISC" else 4)
        ax.set_yscale("symlog", linthresh=1e-4)
        ax.set_ylim(-1e-5, 250)
        ax.set_xlim(1, len(gm))
        ax.set_xticks([1, 2000, 4000, len(gm)])
        ax.set_xlabel("Gene rank in Real")
        ax.set_ylabel("Mean UMI / cell")
        panel_title(ax, f"{coh_lab} · gene expression profile", size=11.0)
        panel_label(ax, "a" if c_idx == 0 else "c", x=-0.18, y=1.06, size=14)
        ax.legend(loc="lower left", fontsize=8.0, handlelength=1.4, labelspacing=0.2)

        # RNA depth KDE (Fig 5g, i)
        ax2 = fig.add_subplot(gs[0, c_idx * 2 + 1])
        npz = np.load(OUT_ROOT / f"annotated/qc_umi_gpc_{coh}.npz")
        grid = np.linspace(1.3, 5.5, 350)
        for src in SOURCES_5:
            qkey = src_map_qc[src]
            vals = npz[f"umi_{qkey}"]
            lv = np.log10(1.0 + vals)
            if len(lv) > 80000:
                lv = np.random.default_rng(42).choice(lv, 80000, replace=False)
            kde = gaussian_kde(lv, bw_method=0.06 / max(lv.std(), 1e-6))
            ax2.plot(grid, kde(grid), color=SRC_COL[src], lw=2.0 if src in ("Real", "PBISC") else 1.7,
                     label=f"{SRC_SHORT[src]} ({int(np.median(vals)):,})")
            ax2.axvline(np.log10(1.0 + np.median(vals)), color=SRC_COL[src], ls=":", lw=0.9, alpha=0.65)
        ax2.set_xlim(1.4, 5.3)
        ax2.set_xticks([2, 3, 4, 5])
        ax2.set_xticklabels([r"$10^2$", r"$10^3$", r"$10^4$", r"$10^5$"])
        ax2.set_xlabel("Source-native UMI / cell (log)")
        ax2.set_ylabel("Density")
        panel_title(ax2, f"{coh_lab} · RNA depth (full sources)", size=11.0)
        panel_label(ax2, "b" if c_idx == 0 else "d", x=-0.18, y=1.06, size=14)
        ax2.legend(loc="upper right", fontsize=8.0, handlelength=1.3, labelspacing=0.2)

    # Row 1: Pre-PCA iLISI (cols 0-1) + Composition L1 vs Real B (cols 2-3)
    ax_il = fig.add_subplot(gs[1, :2])
    srcs_il = ["Real B", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff", "bulk2scDiff_measured"]
    x_grp = np.array([0.0, 1.0])
    bw = 0.13
    for i, s in enumerate(srcs_il):
        offs = (i - (len(srcs_il) - 1) / 2.0) * bw
        vals, sds = [], []
        for coh in ["sepsis", "covid"]:
            row = ilisi_df[(ilisi_df["cohort"] == coh) & (ilisi_df["source"] == s)].iloc[0]
            vals.append(float(row["ilisi_mean_of_medians"]))
            sds.append(float(row["ilisi_sd_of_medians"]))
        bars = ax_il.bar(x_grp + offs, vals, width=bw * 0.90, yerr=sds, capsize=2.5,
                         color=SRC_COL[s], edgecolor="#272727", lw=0.8, label=SRC_SHORT[s],
                         hatch="//" if s == "bulk2scDiff_measured" else None)
        for bx, bv in zip(x_grp + offs, vals):
            ax_il.text(bx, bv + 0.04, f"{bv:.2f}", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#272727")
    ax_il.axhline(1.0, color="#666666", ls="--", lw=1.1)
    ax_il.set_ylim(0, 2.05)
    ax_il.set_xticks(x_grp)
    ax_il.set_xticklabels(["Sepsis (Ye 2026)", "COVID-19 (Imperial ESKD)"], fontsize=11)
    ax_il.set_ylabel("Pre-Harmony iLISI vs Real A (↑ more mixing)")
    panel_title(ax_il, "Native source mixing · pre-integration 30D PCA iLISI (dashed = 1.0, no mixing)", size=11.0)
    panel_label(ax_il, "e", x=-0.08, y=1.06, size=14)
    ax_il.legend(loc="upper right", ncol=3, fontsize=8.2, handlelength=1.4)

    ax_l1 = fig.add_subplot(gs[1, 2:])
    cats_l1 = [("sepsis", "control", "Sepsis\nControl"), ("sepsis", "case", "Sepsis\nCase"),
               ("covid", "control", "COVID\nControl"), ("covid", "case", "COVID\nCase")]
    x_l1 = np.arange(len(cats_l1))
    bw2 = 0.19
    for i, s in enumerate(GEN_SOURCES_4):
        offs = (i - 1.5) * bw2
        vals = [float(l1_df[(l1_df["cohort"] == c) & (l1_df["condition"] == cd) & (l1_df["source"] == s)]["composition_L1_vs_RealB"].iloc[0])
                for c, cd, _ in cats_l1]
        ax_l1.bar(x_l1 + offs, vals, width=bw2 * 0.90, color=SRC_COL[s], edgecolor="#272727", lw=0.8, label=SRC_SHORT[s])
        for bx, bv in zip(x_l1 + offs, vals):
            ax_l1.text(bx, bv + 0.012, f"{bv:.2f}", ha="center", va="bottom", fontsize=8.0, color="#272727")
    ax_l1.set_xticks(x_l1)
    ax_l1.set_xticklabels([lbl for _, _, lbl in cats_l1], fontsize=10)
    ax_l1.set_ylim(0, max(l1_df["composition_L1_vs_RealB"].max() * 1.28, 1.12))
    ax_l1.set_ylabel("6-type composition L1 vs Real B (↓ better)")
    panel_title(ax_l1, "Donor-balanced 6-type composition L1 error vs Real B", size=11.0)
    panel_label(ax_l1, "f", x=-0.08, y=1.06, size=14)
    ax_l1.legend(loc="upper left", ncol=2, fontsize=8.5)

    # Row 2: Stacked 6-type composition bars (Sepsis Control/Case, COVID Control/Case) across all 5 sources
    for idx_p, (coh, cond, title_p, let) in enumerate([
        ("sepsis", "control", "Sepsis · Control", "g"),
        ("sepsis", "case", "Sepsis · Case", "h"),
        ("covid", "control", "COVID-19 · Control", "i"),
        ("covid", "case", "COVID-19 · Case", "j"),
    ]):
        ax = fig.add_subplot(gs[2, idx_p])
        sub = comp_sum[(comp_sum["cohort"] == coh) & (comp_sum["condition"] == cond)]
        y_pos = np.arange(len(SOURCES_5B))[::-1]
        for yi, src in zip(y_pos, SOURCES_5B):
            left = 0.0
            srow = sub[sub["source"] == src].set_index("cell_type")
            for ct in CT6_ORDER:
                v = float(srow.loc[ct, "mean"])
                ax.barh(yi, v, left=left, height=0.64, color=CT6_COL[ct], edgecolor="white", lw=0.5)
                left += v
        ax.set_yticks(y_pos)
        ax.set_yticklabels([SRC_SHORT[s] for s in SOURCES_5B], fontsize=9.8, fontweight="bold")
        for tick, src in zip(ax.get_yticklabels(), SOURCES_5B):
            tick.set_color(SRC_COL[src])
        ax.set_xlim(0, 100)
        ax.set_xticks([0, 50, 100])
        ax.set_xticklabels(["0%", "50%", "100%"])
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
        panel_title(ax, title_p, size=11.0)
        panel_label(ax, let, x=-0.22, y=1.05, size=14)

    ct_h = [Patch(facecolor=CT6_COL[ct], label=CT6_SHORT[ct]) for ct in CT6_ORDER]
    fig.legend(handles=ct_h, loc="lower center", bbox_to_anchor=(0.5, 0.008), ncol=6, fontsize=10.5, handlelength=1.4)
    fig.suptitle("Figure 5 (Part 1B). Gene profiles, RNA depth, pre-Harmony PCA iLISI, and 6-type composition (5-way)",
                 fontsize=13.5, fontweight="bold", x=0.06, y=0.965, ha="left", color=PALETTE["gray_3"])
    finalize_figure(fig, FIG_DIR / "Fig5_Part1B_Expression_Depth_iLISI_Composition_5way")


# ==================== Fig 5 Part 2: Donor-Level Fractions Across All 6 Broad Cell Types ====================
def plot_fig5_part2_donor_fractions():
    apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=1.5))
    units = pd.read_csv(TAB_DIR / "fig5_composition_5way_units.csv")
    boot = pd.read_csv(TAB_DIR / "fig5_composition_5way_bootstrap.csv")

    fig, axes = plt.subplots(2, 3, figsize=(17.5, 10.5))
    plt.subplots_adjust(wspace=0.22, hspace=0.38, top=0.87, bottom=0.09, left=0.05, right=0.98)
    rng = np.random.default_rng(20261207)

    groups = [("sepsis", "control", "Sepsis\nCtl"), ("sepsis", "case", "Sepsis\nCase"),
              ("covid", "control", "COVID\nCtl"), ("covid", "case", "COVID\nCase")]
    ylims = {"T cell": (0, 108), "B cell": (0, 62), "Monocyte": (0, 72), "NK cell": (0, 60), "DC": (0, 26), "Other": (0, 34)}

    for idx, ct in enumerate(CT6_ORDER):
        ax = axes[idx // 3, idx % 3]
        ax.axvline(1.5, color="#D8D8D8", ls="--", lw=1.0, zorder=0)
        ymax_data = ylims[ct][1]
        for gi, (coh, cond, _) in enumerate(groups):
            sub_u = units[(units["cohort"] == coh) & (units["condition"] == cond)]
            sub_b = boot[(boot["cohort"] == coh) & (boot["condition"] == cond) & (boot["cell_type"] == ct)].set_index("source")
            for si, src in enumerate(SOURCES_5B):
                xpos = gi + (si - 2.0) * 0.16
                vals = sub_u.loc[sub_u["source"] == src, ct].to_numpy(float)
                jit = rng.uniform(-0.04, 0.04, size=len(vals))
                ax.scatter(xpos + jit, vals, s=11, color=SRC_COL[src], alpha=0.45, lw=0, rasterized=True)
                mu, sd = float(np.mean(vals)), float(np.std(vals, ddof=1))
                ax.errorbar(xpos, mu, yerr=sd, fmt="o", ms=3.5, color="black", ecolor="black", elinewidth=1.1, capsize=2.0, zorder=5)
                if src != "Real B" and src in sub_b.index:
                    star = str(sub_b.loc[src, "stars_48"])
                    if star != "ns":
                        ax.text(xpos, ymax_data * 0.93, star, ha="center", va="bottom", fontsize=7.5,
                                fontweight="bold", color=SRC_COL[src])
        ax.set_xlim(-0.55, 3.55)
        ax.set_ylim(ylims[ct])
        ax.set_xticks(np.arange(4))
        ax.set_xticklabels([g[2] for g in groups], fontsize=9.8)
        ax.set_ylabel(f"{CT6_SHORT[ct]} (%)")
        panel_title(ax, f"{ct} (% of PBMCs)", size=11.5)
        panel_label(ax, chr(ord("a") + idx), x=-0.14, y=1.05, size=14)

    leg_h = [Line2D([], [], marker="o", ls="", color=SRC_COL[s], ms=6.5, label=s) for s in SOURCES_5B]
    fig.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.5, 0.935), ncol=5, fontsize=10.5, handletextpad=0.3)
    fig.text(0.05, 0.015,
             "Each point = donor × condition unit (visit-averaged); black marks = mean ± s.d. Stars above columns: two-sided centered patient-block bootstrap vs Real B (49,999 resamples, within-cohort BH q across 48 tests: * q<0.05, ** q<0.01, *** q<0.001).",
             fontsize=9.0, color=PALETTE["gray_1"])
    fig.suptitle("Figure 5 (Part 2). Donor-level PBMC fractions across all six broad cell types (5-way)",
                 fontsize=13.5, fontweight="bold", x=0.05, y=0.975, ha="left", color=PALETTE["gray_3"])
    finalize_figure(fig, FIG_DIR / "Fig5_Part2_Donor_Fractions_All6Types_5way")


# ==================== Fig 5 Part 3A: Published Disease Programs (Fig 5n, o) ====================
def plot_fig5_part3a_published_programs():
    apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=1.5))
    df = pd.read_csv(TAB_DIR / "fig5_published_disease_signals_5way.csv")

    fig, axes = plt.subplots(1, 2, figsize=(17.2, 8.6))
    plt.subplots_adjust(wspace=0.52, top=0.79, bottom=0.10, left=0.22, right=0.98)

    offsets = np.linspace(-0.28, 0.28, len(SOURCES_5B))

    for c_idx, (coh, title_c, xlim) in enumerate([
        ("sepsis", "Sepsis · published signals (Ye et al. 2026)", (-5.2, 5.6)),
        ("covid", "COVID-19 · published signals (Stephenson et al. 2025)", (-2.6, 5.2)),
    ]):
        ax = axes[c_idx]
        sub = df[df["cohort"] == coh].copy()
        # Preserve exact row order
        progs = sub[["cell_type", "program_label", "published_direction"]].drop_duplicates().reset_index(drop=True)
        n_rows = len(progs)

        for ri, pr in progs.iterrows():
            y_base = n_rows - 1 - ri
            # Alternating light background + published-side shaded half
            if pr["published_direction"] == "up":
                ax.axhspan(y_base - 0.42, y_base + 0.42, xmin=(0 - xlim[0]) / (xlim[1] - xlim[0]), xmax=1.0,
                           color="#F0F2F5", zorder=0)
            else:
                ax.axhspan(y_base - 0.42, y_base + 0.42, xmin=0.0, xmax=(0 - xlim[0]) / (xlim[1] - xlim[0]),
                           color="#F0F2F5", zorder=0)

            for si, src in enumerate(SOURCES_5B):
                row = sub[(sub["cell_type"] == pr["cell_type"]) & (sub["program_label"] == pr["program_label"]) & (sub["source"] == src)]
                if len(row) == 0 or not np.isfinite(row["mean_diff"].iloc[0]):
                    continue
                r0 = row.iloc[0]
                yy = y_base - offsets[si]
                diff = float(r0["mean_diff"])
                lo, hi = float(r0["ci95_lo"]), float(r0["ci95_hi"])
                sig = bool(r0["sig_published_side"])
                col = SRC_COL[src]
                ax.plot([lo, hi], [yy, yy], color=col, lw=1.5, alpha=0.85, zorder=3)
                ax.scatter(diff, yy, s=48, marker=SRC_MK[src],
                           facecolor=col if sig else "white", edgecolor=col, lw=1.4, zorder=4)

        ax.axvline(0.0, color="#4D4D4D", ls="--", lw=1.1, zorder=1)
        ax.set_xlim(xlim)
        ax.set_ylim(-0.55, n_rows - 0.45)
        ax.set_yticks(np.arange(n_rows))
        ylabels = [f"[{r['cell_type'].replace(' cell', '').replace('Monocyte', 'Mono')}]  {r['program_label']}"
                   for _, r in progs.iloc[::-1].iterrows()]
        ax.set_yticklabels(ylabels, fontsize=9.8)
        ax.set_xlabel(r"$\log_2$ FC (case − control) with 95% Welch CI")
        ax.set_title(title_c, fontsize=11.5, fontweight="bold", loc="left", pad=22, color=PALETTE["gray_3"])
        panel_label(ax, "a" if c_idx == 0 else "b", x=-0.42, y=1.08, size=15)

        # Print per-source reproduced count summary box cleanly below panel title
        cnts = sub.groupby("source")["sig_published_side"].sum().to_dict()
        summary_txt = "  |  ".join([f"{SRC_SHORT[s]}: {int(cnts.get(s, 0))}/{n_rows}" for s in SOURCES_5B])
        ax.text(0.0, 1.012, f"Reproduced (P < 0.05 on published side): {summary_txt}",
                transform=ax.transAxes, ha="left", va="bottom", fontsize=8.4, color=PALETTE["gray_2"])

    leg_h = [Line2D([], [], marker=SRC_MK[s], ls="-", color=SRC_COL[s], mfc=SRC_COL[s], mec=SRC_COL[s], ms=6.5, lw=1.5, label=s)
             for s in SOURCES_5B] + [
        Line2D([], [], marker="o", ls="", color="#555555", mfc="#555555", ms=6, label="Filled: P < 0.05 (published side)"),
        Line2D([], [], marker="o", ls="", color="#555555", mfc="white", ms=6, label="Open: not significant"),
    ]
    fig.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.55, 0.945), ncol=4, fontsize=9.8)
    fig.suptitle("Figure 5 (Part 3A). Published cell-type disease programs across all five sources (donor–condition Welch test)",
                 fontsize=13.5, fontweight="bold", x=0.04, y=0.985, ha="left", color=PALETTE["gray_3"])
    finalize_figure(fig, FIG_DIR / "Fig5_Part3A_Published_Disease_Programs_5way")


# ==================== Fig 5 Part 3B: 12-Gene Disease-Program Heatmaps (Supp Fig 15b-i) ====================
def plot_fig5_part3b_12gene_heatmaps():
    apply_publication_style(FigureStyle(font_size=9.5, axes_linewidth=1.1))
    fig, axes = plt.subplots(2, 4, figsize=(18.5, 11.2))
    plt.subplots_adjust(wspace=0.32, hspace=0.34, top=0.88, bottom=0.07, left=0.06, right=0.94)

    def hex_rgb(hx):
        hx = hx.lstrip("#")
        return [int(hx[i:i+2], 16) / 255.0 for i in (0, 2, 4)]

    im_ref = None
    for r_idx, (coh, coh_lab) in enumerate([("sepsis", "Sepsis"), ("covid", "COVID-19")]):
        npz = np.load(TAB_DIR / f"fig5_supp15_12gene_heatmaps_{coh}.npz", allow_pickle=True)
        for c_idx, ct in enumerate(CT4_ORDER):
            ax = axes[r_idx, c_idx]
            genes = list(npz[f"{ct}__genes"])
            mats, src_tags, cond_tags = [], [], []
            bounds = []
            cur = 0
            for src in SOURCES_5B:
                zm = npz[f"{ct}__{src}__z"]
                cd = npz[f"{ct}__{src}__cond"]
                if zm.shape[0] == 0:
                    continue
                mats.append(zm.T)  # (12, n_donors)
                src_tags.extend([src] * zm.shape[0])
                cond_tags.extend(list(cd))
                cur += zm.shape[0]
                bounds.append(cur)
            M = np.hstack(mats)
            im_ref = ax.imshow(np.clip(M, -2.5, 2.5), cmap=CMAP_DIV, vmin=-2.5, vmax=2.5,
                               aspect="auto", interpolation="nearest", rasterized=True)
            for b in bounds[:-1]:
                ax.axvline(b - 0.5, color="#272727", lw=1.0)
            ax.set_yticks(np.arange(len(genes)))
            ax.set_yticklabels(genes, fontsize=8.3, style="italic")
            ax.set_xticks([])
            for sp_ in ax.spines.values():
                sp_.set_visible(True)
                sp_.set_linewidth(0.8)
                sp_.set_edgecolor("#4D4D4D")

            # Add top strips (condition + source) using inset axes
            pos = ax.get_position()
            st_h = 0.012
            ax_c = fig.add_axes([pos.x0, pos.y1 + 0.003, pos.width, st_h])
            ax_s = fig.add_axes([pos.x0, pos.y1 + 0.003 + st_h + 0.002, pos.width, st_h])
            c_rgb = np.array([hex_rgb("#D9D9D9" if c == "control" else "#333333") for c in cond_tags])[None, :, :]
            s_rgb = np.array([hex_rgb(SRC_COL[s]) for s in src_tags])[None, :, :]
            ax_c.imshow(c_rgb, aspect="auto", interpolation="nearest", rasterized=True)
            ax_s.imshow(s_rgb, aspect="auto", interpolation="nearest", rasterized=True)
            for a_ in (ax_c, ax_s):
                a_.set_xticks([]); a_.set_yticks([])
                for sp_ in a_.spines.values():
                    sp_.set_visible(True); sp_.set_linewidth(0.5); sp_.set_edgecolor("#777777")
            fig.text(pos.x0, pos.y1 + 0.003 + 2 * st_h + 0.008, f"{coh_lab} · {ct}",
                     fontsize=10.8, fontweight="bold", color=PALETTE["gray_3"], ha="left", va="bottom")

    cax = fig.add_axes([0.955, 0.25, 0.012, 0.50])
    cb = fig.colorbar(im_ref, cax=cax)
    cb.set_ticks([-2.5, 0, 2.5])
    cb.set_label("Real-B-standardized z (clipped ±2.5)", fontsize=10)

    leg_h = [Patch(facecolor=SRC_COL[s], label=s) for s in SOURCES_5B] + [
        Patch(facecolor="#D9D9D9", edgecolor="#666666", label="Control"),
        Patch(facecolor="#333333", label="Case"),
    ]
    fig.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.50, 0.952), ncol=7, fontsize=9.8)
    fig.suptitle("Figure 5 (Part 3B). Twelve fixed disease-program genes per cell type across all five sources (Supp Fig. 15b–i extension)",
                 fontsize=13.5, fontweight="bold", x=0.06, y=0.985, ha="left", color=PALETTE["gray_3"])
    finalize_figure(fig, FIG_DIR / "Fig5_Part3B_12Gene_Disease_Heatmaps_5way")


# ==================== Fig 5 Part 4A: DEG Fidelity Summary (Fig 5r-t + Supp 16b, 17b) ====================
def plot_fig5_part4a_deg_summary():
    apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=1.5))
    df = pd.read_csv(TAB_DIR / "fig5_deg_fidelity_5way.csv")
    df = df[df["source"].isin(GEN_SOURCES_4)].copy()

    fig, axes = plt.subplots(2, 3, figsize=(17.5, 10.2))
    plt.subplots_adjust(wspace=0.26, hspace=0.40, top=0.87, bottom=0.10, left=0.05, right=0.98)

    groups = [(c, ct) for c in ["sepsis", "covid"] for ct in CT4_ORDER]
    x = np.arange(len(groups))
    x_labels = [f"{ct.replace(' cell', '').replace('Monocyte', 'Mono')}" for _, ct in groups]
    bw = 0.19

    panels = [
        ("r", "Raw logFC r vs Real (↑)", (-0.30, 1.05), None),
        ("r_disattenuated", "Disattenuated logFC r (200 splits, ↑)", (-0.18, 1.28), 1.0),
        ("slope", "Raw logFC slope (identity = 1.0)", (-0.32, 2.22), 1.0),
        ("recall_same_sign", "Direction-matched DEG recall (↑)", (0.0, 1.02), None),
        ("f1_fixed", "Fixed-threshold DEG F1, unsigned (↑)", (0.0, 1.02), None),
        ("AUROC", "Real-DEG ranking AUROC (↑)", (0.4, 1.08), 0.5),
    ]

    for pi, (col, title_p, ylim, ref_y) in enumerate(panels):
        ax = axes[pi // 3, pi % 3]
        ax.axvline(3.5, color="#CCCCCC", ls="--", lw=1.0, zorder=0)
        if ref_y is not None:
            ax.axhline(ref_y, color="#777777", ls=":", lw=1.1, zorder=1)
        if col in ("r", "r_disattenuated", "slope"):
            ax.axhline(0.0, color="#555555", lw=0.8, zorder=1)

        for si, src in enumerate(GEN_SOURCES_4):
            offs = (si - 1.5) * bw
            vals = []
            for coh, ct in groups:
                row = df[(df["cohort"] == coh) & (df["celltype"] == ct) & (df["source"] == src)]
                v = float(row[col].iloc[0]) if len(row) else np.nan
                vals.append(v)
            vals_plot = [float(np.clip(v, ylim[0], ylim[1] - 0.04 * (ylim[1] - ylim[0]))) if np.isfinite(v) else np.nan for v in vals]
            ax.bar(x + offs, vals_plot, width=bw * 0.90, color=SRC_COL[src], edgecolor="#272727", lw=0.7, label=src)
            for xi, v, vp in zip(x + offs, vals, vals_plot):
                if np.isfinite(v):
                    va = "bottom" if vp >= 0 else "top"
                    dy = 0.015 * (ylim[1] - ylim[0]) * (1 if vp >= 0 else -1)
                    lbl_v = f"{v:.2f}*" if v > ylim[1] - 0.04 * (ylim[1] - ylim[0]) else f"{v:.2f}"
                    ax.text(xi, np.clip(vp + dy, ylim[0] + 0.03 * (ylim[1] - ylim[0]), ylim[1] - 0.02 * (ylim[1] - ylim[0])),
                            lbl_v, ha="center", va=va, fontsize=6.4, rotation=90, color="#272727")
                else:
                    ax.text(xi, ylim[0] + 0.05 * (ylim[1] - ylim[0]), "×", ha="center", fontsize=7, color=SRC_COL[src])
        # For AUROC, overlay Real split-half ceiling line per cell type!
        if col == "AUROC":
            for gi, (coh, ct) in enumerate(groups):
                rh = float(df[(df["cohort"] == coh) & (df["celltype"] == ct)]["real_splithalf_AUROC"].iloc[0])
                ax.plot([gi - 0.38, gi + 0.38], [rh, rh], color=SRC_COL["Real"], lw=2.0, ls="--", zorder=5)

        ax.set_ylim(ylim)
        ax.set_xticks(x)
        ax.set_xticklabels(x_labels, fontsize=9.5)
        ax.text(1.5, -0.15, "Sepsis", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=10, fontweight="bold")
        ax.text(5.5, -0.15, "COVID-19", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=10, fontweight="bold")
        panel_title(ax, title_p, size=11.0)
        panel_label(ax, chr(ord("a") + pi), x=-0.12, y=1.06, size=14)

    leg_h = [Patch(facecolor=SRC_COL[s], edgecolor="#272727", label=s) for s in GEN_SOURCES_4] + [
        Line2D([], [], color=SRC_COL["Real"], ls="--", lw=2.0, label="Real split-half AUROC benchmark")
    ]
    fig.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.5, 0.935), ncol=5, fontsize=10.5)
    fig.suptitle("Figure 5 (Part 4A). Pseudobulk DEG fidelity on a common CPM panel (~60k generated cells; × unavailable)",
                 fontsize=13.5, fontweight="bold", x=0.05, y=0.978, ha="left", color=PALETTE["gray_3"])
    finalize_figure(fig, FIG_DIR / "Fig5_Part4A_DEG_Fidelity_Summary_5way")


# ==================== Fig 5 Part 4B & 4C: 4x5 Volcano Grids (Sepsis & COVID) ====================
def plot_fig5_volcano_grid(coh):
    apply_publication_style(FigureStyle(font_size=9.5, axes_linewidth=1.2))
    fig, axes = plt.subplots(4, 5, figsize=(18.5, 13.0))
    plt.subplots_adjust(wspace=0.22, hspace=0.34, top=0.90, bottom=0.06, left=0.06, right=0.98)

    coh_lab = "Sepsis (Ye 2026)" if coh == "sepsis" else "COVID-19 (Imperial ESKD)"
    sources = ["Real", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]

    for r_idx, ct in enumerate(CT4_ORDER):
        rt = pd.read_csv(DEG_DIR / f"deg_{coh}_{CT4_FILE[ct]}_Real.csv.gz")
        top3 = list(rt.dropna(subset=["q"]).sort_values("q").head(3)["gene"].astype(str))
        f12 = set(FIXED12[(coh, ct)])

        # Shared y-limit per row (clipped at 20 per Supp Fig 16/17)
        for c_idx, src in enumerate(sources):
            ax = axes[r_idx, c_idx]
            dt_raw = pd.read_csv(DEG_DIR / f"deg_{coh}_{CT4_FILE[ct]}_{src}.csv.gz")
            nc = int(dt_raw["n_case"].iloc[0]) if len(dt_raw) else 0
            nctrl = int(dt_raw["n_ctrl"].iloc[0]) if len(dt_raw) else 0
            dt = dt_raw[np.isfinite(dt_raw["q"]) & np.isfinite(dt_raw["logFC"])].copy()
            if len(dt) > 0:
                dt["mlogq"] = np.minimum(-np.log10(np.maximum(dt["q"].to_numpy(float), 1e-300)), 20.0)
                ns = ~dt["deg"].to_numpy(bool)
                sig = dt["deg"].to_numpy(bool)
                ax.scatter(dt.loc[ns, "logFC"], dt.loc[ns, "mlogq"], s=5, color="#CCCCCC", alpha=0.55, lw=0, rasterized=True)
                ax.scatter(dt.loc[sig, "logFC"], dt.loc[sig, "mlogq"], s=9, color=SRC_COL[src], alpha=0.80, lw=0, rasterized=True)
                # Outline fixed 12 genes
                m12 = dt["gene"].astype(str).isin(f12)
                ax.scatter(dt.loc[m12, "logFC"], dt.loc[m12, "mlogq"], s=24, facecolors="none", edgecolors="black", lw=0.8, zorder=5)
                # Label top 3 Real DEGs with vertical repulsion so labels never collide
                pts_lbl = []
                for gname in top3:
                    grow = dt[dt["gene"].astype(str) == gname]
                    if len(grow):
                        gx, gy = float(grow["logFC"].iloc[0]), float(grow["mlogq"].iloc[0])
                        pts_lbl.append([float(np.clip(gx, -5.8, 5.8)), float(gy), gname])
                pts_lbl.sort(key=lambda t: t[1])
                placed = []
                for gx_c, gy, gname in pts_lbl:
                    ty = min(gy + 0.5, 15.2) if (gx_c > 1.8 and gy > 14.5) else min(gy + 0.5, 19.0)
                    for px, py in placed:
                        if abs(gx_c - px) < 2.2 and abs(ty - py) < 1.55:
                            ty = py + 1.55
                    ty = min(ty, 19.3)
                    ha_l = "right" if gx_c > 2.0 else "left"
                    dx_l = -0.22 if gx_c > 2.0 else 0.22
                    ax.annotate(
                        gname, xy=(gx_c, gy), xytext=(gx_c + dx_l, ty),
                        fontsize=6.8, ha=ha_l, va="center", fontweight="bold", color="#222222", style="italic",
                        arrowprops=dict(arrowstyle="-", lw=0.45, color="#777777", shrinkA=0, shrinkB=2),
                    )
                    placed.append((gx_c, ty))
                deg_lbl = f"DEG {int(sig.sum())}"
            else:
                deg_lbl = "DEG NA"
                ax.text(0.5, 0.5, "Insufficient\nunits (<2)", transform=ax.transAxes, ha="center", va="center", fontsize=9, color="#888888")

            ax.axhline(-np.log10(0.05), color="#777777", ls="--", lw=0.8)
            ax.axvline(-1.0, color="#777777", ls="--", lw=0.8)
            ax.axvline(1.0, color="#777777", ls="--", lw=0.8)
            ax.set_xlim(-6.5, 6.5)
            ax.set_ylim(-0.4, 21.0)
            ax.text(0.97, 0.95, f"{deg_lbl}\nn {nc}/{nctrl}", transform=ax.transAxes,
                    ha="right", va="top", fontsize=8.0, color="#272727",
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.75))
            if r_idx == 0:
                ax.set_title(src, fontsize=11.5, fontweight="bold", color=SRC_COL[src], pad=8)
            if c_idx == 0:
                ax.set_ylabel(f"{ct}\n" + r"$-\log_{10} q$", fontsize=9.8, fontweight="bold")
            if r_idx == 3:
                ax.set_xlabel(r"$\log_2$ FC (case − control)", fontsize=9.5)

    fig.suptitle(f"Figure 5 (Part 4{'B' if coh=='sepsis' else 'C'}). {coh_lab} — 5-way pseudobulk DEG volcano plots across T, B, Monocyte, and NK cells",
                 fontsize=13.5, fontweight="bold", x=0.06, y=0.96, ha="left", color=PALETTE["gray_3"])
    fig.text(0.06, 0.015,
             "Welch t-test on log2(CPM+1), >=20 cells/visit/type (60k eval subset for generators); dashed lines = BH q<0.05 & |log2FC|>=1; -log10 q clipped at 20; black circles = 12 fixed disease-program genes; italic labels = top 3 Real DEGs.",
             fontsize=8.8, color=PALETTE["gray_1"])
    out_name = "Fig5_Part4B_Volcano_Grid_Sepsis_5way" if coh == "sepsis" else "Fig5_Part4C_Volcano_Grid_COVID_5way"
    finalize_figure(fig, FIG_DIR / out_name)


def main():
    plot_fig5_part1a_umaps()
    plot_fig5_part1b_expr_depth_ilisi_comp()
    plot_fig5_part2_donor_fractions()
    plot_fig5_part3a_published_programs()
    plot_fig5_part3b_12gene_heatmaps()
    plot_fig5_part4a_deg_summary()
    plot_fig5_volcano_grid("sepsis")
    plot_fig5_volcano_grid("covid")
    print("ALL Figure 5 5-way plots generated successfully!", flush=True)


if __name__ == "__main__":
    main()
