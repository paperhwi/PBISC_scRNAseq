"""Generate ALL 5-way Figure 6 (+ Supplementary Figs. 18-19 + Rare-Population Disease DEGs)
publication-ready figures comparing Real, PBISC, scSemiProfiler, Bulk2SC, and bulk2scDiff.

Outputs under figures/ (PNG 300 DPI + vector PDF + vector SVG):
  1. Fig6_Part1A_Rare_Parent_Shares_5way         (Fig 6a, b — 14 Sepsis & 13 COVID rare states on log scale)
  2. Fig6_Part1B_Rare_Patient_Proportions_5way   (Supp Fig 18 — patient-level % across clinical groups + bootstrap stars)
  3. Fig6_Part2_Rare_UMAP_Localization_5way      (Fig 6c, d — 4 focal rare states per cohort on post-Harmony UMAP)
  4. Fig6_Part3_Rare_Similarity_and_Markers_5way (Fig 6e-h — inter-patient Pearson r + 23/22-gene marker heatmaps)
  5. Fig6_Part4_Rare_Population_DEGs_5way        (Rare-population case-vs-control DEGs: logFC r, AUROC, recall, volcanoes)
"""
import sys
from pathlib import Path

ROOT = Path(r"F:\PBISC")
sys.path.insert(0, str(ROOT / ".analysis_runtime"))
sys.path.insert(0, str(ROOT / "comparator_bulkonly_fig5_6_analysis_20261207/code"))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from style_5way import (
    PALETTE, SRC_COL, SRC_SHORT, SRC_MK, SOURCES_5, SOURCES_5B, GEN_SOURCES_4,
    apply_publication_style, panel_label, panel_title, finalize_figure, FigureStyle,
)

ANN_PBISC = ROOT / "deliverables/annotated_h5ad_20261112"
OUT_ROOT = ROOT / "comparator_bulkonly_fig5_6_analysis_20261207"
TAB_DIR = OUT_ROOT / "tables"
RDEG_DIR = TAB_DIR / "rare_deg_5way"
UMAP_DIR = OUT_ROOT / "annotated/umaps"
FIG_DIR = OUT_ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

SEPSIS_ORDER = [
    ("Mono_c06-CD14-MKI67", "Mono · MKI67"),
    ("B_c08-MKI67", "B · MKI67"),
    ("T_CD4_c07-MKI67", "CD4 T · MKI67"),
    ("T_CD8_c06-MKI67", "CD8 T · MKI67"),
    ("NK_c04-MKI67", "NK · MKI67"),
    ("B_c07-MZB1", "B · MZB1"),
    ("pDC", "pDC"),
    ("cDC", "cDC"),
    ("Macrophage", "Macrophage"),
    ("gdT", "γδ T"),
    ("ILC", "ILC"),
    ("HSC", "HSC"),
    ("Mono_c01-CD14-HLA-DRA", "Mono HLA-DRA"),
    ("NKT_c05-IFNG-CCL4hi", "NKT CCL4hi"),
]

COVID_ORDER = [
    ("CD14mono_dex", "CD14 Mono · dex"),
    ("CD14mono_IFN", "CD14 Mono · IFN"),
    ("B_ASC_IgG", "ASC IgG"),
    ("B_ASC_dividing", "Cycling ASC"),
    ("T CD4 cycling", "Cycling CD4 T"),
    ("ASDC", "ASDC"),
    ("DC1", "DC1"),
    ("pDC", "pDC"),
    ("HSPC", "HSPC"),
    ("ILC", "ILC"),
    ("T g/d", "γδ T"),
    ("MAIT", "MAIT"),
    ("NK CD56 bright", "CD56bright NK"),
]

FOCAL4 = {
    "sepsis": [
        ("B_c07-MZB1", "B · MZB1", "#2B5B84"),
        ("Macrophage", "Macrophage", "#2E8B78"),
        ("T_CD4_c07-MKI67", "CD4 T · MKI67", "#C6A832"),
        ("Mono_c06-CD14-MKI67", "Mono · MKI67", "#C65A7B"),
    ],
    "covid": [
        ("B_ASC_IgG", "ASC IgG", "#2B5B84"),
        ("CD14mono_dex", "CD14 Mono · dex", "#2E8B78"),
        ("pDC", "pDC", "#9A4D8E"),
        ("HSPC", "HSPC", "#C65A7B"),
    ],
}

CMAP_DIV = LinearSegmentedColormap.from_list("pbisc_div", ["#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B"], N=256)
CMAP_DIV.set_bad("#D9D9D9")


def _load_umap(coh, method):
    if method == "PBISC":
        df = pd.read_csv(ANN_PBISC / f"support/umap_{coh}_post_harmony.csv.gz")
        df["source"] = np.where(df["source"].astype(str) == "real_A", "Real A", "PBISC")
        return df[["source", "fine", "umap1", "umap2"]].copy()
    fn = {"scSemiProfiler": "scSemiProfiler", "Bulk2SC": "bulk2sc", "bulk2scDiff": "bulk2scdiff_cal"}[method]
    df = pd.read_csv(UMAP_DIR / f"umap_{fn}_{coh}_post_harmony.csv.gz")
    df["source"] = np.where(df["source"].astype(str) == "Real A", "Real A", method)
    return df[["source", "fine", "umap1", "umap2"]].copy()


# ==================== Fig 6 Part 1A: Rare Parent-Lineage Shares (Fig 6a, b) ====================
def plot_fig6_part1a_parent_shares():
    apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=1.5))
    df = pd.read_csv(TAB_DIR / "fig6_rare_parent_shares_5way.csv")

    fig, axes = plt.subplots(1, 2, figsize=(17.5, 10.6))
    plt.subplots_adjust(wspace=0.40, top=0.80, bottom=0.08, left=0.15, right=0.98)

    bar_h = 0.15
    x_min = 1e-4

    for c_idx, (coh, order_list, title_c) in enumerate([
        ("sepsis", SEPSIS_ORDER, "Sepsis · 14 prespecified rare states"),
        ("covid", COVID_ORDER, "COVID-19 · 13 prespecified rare states"),
    ]):
        ax = axes[c_idx]
        sub = df[df["cohort"] == coh]
        n_st = len(order_list)
        focal_map = {k: col for k, _, col in FOCAL4[coh]}

        for ri, (sub_key, disp_lab) in enumerate(order_list):
            y_base = n_st - 1 - ri
            if ri % 2 == 1:
                ax.axhspan(y_base - 0.46, y_base + 0.46, color="#F7F8FA", zorder=0)
            for si, src in enumerate(SOURCES_5B):
                yy = y_base + (2.0 - si) * bar_h
                row = sub[(sub["subset"] == sub_key) & (sub["source"] == src)]
                pct = float(row["percent_parent"].iloc[0]) if len(row) else 0.0
                col = SRC_COL[src]
                if pct > 0:
                    ax.barh(yy, max(pct, x_min) - x_min, left=x_min, height=bar_h * 0.86,
                            color=col, edgecolor="none", alpha=0.92, zorder=3)
                else:
                    # True zero marker on left boundary (exact Fig 6a, b convention!)
                    ax.scatter(x_min * 1.15, yy, s=26, marker="o", facecolor=col, edgecolor="white", lw=0.4, zorder=5)
            # Small focal-state color badge in exact axes-fraction coords between y-labels and spine
            if sub_key in focal_map:
                ax.scatter(-0.016, y_base, s=42, marker="s", color=focal_map[sub_key],
                           transform=ax.get_yaxis_transform(), clip_on=False, zorder=6)

        ax.set_xscale("log")
        ax.set_xlim(x_min, 120)
        ax.set_xticks([1e-3, 1e-2, 1e-1, 1, 10, 100])
        ax.set_xticklabels([r"$10^{-3}$", r"$10^{-2}$", r"$10^{-1}$", "1", "10", "100"])
        ax.set_ylim(-0.6, n_st - 0.4)
        ax.set_yticks(np.arange(n_st))
        ax.set_yticklabels([d for _, d in order_list[::-1]], fontsize=10.0)
        ax.tick_params(axis="y", pad=13)
        ax.set_xlabel("Cases: % of parent lineage (log scale; all case cells for HSC/HSPC)")
        ax.grid(axis="x", color="#E5E5E5", lw=0.7, zorder=0)
        ax.set_title(title_c, fontsize=12.0, fontweight="bold", loc="left", pad=22, color=PALETTE["gray_3"])
        panel_label(ax, "a" if c_idx == 0 else "b", x=-0.27, y=1.06, size=15)

        # Populated count banner cleanly below panel title
        pops = []
        for s in SOURCES_5B:
            ss = sub[sub["source"] == s]
            pops.append(f"{SRC_SHORT[s]}: {int((ss['n_target'] > 0).sum())}/{n_st}")
        ax.text(0.0, 1.012, "Populated (>0 cells): " + "  |  ".join(pops),
                transform=ax.transAxes, ha="left", va="bottom", fontsize=8.4, color=PALETTE["gray_2"])

    leg_h = [Patch(facecolor=SRC_COL[s], label=s) for s in SOURCES_5B] + [
        Line2D([], [], marker="o", ls="", color="#555555", ms=6, label="Left-edge dot = true zero (0 cells)")
    ]
    fig.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.54, 0.942), ncol=6, fontsize=10.2)
    fig.suptitle("Figure 6 (Part 1A). Assigned rare-population abundances in pooled cases across all five sources",
                 fontsize=13.5, fontweight="bold", x=0.05, y=0.982, ha="left", color=PALETTE["gray_3"])
    finalize_figure(fig, FIG_DIR / "Fig6_Part1A_Rare_Parent_Shares_5way")


# ==================== Fig 6 Part 1B: Patient-Level Rare Frequencies Across Groups (Supp Fig 18) ====================
def plot_fig6_part1b_patient_rare_props():
    apply_publication_style(FigureStyle(font_size=10.0, axes_linewidth=1.4))
    u = pd.read_csv(TAB_DIR / "fig6_rare_patient_units_5way.csv.gz")
    boot = pd.read_csv(TAB_DIR / "fig6_rare_patient_bootstrap_5way.csv")
    rng = np.random.default_rng(20261207)

    # 2 rows x 4 cols (4 Sepsis states + 4 COVID states matching Supp Fig 18)
    sepsis_avail = [s for s in ["B_c07-MZB1", "Macrophage", "T_CD4_c07-MKI67", "Mono_c06-CD14-MKI67", "T_CD8_c06-MKI67"]
                    if s in set(u[u["cohort"] == "sepsis"]["subset"])][:4]
    covid_avail = [s for s in ["B_ASC_IgG", "CD14mono_dex", "pDC", "HSPC", "CD14mono_IFN"]
                   if s in set(u[u["cohort"] == "covid"]["subset"])][:4]

    fig, axes = plt.subplots(2, 4, figsize=(18.0, 9.6))
    plt.subplots_adjust(wspace=0.26, hspace=0.42, top=0.86, bottom=0.09, left=0.05, right=0.98)

    for r_idx, (coh, st_list, conds, cond_labs) in enumerate([
        ("sepsis", sepsis_avail, ["control", "ICU control", "case"], ["HC", "ICU", "Sepsis"]),
        ("covid", covid_avail, ["control", "case"], ["Negative", "Positive"]),
    ]):
        cu = u[u["cohort"] == coh]
        cb = boot[boot["cohort"] == coh]
        for c_idx, sub_st in enumerate(st_list):
            ax = axes[r_idx, c_idx]
            su = cu[cu["subset"] == sub_st]
            sb = cb[cb["subset"] == sub_st]
            ymax_v = float(np.nanpercentile(su["pct_all"].to_numpy(float), 99.5)) if len(su) else 1.0
            ymax_plot = max(ymax_v * 1.32, 0.25)

            for gi, cond in enumerate(conds):
                sg = su[su["group"] == cond]
                sbg = sb[sb["condition"] == cond].set_index("source")
                for si, src in enumerate(SOURCES_5):
                    xpos = gi + (si - 2.0) * 0.155
                    vals = sg.loc[sg["source"] == src, "pct_all"].to_numpy(float)
                    if len(vals) == 0:
                        continue
                    jit = rng.uniform(-0.035, 0.035, size=len(vals))
                    ax.scatter(xpos + jit, np.minimum(vals, ymax_plot * 0.90), s=10, color=SRC_COL[src], alpha=0.45, lw=0, rasterized=True)
                    mu, sd = float(np.mean(vals)), float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0
                    ax.errorbar(xpos, min(mu, ymax_plot * 0.88), yerr=min(sd, ymax_plot * 0.35),
                                fmt="o", ms=3.2, color="black", ecolor="black", elinewidth=1.0, capsize=1.8, zorder=5)
                    if src != "Real" and src in sbg.index:
                        star = str(sbg.loc[src, "stars"])
                        if star != "ns":
                            ax.text(xpos, ymax_plot * 0.92, star, ha="center", va="bottom", fontsize=7.0,
                                    fontweight="bold", color=SRC_COL[src])
            ax.set_xlim(-0.55, len(conds) - 0.45)
            ax.set_ylim(-0.03 * ymax_plot, ymax_plot)
            ax.set_xticks(np.arange(len(conds)))
            ax.set_xticklabels(cond_labs, fontsize=9.8)
            if c_idx == 0:
                ax.set_ylabel("% of all cells / patient")
            panel_title(ax, f"{'Sepsis' if coh=='sepsis' else 'COVID'} · {sub_st}", size=10.5)
            panel_label(ax, chr(ord("a") + r_idx * 4 + c_idx), x=-0.16, y=1.06, size=14)

    leg_h = [Line2D([], [], marker="o", ls="", color=SRC_COL[s], ms=6.5, label=s) for s in SOURCES_5]
    fig.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.5, 0.935), ncol=5, fontsize=10.5)
    fig.text(0.05, 0.015,
             "Each point = one patient (visits pooled); black marks = mean ± s.d. Stars above columns: two-sided centered patient-block bootstrap vs Real (49,999 resamples, within-cohort BH q: * q<0.05, ** q<0.01, *** q<0.001).",
             fontsize=8.8, color=PALETTE["gray_1"])
    fig.suptitle("Figure 6 (Part 1B). Patient-level rare-population frequencies across clinical groups (Supp Fig. 18 extension, 5-way)",
                 fontsize=13.5, fontweight="bold", x=0.05, y=0.978, ha="left", color=PALETTE["gray_3"])
    finalize_figure(fig, FIG_DIR / "Fig6_Part1B_Rare_Patient_Proportions_5way")


# ==================== Fig 6 Part 2: Rare-State UMAP Localization (Fig 6c, d) ====================
def plot_fig6_part2_rare_umaps():
    apply_publication_style(FigureStyle(font_size=10.0, axes_linewidth=1.3))
    fig, axes = plt.subplots(2, 4, figsize=(17.2, 9.2))
    plt.subplots_adjust(wspace=0.14, hspace=0.28, top=0.87, bottom=0.09, left=0.04, right=0.98)

    methods = ["PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]
    for r_idx, (coh, coh_lab) in enumerate([("sepsis", "Sepsis"), ("covid", "COVID-19")]):
        f4 = FOCAL4[coh]
        for c_idx, meth in enumerate(methods):
            ax = axes[r_idx, c_idx]
            df = _load_umap(coh, meth)
            bg = df.sample(min(50000, len(df)), random_state=3)
            ax.scatter(bg["umap1"], bg["umap2"], c="#E6E6E6", s=0.7, lw=0, rasterized=True)
            cnt_lines = []
            for st_key, st_disp, col in f4:
                r_sub = df[(df["source"] == "Real A") & (df["fine"].astype(str) == st_key)]
                g_sub = df[(df["source"] != "Real A") & (df["fine"].astype(str) == st_key)]
                if len(r_sub):
                    ax.scatter(r_sub["umap1"], r_sub["umap2"], s=7, color=col, alpha=0.72, lw=0, rasterized=True, zorder=3)
                if len(g_sub):
                    ax.scatter(g_sub["umap1"], g_sub["umap2"], s=20, marker="^", facecolor=col, edgecolor="black", lw=0.45, zorder=5)
                cnt_lines.append(f"{st_disp}: {len(r_sub)}/{len(g_sub)}")

            x0, x1 = float(df["umap1"].min()), float(df["umap1"].max())
            y0, y1 = float(df["umap2"].min()), float(df["umap2"].max())
            xm, ym = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
            half = 0.54 * max(x1 - x0, y1 - y0)
            ax.set_xlim(xm - half, xm + half)
            ax.set_ylim(ym - half, ym + half)
            ax.set_box_aspect(1)
            ax.set_xticks([]); ax.set_yticks([])
            for sp_ in ax.spines.values():
                sp_.set_visible(False)
            ax.set_title(f"{coh_lab} · Real A vs {meth}", fontsize=10.8, fontweight="bold", color=SRC_COL[meth], pad=5)
            # Place count legend in clean empty corner (top-left for COVID Bulk2SC/bulk2scDiff where ASC sits at bottom-left)
            if coh == "covid" and meth in ("Bulk2SC", "bulk2scDiff"):
                ax.text(0.02, 0.98, "\n".join(cnt_lines), transform=ax.transAxes, ha="left", va="top",
                        fontsize=7.3, color="#272727", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#DDDDDD", alpha=0.88))
            else:
                ax.text(0.02, 0.02, "\n".join(cnt_lines), transform=ax.transAxes, ha="left", va="bottom",
                        fontsize=7.3, color="#272727", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#DDDDDD", alpha=0.88))
            panel_label(ax, chr(ord("a") + r_idx * 4 + c_idx), x=-0.04, y=1.03, size=14)

    # Bottom legend for focal states (two lines: Sepsis & COVID)
    s_leg = [Line2D([], [], marker="^", ls="", mfc=c, mec="black", mew=0.6, ms=7, label=f"Sepsis: {d}") for _, d, c in FOCAL4["sepsis"]]
    c_leg = [Line2D([], [], marker="^", ls="", mfc=c, mec="black", mew=0.6, ms=7, label=f"COVID: {d}") for _, d, c in FOCAL4["covid"]]
    fig.legend(handles=s_leg + c_leg, loc="lower center", bbox_to_anchor=(0.5, 0.005), ncol=4, fontsize=9.0, handletextpad=0.3)
    fig.suptitle("Figure 6 (Part 2). Post-Harmony UMAP localization of four focal rare states per cohort (Real A circles vs 60k generated triangles)",
                 fontsize=13.5, fontweight="bold", x=0.04, y=0.96, ha="left", color=PALETTE["gray_3"])
    finalize_figure(fig, FIG_DIR / "Fig6_Part2_Rare_UMAP_Localization_5way")


# ==================== Fig 6 Part 3: Inter-Patient Similarity & 23/22-Gene Marker Heatmaps (Fig 6e-h) ====================
def plot_fig6_part3_similarity_and_heatmaps():
    apply_publication_style(FigureStyle(font_size=10.0, axes_linewidth=1.4))
    prof = pd.read_csv(TAB_DIR / "fig6_interpatient_similarity_5way.csv")
    summ = pd.read_csv(TAB_DIR / "fig6_similarity_summary_5way.csv")
    rng = np.random.default_rng(20261207)

    fig = plt.figure(figsize=(18.2, 13.5))
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.35], wspace=0.24, hspace=0.38,
                  top=0.89, bottom=0.07, left=0.07, right=0.94)

    def hex_rgb(hx):
        hx = hx.lstrip("#")
        return [int(hx[i:i+2], 16) / 255.0 for i in (0, 2, 4)]

    # Row 0: Inter-patient Pearson r bars (Fig 6e, f)
    for c_idx, (coh, coh_lab) in enumerate([("sepsis", "Sepsis"), ("covid", "COVID-19")]):
        ax = fig.add_subplot(gs[0, c_idx])
        f4 = FOCAL4[coh]
        sub_p = prof[prof["cohort"] == coh]
        sub_s = summ[summ["cohort"] == coh]
        bw = 0.16

        for gi, (st_key, st_disp, _) in enumerate(f4):
            # Dashed cross-state baseline
            cb_val = float(sub_s[sub_s["subset"] == st_key]["cross_state_real_median_r"].iloc[0])
            ax.plot([gi - 0.42, gi + 0.42], [cb_val, cb_val], color="#777777", ls="--", lw=1.1, zorder=1)

            for si, src in enumerate(SOURCES_5):
                xpos = gi + (si - 2.0) * bw
                row_s = sub_s[(sub_s["subset"] == st_key) & (sub_s["source"] == src)].iloc[0]
                n_p = int(row_s["n_profiles"])
                med = float(row_s["median_r"])
                q25, q75 = float(row_s["q25_r"]), float(row_s["q75_r"])
                col = SRC_COL[src]

                if n_p > 0 and np.isfinite(med):
                    ax.bar(xpos, med, width=bw * 0.88, color=col, edgecolor="#272727", lw=0.7, alpha=0.88, zorder=2)
                    pts = sub_p[(sub_p["subset"] == st_key) & (sub_p["source"] == src)]["median_interpatient_r"].to_numpy(float)
                    jit = rng.uniform(-bw * 0.24, bw * 0.24, size=len(pts))
                    ax.scatter(xpos + jit, pts, s=11, facecolor="white", edgecolor="#333333", lw=0.45, alpha=0.75, zorder=4, rasterized=True)
                    ax.plot([xpos, xpos], [q25, q75], color="black", lw=1.8, zorder=5)
                    ax.text(xpos, max(med, 0.04) - 0.04 if med > 0.22 else med + 0.05, f"{med:.2f}",
                            ha="center", va="top" if med > 0.22 else "bottom", fontsize=7.2, fontweight="bold",
                            color="white" if med > 0.22 else "#272727", rotation=90, zorder=6)
                else:
                    ax.text(xpos, 0.03, "×", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=col)
                # Profile count beneath x-axis
                ax.text(xpos, -0.57, f"{n_p}", ha="center", va="top", fontsize=7.2, color=col)

        ax.axhline(0.0, color="#4D4D4D", lw=0.9, zorder=1)
        ax.set_xlim(-0.55, 3.55)
        ax.set_ylim(-0.52, 1.05)
        ax.set_yticks([-0.5, 0.0, 0.5, 1.0])
        ax.set_xticks(np.arange(4))
        ax.set_xticklabels([d for _, d, _ in f4], fontsize=10.2, fontweight="bold")
        ax.tick_params(axis="x", pad=16)
        ax.set_ylabel("Median Pearson r vs other-patient Real (↑)")
        panel_title(ax, f"{coh_lab} · rare-state molecular similarity to Real (2,000 HVGs)", size=11.5)
        panel_label(ax, "a" if c_idx == 0 else "b", x=-0.10, y=1.05, size=15)

    # Row 1: Fixed 23-gene Sepsis & 22-gene COVID canonical marker heatmaps (Fig 6g, h)
    im_hm = None
    for c_idx, (coh, coh_lab) in enumerate([("sepsis", "Sepsis"), ("covid", "COVID-19")]):
        ax = fig.add_subplot(gs[1, c_idx])
        npz = np.load(TAB_DIR / f"fig6_marker_heatmap_5way_{coh}.npz", allow_pickle=True)
        genes = list(npz["genes"])
        Z = npz["z"]  # (N_prof, G)
        srcs = npz["source"].astype(str)
        subs = npz["subset"].astype(str)
        mrs = npz["median_r"].astype(float)
        f4 = FOCAL4[coh]
        st_col_map = {k: col for k, _, col in f4}

        # Order columns: focal4 state -> 5-source order -> descending median_r
        order_ix = []
        state_bounds = []
        cur = 0
        for st_key, _, _ in f4:
            for s in SOURCES_5:
                ix = np.flatnonzero((subs == st_key) & (srcs == s))
                if len(ix) > 1:
                    ix = ix[np.argsort(-np.nan_to_num(mrs[ix], nan=-99))]
                order_ix.extend(ix.tolist())
            cur = len(order_ix)
            state_bounds.append(cur)
        order_ix = np.array(order_ix, dtype=int)
        Z_ord = Z[order_ix].T  # (G, N)
        srcs_ord = srcs[order_ix]
        subs_ord = subs[order_ix]

        im_hm = ax.imshow(np.clip(Z_ord, -2.5, 2.5), cmap=CMAP_DIV, vmin=-2.5, vmax=2.5,
                          aspect="auto", interpolation="nearest", rasterized=True)
        for b in state_bounds[:-1]:
            ax.axvline(b - 0.5, color="#272727", lw=1.2)
        ax.set_yticks(np.arange(len(genes)))
        ax.set_yticklabels(genes, fontsize=8.4, style="italic")
        ax.set_xticks([])
        ax.set_xlabel(f"Eligible sample × rare-state profiles (n = {len(order_ix)})")
        for sp_ in ax.spines.values():
            sp_.set_visible(True); sp_.set_linewidth(0.9); sp_.set_edgecolor("#4D4D4D")

        # Top State & Source strips
        pos = ax.get_position()
        st_h = 0.013
        ax_src = fig.add_axes([pos.x0, pos.y1 + 0.003, pos.width, st_h])
        ax_st = fig.add_axes([pos.x0, pos.y1 + 0.003 + st_h + 0.002, pos.width, st_h])
        ax_src.imshow(np.array([hex_rgb(SRC_COL[s]) for s in srcs_ord])[None, :, :], aspect="auto", interpolation="nearest", rasterized=True)
        ax_st.imshow(np.array([hex_rgb(st_col_map[s]) for s in subs_ord])[None, :, :], aspect="auto", interpolation="nearest", rasterized=True)
        for a_ in (ax_src, ax_st):
            a_.set_xticks([]); a_.set_yticks([])
            for sp_ in a_.spines.values():
                sp_.set_visible(True); sp_.set_linewidth(0.5); sp_.set_edgecolor("#777777")
        ax_st.text(-0.008, 0.5, "State", transform=ax_st.transAxes, fontsize=7.8, ha="right", va="center", color="#4D4D4D")
        ax_src.text(-0.008, 0.5, "Source", transform=ax_src.transAxes, fontsize=7.8, ha="right", va="center", color="#4D4D4D")
        fig.text(pos.x0, pos.y1 + 0.003 + 2 * st_h + 0.012,
                 f"{coh_lab} · canonical rare-state markers ({len(genes)} genes, Real-A+B state-balanced z)",
                 fontsize=11.2, fontweight="bold", color=PALETTE["gray_3"], ha="left", va="bottom")
        fig.text(pos.x0 - 0.042, pos.y1 + 0.003 + 2 * st_h + 0.012, "c" if c_idx == 0 else "d",
                 fontsize=15, fontweight="bold", color="black", ha="left", va="bottom")

    cax = fig.add_axes([0.955, 0.11, 0.012, 0.34])
    cb = fig.colorbar(im_hm, cax=cax)
    cb.set_ticks([-2.5, 0, 2.5])
    cb.set_label("Real-A+B balanced-state z", fontsize=9.8)

    leg_h = [Patch(facecolor=SRC_COL[s], edgecolor="#272727", label=s) for s in SOURCES_5] + [
        Line2D([], [], color="#777777", ls="--", lw=1.2, label="Cross-state Real median"),
        Line2D([], [], color="#555555", marker="x", ls="", label="× = correlation unavailable"),
        Patch(facecolor="#D9D9D9", edgecolor="#999999", label="Grey = unavailable gene"),
    ]
    fig.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.50, 0.946), ncol=7, fontsize=9.5)
    fig.suptitle("Figure 6 (Part 3). Inter-patient rare-state molecular similarity and canonical marker heatmaps (5-way)",
                 fontsize=13.5, fontweight="bold", x=0.07, y=0.984, ha="left", color=PALETTE["gray_3"])
    finalize_figure(fig, FIG_DIR / "Fig6_Part3_Rare_Similarity_and_Markers_5way")


# ==================== Fig 6 Part 4: Rare-Population Disease DEGs (5-way) ====================
def plot_fig6_part4_rare_degs():
    apply_publication_style(FigureStyle(font_size=10.2, axes_linewidth=1.4))
    df = pd.read_csv(TAB_DIR / "fig6_rare_deg_summary_5way.csv")
    gen = df[df["source"].isin(GEN_SOURCES_4)].copy()

    fig, axes = plt.subplots(2, 2, figsize=(17.5, 10.6))
    plt.subplots_adjust(wspace=0.26, hspace=0.46, top=0.86, bottom=0.12, left=0.06, right=0.98)

    bw = 0.19
    for c_idx, (coh, coh_lab) in enumerate([("sepsis", "Sepsis"), ("covid", "COVID-19")]):
        sub = gen[gen["cohort"] == coh].copy()
        # Keep states where Real was feasible (and sort by Real n_DEG descending, then display_name)
        real_s = df[(df["cohort"] == coh) & (df["source"] == "Real") & df["feasible"]].sort_values(["n_real_DEG", "display_name"], ascending=[False, True])
        states = list(real_s["subset"])
        disp_labs = [f"{r.display_name}\n(Real DEG:{int(r.n_real_DEG)})" for r in real_s.itertuples()]
        x = np.arange(len(states))

        # Top row: Rare-state logFC r vs Real
        ax = axes[0, c_idx]
        ax.axhline(0.0, color="#555555", lw=0.8)
        for si, src in enumerate(GEN_SOURCES_4):
            offs = (si - 1.5) * bw
            vals, feas = [], []
            for st in states:
                row = sub[(sub["subset"] == st) & (sub["source"] == src)]
                if len(row) and bool(row["feasible"].iloc[0]) and np.isfinite(row["logFC_r"].iloc[0]):
                    vals.append(float(row["logFC_r"].iloc[0]))
                    feas.append(True)
                else:
                    vals.append(0.0)
                    feas.append(False)
            ax.bar(x + offs, vals, width=bw * 0.90, color=SRC_COL[src], edgecolor="#272727", lw=0.7, label=src)
            for xi, v, ok in zip(x + offs, vals, feas):
                if ok:
                    ax.text(xi, v + (0.025 if v >= 0 else -0.025), f"{v:.2f}", ha="center",
                            va="bottom" if v >= 0 else "top", fontsize=7.0, rotation=90, color="#272727")
                else:
                    ax.text(xi, 0.02, "×", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=SRC_COL[src])
        ax.set_ylim(-0.25, 0.98)
        ax.set_xticks(x)
        ax.set_xticklabels(disp_labs, fontsize=8.4, rotation=20, ha="right")
        ax.set_ylabel("Rare-state logFC r vs Real (↑)")
        panel_title(ax, f"{coh_lab} · rare-population case vs ctrl logFC correlation", size=11.5)
        panel_label(ax, "a" if c_idx == 0 else "b", x=-0.12, y=1.06, size=15)

        # Bottom row: Rare-state Real-DEG ranking AUROC (only for states with >=5 Real DEGs)
        ax2 = axes[1, c_idx]
        real_deg5 = real_s[real_s["n_real_DEG"] >= 5]
        states2 = list(real_deg5["subset"])
        disp_labs2 = [f"{r.display_name}\n(Real DEG:{int(r.n_real_DEG)})" for r in real_deg5.itertuples()]
        x2 = np.arange(len(states2))
        ax2.axhline(0.5, color="#777777", ls=":", lw=1.1)
        for si, src in enumerate(GEN_SOURCES_4):
            offs = (si - 1.5) * bw
            vals, feas, recs = [], [], []
            for st in states2:
                row = sub[(sub["subset"] == st) & (sub["source"] == src)]
                if len(row) and bool(row["feasible"].iloc[0]) and np.isfinite(row["AUROC"].iloc[0]):
                    vals.append(float(row["AUROC"].iloc[0]))
                    recs.append(float(row["recall"].iloc[0]) if np.isfinite(row["recall"].iloc[0]) else 0.0)
                    feas.append(True)
                else:
                    vals.append(0.0)
                    recs.append(np.nan)
                    feas.append(False)
            ax2.bar(x2 + offs, vals, width=bw * 0.90, color=SRC_COL[src], edgecolor="#272727", lw=0.7, label=src)
            for xi, v, ok in zip(x2 + offs, vals, feas):
                if ok:
                    ax2.text(xi, v + 0.015, f"{v:.2f}", ha="center", va="bottom", fontsize=7.2, rotation=90, color="#272727")
                else:
                    ax2.text(xi, 0.42, "×", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=SRC_COL[src])
        ax2.set_ylim(0.38, 1.08)
        ax2.set_xticks(x2)
        ax2.set_xticklabels(disp_labs2, fontsize=8.4, rotation=20, ha="right")
        ax2.set_ylabel("Real-DEG ranking AUROC (↑)")
        panel_title(ax2, f"{coh_lab} · rare-population Real-DEG ranking AUROC (≥5 Real DEGs)", size=11.5)
        panel_label(ax2, "c" if c_idx == 0 else "d", x=-0.12, y=1.06, size=15)

    leg_h = [Patch(facecolor=SRC_COL[s], edgecolor="#272727", label=s) for s in GEN_SOURCES_4] + [
        Line2D([], [], marker="x", ls="", color="#555555", ms=7, mew=1.8, label="× = comparison unavailable")
    ]
    fig.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.5, 0.935), ncol=5, fontsize=10.0)
    fig.text(0.06, 0.015,
             "Rare-population Welch tests use log2(CPM+1), ≥10 cells per visit and ≥3 units per arm. Units are samples in Sepsis and patient–condition in COVID-19. DEG: BH q < 0.05 and |log2FC| ≥ 1.",
             fontsize=8.8, color=PALETTE["gray_1"])
    fig.suptitle("Figure 6 (Part 4A). Rare-population case-vs-control DEG recovery across all five sources",
                 fontsize=13.5, fontweight="bold", x=0.06, y=0.978, ha="left", color=PALETTE["gray_3"])
    finalize_figure(fig, FIG_DIR / "Fig6_Part4A_Rare_Population_DEGs_5way")


def plot_fig6_part4b_rare_volcanoes():
    """4x5 volcano grid for the four rare states with >=5 Real DEGs across both cohorts."""
    apply_publication_style(FigureStyle(font_size=9.5, axes_linewidth=1.2))
    summ = pd.read_csv(TAB_DIR / "fig6_rare_deg_summary_5way.csv")
    rows_spec = [
        ("sepsis", "Mono_c01-CD14-HLA-DRA", "Sepsis · Mono HLA-DRA"),
        ("sepsis", "gdT", "Sepsis · γδ T"),
        ("covid", "CD14mono_IFN", "COVID · CD14 Mono IFN"),
        ("covid", "pDC", "COVID · pDC"),
    ]
    sources = ["Real", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]
    fig, axes = plt.subplots(4, 5, figsize=(18.5, 13.0))
    plt.subplots_adjust(wspace=0.22, hspace=0.35, top=0.90, bottom=0.06, left=0.07, right=0.98)

    for r_idx, (coh, st, st_lab) in enumerate(rows_spec):
        rp = RDEG_DIR / f"rare_deg_{coh}_{st}_Real.csv.gz"
        rt = pd.read_csv(rp)
        top3 = list(rt.loc[rt["deg"]].sort_values("q").head(3)["gene"].astype(str))
        for c_idx, src in enumerate(sources):
            ax = axes[r_idx, c_idx]
            srow = summ[(summ["cohort"] == coh) & (summ["subset"] == st) & (summ["source"] == src)]
            p_file = RDEG_DIR / f"rare_deg_{coh}_{st}_{src}.csv.gz"
            if len(srow) and bool(srow["feasible"].iloc[0]) and p_file.exists():
                dt = pd.read_csv(p_file)
                dt = dt[np.isfinite(dt["q"]) & np.isfinite(dt["logFC"])].copy()
                dt["mlogq"] = np.minimum(-np.log10(np.maximum(dt["q"].to_numpy(float), 1e-300)), 15.0)
                ns = ~dt["deg"].to_numpy(bool)
                sig = dt["deg"].to_numpy(bool)
                ax.scatter(dt.loc[ns, "logFC"], dt.loc[ns, "mlogq"], s=5, color="#CCCCCC", alpha=0.55, lw=0, rasterized=True)
                ax.scatter(dt.loc[sig, "logFC"], dt.loc[sig, "mlogq"], s=10, color=SRC_COL[src], alpha=0.82, lw=0, rasterized=True)
                pts_lbl = []
                for gname in top3:
                    grow = dt[dt["gene"].astype(str) == gname]
                    if len(grow):
                        gx, gy = float(grow["logFC"].iloc[0]), float(grow["mlogq"].iloc[0])
                        pts_lbl.append([float(np.clip(gx, -7.2, 7.2)), float(gy), gname])
                pts_lbl.sort(key=lambda t: t[1])
                placed = []
                for gx_c, gy, gname in pts_lbl:
                    ty = min(gy + 0.5, 11.2) if (gx_c > 1.8 and gy > 10.5) else min(gy + 0.5, 14.3)
                    for px, py in placed:
                        if abs(gx_c - px) < 2.6 and abs(ty - py) < 1.35:
                            ty = py + 1.35
                    ty = min(ty, 14.5)
                    ha_l = "right" if gx_c > 2.2 else "left"
                    dx_l = -0.25 if gx_c > 2.2 else 0.25
                    ax.annotate(
                        gname, xy=(gx_c, gy), xytext=(gx_c + dx_l, ty),
                        fontsize=6.8, ha=ha_l, va="center", fontweight="bold", color="#222222", style="italic",
                        arrowprops=dict(arrowstyle="-", lw=0.45, color="#777777", shrinkA=0, shrinkB=2),
                    )
                    placed.append((gx_c, ty))
                nc = int(srow["n_case"].iloc[0]); nctrl = int(srow["n_ctrl"].iloc[0])
                ndeg = int(sig.sum())
                au_v = float(srow["AUROC"].iloc[0]) if np.isfinite(srow["AUROC"].iloc[0]) else np.nan
                r_v = float(srow["logFC_r"].iloc[0]) if np.isfinite(srow["logFC_r"].iloc[0]) else np.nan
                info = f"DEG {ndeg} ({nc}/{nctrl})" if src == "Real" else f"DEG {ndeg} ({nc}/{nctrl})\nr={r_v:.2f}  AUROC={au_v:.2f}"
                ax.text(0.97, 0.96, info, transform=ax.transAxes, ha="right", va="top", fontsize=7.6, color="#272727",
                        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="none", alpha=0.78))
            else:
                nc = int(srow["n_case"].iloc[0]) if len(srow) else 0
                nctrl = int(srow["n_ctrl"].iloc[0]) if len(srow) else 0
                ax.text(0.5, 0.5, f"Infeasible\n({nc}/{nctrl} eligible units)", transform=ax.transAxes,
                        ha="center", va="center", fontsize=8.8, color="#777777")
            ax.axhline(-np.log10(0.05), color="#777777", ls="--", lw=0.8)
            ax.axvline(-1.0, color="#777777", ls="--", lw=0.8)
            ax.axvline(1.0, color="#777777", ls="--", lw=0.8)
            ax.set_xlim(-8.0, 8.0)
            ax.set_ylim(-0.3, 15.8)
            if r_idx == 0:
                ax.set_title(src, fontsize=11.5, fontweight="bold", color=SRC_COL[src], pad=8)
            if c_idx == 0:
                ax.set_ylabel(f"{st_lab}\n" + r"$-\log_{10} q$", fontsize=9.5, fontweight="bold")
            if r_idx == 3:
                ax.set_xlabel(r"$\log_2$ FC (case − control)", fontsize=9.5)

    fig.suptitle("Figure 6 (Part 4B). Rare-population case-vs-control volcano plots across all five sources",
                 fontsize=13.5, fontweight="bold", x=0.07, y=0.96, ha="left", color=PALETTE["gray_3"])
    fig.text(0.07, 0.015,
             "Rare-population Welch tests use ≥10 cells per visit and ≥3 units per arm. Dashed lines mark BH q<0.05 and |log2FC|≥1. −log10 q clipped at 15. Italics label up to 3 Real DEGs.",
             fontsize=8.8, color=PALETTE["gray_1"])
    finalize_figure(fig, FIG_DIR / "Fig6_Part4B_Rare_DEG_Volcanoes_5way")


def main():
    plot_fig6_part1a_parent_shares()
    plot_fig6_part1b_patient_rare_props()
    plot_fig6_part2_rare_umaps()
    plot_fig6_part3_similarity_and_heatmaps()
    plot_fig6_part4_rare_degs()
    plot_fig6_part4b_rare_volcanoes()
    print("ALL Figure 6 + Rare DEG 5-way plots generated successfully!", flush=True)


if __name__ == "__main__":
    main()
