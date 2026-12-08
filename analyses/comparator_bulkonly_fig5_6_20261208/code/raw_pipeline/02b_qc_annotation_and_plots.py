"""Part B of Detailed QC Audit:
  1. Annotation transfer QC (transfer_confidence distribution overall/by lineage, # fine states populated,
     bulk2scDiff cal vs measured concordance on 60k subset, pre-PCA iLISI).
  2. Publication-ready QC figures (QC_Fig1_Depth_Sparsity_Outliers, QC_Fig2_GeneCoverage_Dropout_TransferConf).
  3. Complete machine-readable QC tables in tables/.
"""
import json
import sys
from pathlib import Path

ROOT = Path(r"F:\PBISC")
sys.path.insert(0, str(ROOT / ".analysis_runtime"))
sys.path.insert(0, str(ROOT / "comparator_bulkonly_fig5_6_analysis_20261207/code"))

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from style_5way import (
    PALETTE, SRC_COL, SRC_SHORT, CT6_ORDER,
    apply_publication_style, panel_label, panel_title, finalize_figure, FigureStyle,
)
from matched_panel_umi import SAMPLE_TABLE, SUMMARY_TABLE, plot_matched_depth, write_matched_tables

ANN_PBISC = ROOT / "deliverables/annotated_h5ad_20261112"
OUT_ROOT = ROOT / "comparator_bulkonly_fig5_6_analysis_20261207"
TAB_DIR = OUT_ROOT / "tables"
FIG_DIR = OUT_ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def compute_annotation_qc():
    rows = []
    conf_dist = {}
    cal_vs_meas = []
    for coh in ["sepsis", "covid"]:
        lmap = pd.read_csv(ANN_PBISC / f"tables/label_mapping_{coh}.csv")
        n_ref_fine = int(lmap["fine"].nunique())

        # Real B transfer confidence
        rb = pd.read_csv(ANN_PBISC / f"support/real_B_annotation_{coh}.csv.gz")
        c_rb = rb["conf_tr"].dropna().to_numpy(float)
        conf_dist[(coh, "Real B")] = c_rb
        rows.append({
            "cohort": coh, "source": "Real B", "scope": "all",
            "n_cells": int(len(rb)), "conf_p05": float(np.percentile(c_rb, 5)),
            "conf_p25": float(np.percentile(c_rb, 25)), "conf_median": float(np.median(c_rb)),
            "conf_mean": round(float(np.mean(c_rb)), 4), "conf_p75": float(np.percentile(c_rb, 75)),
            "pct_conf_lt0p5": round(100.0 * (c_rb < 0.5).mean(), 2),
            "pct_conf_ge0p8": round(100.0 * (c_rb >= 0.8).mean(), 2),
            "n_fine_populated": int(rb["fine_tr"].nunique()), "n_ref_fine": n_ref_fine,
            "n_fine_populated_60k": int(rb["fine_tr"].nunique()),
            "missing_fine_states": ";".join(sorted(set(lmap["fine"]) - set(rb["fine_tr"].astype(str)))),
        })

        # PBISC (full)
        pb = pd.read_csv(ANN_PBISC / f"tables/cell_labels_{coh}.csv.gz")
        c_pb = pb["transfer_confidence"].to_numpy(float)
        conf_dist[(coh, "PBISC")] = c_pb
        rows.append({
            "cohort": coh, "source": "PBISC", "scope": "full",
            "n_cells": int(len(pb)), "conf_p05": float(np.percentile(c_pb, 5)),
            "conf_p25": float(np.percentile(c_pb, 25)), "conf_median": float(np.median(c_pb)),
            "conf_mean": round(float(np.mean(c_pb)), 4), "conf_p75": float(np.percentile(c_pb, 75)),
            "pct_conf_lt0p5": round(100.0 * (c_pb < 0.5).mean(), 2),
            "pct_conf_ge0p8": round(100.0 * (c_pb >= 0.8).mean(), 2),
            "n_fine_populated": int(pb["celltype_fine"].nunique()), "n_ref_fine": n_ref_fine,
            "n_fine_populated_60k": int(pb.loc[pb["in_published_60k"] == True, "celltype_fine"].nunique()),
            "missing_fine_states": ";".join(sorted(set(lmap["fine"]) - set(pb["celltype_fine"].astype(str)))),
        })

        # scSemiProfiler
        sc = pd.read_csv(ANN_PBISC / f"support/scsemiprofiler_annotation_{coh}.csv.gz")
        c_sc = sc["conf_tr"].dropna().to_numpy(float) if "conf_tr" in sc.columns else sc["confidence"].dropna().to_numpy(float)
        conf_dist[(coh, "scSemiProfiler")] = c_sc
        rows.append({
            "cohort": coh, "source": "scSemiProfiler", "scope": "all",
            "n_cells": int(len(sc)), "conf_p05": float(np.percentile(c_sc, 5)),
            "conf_p25": float(np.percentile(c_sc, 25)), "conf_median": float(np.median(c_sc)),
            "conf_mean": round(float(np.mean(c_sc)), 4), "conf_p75": float(np.percentile(c_sc, 75)),
            "pct_conf_lt0p5": round(100.0 * (c_sc < 0.5).mean(), 2),
            "pct_conf_ge0p8": round(100.0 * (c_sc >= 0.8).mean(), 2),
            "n_fine_populated": int(sc["fine_tr"].nunique()), "n_ref_fine": n_ref_fine,
            "n_fine_populated_60k": int(sc["fine_tr"].nunique()),
            "missing_fine_states": ";".join(sorted(set(lmap["fine"]) - set(sc["fine_tr"].astype(str)))),
        })

        # Bulk2SC (full), bulk2scDiff_cal (full), bulk2scDiff_measured (pub60k)
        specs = [
            ("Bulk2SC", OUT_ROOT / f"annotated/cell_labels_bulk2sc_{coh}.csv.gz", "full"),
            ("bulk2scDiff_cal", OUT_ROOT / f"annotated/cell_labels_bulk2scdiff_cal_{coh}.csv.gz", "full"),
            ("bulk2scDiff_measured", OUT_ROOT / f"annotated/cell_labels_bulk2scdiff_measured_{coh}_pub60k.csv.gz", "pub60k"),
        ]
        cal60_df, meas60_df = None, None
        for src, path, sc_tag in specs:
            df = pd.read_csv(path)
            c = df["transfer_confidence"].to_numpy(float)
            conf_dist[(coh, src)] = c
            rows.append({
                "cohort": coh, "source": src, "scope": sc_tag,
                "n_cells": int(len(df)), "conf_p05": float(np.percentile(c, 5)),
                "conf_p25": float(np.percentile(c, 25)), "conf_median": float(np.median(c)),
                "conf_mean": round(float(np.mean(c)), 4), "conf_p75": float(np.percentile(c, 75)),
                "pct_conf_lt0p5": round(100.0 * (c < 0.5).mean(), 2),
                "pct_conf_ge0p8": round(100.0 * (c >= 0.8).mean(), 2),
                "n_fine_populated": int(df["celltype_fine"].nunique()), "n_ref_fine": n_ref_fine,
                # AUDIT FIX 2026-12-08: fine-state counts grow with N; compare all sources at the ~60k scale
                "n_fine_populated_60k": int((df.loc[df["in_published_60k"] == True] if sc_tag == "full" else df)["celltype_fine"].nunique()),
                "missing_fine_states": ";".join(sorted(set(lmap["fine"]) - set(df["celltype_fine"].astype(str)))),
            })
            if src == "bulk2scDiff_cal":
                cal60_df = df[df["in_published_60k"] == True].copy()
            elif src == "bulk2scDiff_measured":
                meas60_df = df.copy()

        # Compare bulk2scDiff_cal vs bulk2scDiff_measured 60k broad composition (sample-level)
        if cal60_df is not None and meas60_df is not None:
            vc1 = pd.crosstab(cal60_df["sample_id"], cal60_df["celltype_broad"]).reindex(columns=CT6_ORDER, fill_value=0)
            vc2 = pd.crosstab(meas60_df["sample_id"], meas60_df["celltype_broad"]).reindex(columns=CT6_ORDER, fill_value=0)
            p1 = vc1.div(vc1.sum(1), axis=0) * 100.0
            p2 = vc2.div(vc2.sum(1), axis=0) * 100.0
            common_s = p1.index.intersection(p2.index)
            l1_per_s = np.abs(p1.loc[common_s] - p2.loc[common_s]).sum(axis=1) / 100.0
            cal_vs_meas.append({
                "cohort": coh, "n_samples": len(common_s),
                "median_sample_L1_cal_vs_meas": round(float(l1_per_s.median()), 4),
                "mean_sample_L1_cal_vs_meas": round(float(l1_per_s.mean()), 4),
                "cal_60k_median_conf": round(float(cal60_df["transfer_confidence"].median()), 4),
                "meas_60k_median_conf": round(float(meas60_df["transfer_confidence"].median()), 4),
                "cal_60k_n_fine": int(cal60_df["celltype_fine"].nunique()),
                "meas_60k_n_fine": int(meas60_df["celltype_fine"].nunique()),
                **{f"cal_pct_{ct}": round(float(p1[ct].mean()), 2) for ct in CT6_ORDER},
                **{f"meas_pct_{ct}": round(float(p2[ct].mean()), 2) for ct in CT6_ORDER},
            })

    ann_qc = pd.DataFrame(rows)
    ann_qc.to_csv(TAB_DIR / "qc_annotation_transfer_summary.csv", index=False)
    pd.DataFrame(cal_vs_meas).to_csv(TAB_DIR / "qc_bulk2scdiff_cal_vs_measured_60k.csv", index=False)
    print("\n=== Annotation Transfer QC ===")
    print(ann_qc[["cohort", "source", "scope", "n_cells", "conf_median", "pct_conf_lt0p5", "pct_conf_ge0p8", "n_fine_populated", "n_ref_fine"]].to_string(index=False))
    return ann_qc, conf_dist


def plot_qc_fig1(mat_df):
    """QC Figure 1: Library Depth (KDE & ECDF), Detected Genes/Cell, and Heavy-Tail Outlier Audit."""
    apply_publication_style(FigureStyle(font_size=11, axes_linewidth=1.5))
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

    for r_idx, (coh, coh_title) in enumerate([("sepsis", "Sepsis (Ye 2026)"), ("covid", "COVID-19 (Imperial ESKD)")]):
        npz = np.load(OUT_ROOT / f"annotated/qc_umi_gpc_{coh}.npz")

        # Col 0: log10(1+UMI) KDE
        ax = axes[r_idx, 0]
        grid = np.linspace(1.0, 6.2, 400)
        for key, lab, ls, lw in sources_plot:
            vals = npz[f"umi_{key}"]
            lv = np.log10(1.0 + vals)
            # Subsample 80k for fast exact KDE
            if len(lv) > 80000:
                rng = np.random.default_rng(42)
                lv_sub = rng.choice(lv, 80000, replace=False)
            else:
                lv_sub = lv
            kde = gaussian_kde(lv_sub, bw_method=0.06 / max(lv_sub.std(), 1e-6))
            y = kde(grid)
            col = SRC_COL[key]
            ax.plot(grid, y, color=col, ls=ls, lw=lw, label=f"{lab} (med {int(np.median(vals)):,})")
            ax.axvline(np.log10(1.0 + np.median(vals)), color=col, ls=":", lw=1.0, alpha=0.65)
        ax.set_xlim(1.2, 6.1)
        ax.set_xticks([2, 3, 4, 5, 6])
        ax.set_xticklabels([r"$10^2$", r"$10^3$", r"$10^4$", r"$10^5$", r"$10^6$"])
        ax.set_xlabel("Panel UMI / cell (log scale)")
        ax.set_ylabel("Density")
        panel_title(ax, f"{coh_title} · UMI depth distribution", size=11.5)
        panel_label(ax, "a" if r_idx == 0 else "d", x=-0.16, y=1.06, size=15)
        ax.legend(loc="upper right", fontsize=8.3, handlelength=1.6, labelspacing=0.25)

        # Col 1: Detected genes per cell KDE
        ax = axes[r_idx, 1]
        grid_g = np.linspace(0, 1400, 350)
        for key, lab, ls, lw in sources_plot[1:]:  # Real recap gpc not in panel npy; show all 5 generated sources
            gvals = npz[f"gpc_{key}"].astype(float)
            if len(gvals) > 80000:
                rng = np.random.default_rng(42)
                g_sub = rng.choice(gvals, 80000, replace=False)
            else:
                g_sub = gvals
            kde = gaussian_kde(g_sub, bw_method=0.18)
            col = SRC_COL[key]
            ax.plot(grid_g, kde(grid_g), color=col, ls=ls, lw=lw, label=f"{lab} (med {int(np.median(gvals))})")
            ax.axvline(np.median(gvals), color=col, ls=":", lw=1.0, alpha=0.65)
        ax.set_xlim(0, 1250)
        ax.set_xlabel("Detected genes / cell (panel counts > 0)")
        ax.set_ylabel("Density")
        panel_title(ax, f"{coh_title} · detected genes per cell", size=11.5)
        panel_label(ax, "b" if r_idx == 0 else "e", x=-0.16, y=1.06, size=15)
        ax.legend(loc="upper right", fontsize=8.3, handlelength=1.6, labelspacing=0.25)

        # Col 2: Extreme-UMI Heavy-Tail Audit (cells >10k, >20k, >50k, >100k & max UMI)
        ax = axes[r_idx, 2]
        sub_m = mat_df[mat_df["cohort"] == coh].set_index("source")
        srcs_bar = ["Real", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff_cal", "bulk2scDiff_measured"]
        x = np.arange(len(srcs_bar))
        max_umis = [float(sub_m.loc[s, "umi_max"]) for s in srcs_bar]
        p99_umis = [float(sub_m.loc[s, "umi_p99"]) for s in srcs_bar]
        gt10k = [int(sub_m.loc[s, "cells_umi_gt10k"]) for s in srcs_bar]
        gt50k = [int(sub_m.loc[s, "cells_umi_gt50k"]) for s in srcs_bar]

        bars = ax.bar(x, max_umis, width=0.58, color=[SRC_COL[s] for s in srcs_bar], edgecolor="#272727", lw=0.9, alpha=0.88)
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

    if SAMPLE_TABLE.exists() and SUMMARY_TABLE.exists():
        samples = pd.read_csv(SAMPLE_TABLE)
        summary = pd.read_csv(SUMMARY_TABLE)
    else:
        samples, summary = write_matched_tables()
    for cohort, letter, cols in [("sepsis", "g", slice(0, 3)), ("covid", "h", slice(3, 6))]:
        ax = fig.add_subplot(layout[2, cols])
        plot_matched_depth(ax, cohort, samples, summary, title_size=12)
        ax.set_xlabel("Median UMI per sample (same gene panel)")
        panel_label(ax, letter, x=-0.08, y=1.04, size=15)

    fig.suptitle("QC Figure 1. Cell-level RNA depth and matched-sample UMI variation",
                 fontsize=14, fontweight="bold", x=0.065, y=0.977, ha="left", color=PALETTE["gray_3"])
    finalize_figure(fig, FIG_DIR / "QC_Fig1_Depth_Sparsity_Outliers")


def plot_qc_fig2(mat_df, ann_qc, conf_dist):
    """QC Figure 2: Gene-mean rank profiles (dropout cliff), Zero-gene panel coverage, and 30-NN Transfer Confidence."""
    apply_publication_style(FigureStyle(font_size=11, axes_linewidth=1.5))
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

        # Col 0: Gene mean UMI vs Real rank (exact Fig 5f/h method: 101-rank log1p mean smooth)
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

        # Col 1: Zeroed-out (unexpressed) gene counts in 6,000 panel, 2,000 HVGs, DEG panel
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

        # Col 2: 30-NN Transfer Confidence distribution + Fine-state coverage
        ax = axes[r_idx, 2]
        srcs_c = ["Real B", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff_cal", "bulk2scDiff_measured"]
        sub_a = ann_qc[ann_qc["cohort"] == coh].set_index("source")
        data_box = [conf_dist[(coh, s)] for s in srcs_c]
        bp = ax.boxplot(
            data_box, positions=np.arange(len(srcs_c)), widths=0.52, patch_artist=True,
            showfliers=False, medianprops=dict(color="black", lw=1.8),
            whiskerprops=dict(color="#4D4D4D", lw=1.1), capprops=dict(color="#4D4D4D", lw=1.1),
        )
        for patch, s in zip(bp["boxes"], srcs_c):
            patch.set_facecolor(SRC_COL[s])
            patch.set_alpha(0.75)
            patch.set_edgecolor("#272727")
            patch.set_linewidth(1.0)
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
    finalize_figure(fig, FIG_DIR / "QC_Fig2_GeneCoverage_Dropout_TransferConf")


def main():
    mat_df = pd.read_csv(TAB_DIR / "qc_matrix_summary_all_sources.csv")
    ann_qc, conf_dist = compute_annotation_qc()
    plot_qc_fig1(mat_df)
    plot_qc_fig2(mat_df, ann_qc, conf_dist)
    print("QC Part B figures and tables saved successfully!", flush=True)


if __name__ == "__main__":
    main()
