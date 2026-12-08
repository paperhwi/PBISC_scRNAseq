"""Generate crisp English-only publication figures for Q&A backup slides 19 and 21
matching the exact house palette and aspect ratio (~2.45) of QC_Fig6 / QC_Fig7.

Outputs under figures/ (PNG 300 DPI + PDF + SVG):
  1. QC_Fig8A_HSPC_Chunk_Bistability
  2. QC_Fig8B_HSPC_PreHarmony_Identity
  3. QC_Fig9A_Bulk2scDiff_Cal_vs_Meas_DEG
  4. QC_Fig9B_Bulk2scDiff_Gene_Shifts
"""
import sys
from pathlib import Path

ROOT = Path(r"F:\PBISC")
sys.path.insert(0, str(ROOT / ".analysis_runtime"))
sys.path.insert(0, str(ROOT / "comparator_bulkonly_fig5_6_analysis_20261207/code"))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from style_5way import PALETTE, SRC_COL, apply_publication_style, finalize_figure, FigureStyle

OUT = ROOT / "comparator_bulkonly_fig5_6_analysis_20261207"
TAB = OUT / "tables"
FIG = OUT / "figures"
ANN_PBISC = ROOT / "deliverables/annotated_h5ad_20261112"


def build_fig8a_chunk_bistability():
    # Compute exact per-chunk HSPC % directly from saved label tables
    pb = pd.read_csv(ANN_PBISC / "tables/cell_labels_covid.csv.gz", usecols=["celltype_fine", "label_source"])
    chunks_order = ["published_60k"] + [f"extended_chunk{i:02d}" for i in range(10)]
    short_labs = ["60k"] + [f"c{i:02d}" for i in range(10)]

    pb_pct = []
    for ck in chunks_order:
        sub = pb[pb["label_source"] == ck]
        pb_pct.append(100.0 * float((sub["celltype_fine"].astype(str) == "HSPC").mean()))

    b2_dir = OUT / "annotated/bulk2sc_covid_chunks"
    b2_files = ["pub60k.csv.gz"] + [f"chunk{i:02d}.csv.gz" for i in range(10)]
    b2_pct = []
    for fn in b2_files:
        df = pd.read_csv(b2_dir / fn, usecols=["fine_tr"])
        b2_pct.append(100.0 * float((df["fine_tr"].astype(str) == "HSPC").mean()))

    pd.DataFrame({"chunk": short_labs, "PBISC_HSPC_pct": pb_pct, "Bulk2SC_HSPC_pct": b2_pct}).to_csv(
        TAB / "qc_hspc_chunk_bistability_covid.csv", index=False
    )

    apply_publication_style(FigureStyle(font_size=11.0, axes_linewidth=1.5))
    fig, ax = plt.subplots(figsize=(8.2, 3.35))
    fig.subplots_adjust(left=0.10, right=0.98, top=0.80, bottom=0.19)

    x = np.arange(len(short_labs))
    bw = 0.36
    pb_arr, b2_arr = np.array(pb_pct), np.array(b2_pct)
    lo_b2, hi_b2 = b2_arr[b2_arr < 0.1], b2_arr[b2_arr >= 0.1]
    ax.bar(x - bw / 2, pb_pct, width=bw, color=SRC_COL["PBISC"], edgecolor="none",
           label=f"PBiSC ({pb_arr.min():.2f}–{pb_arr.max():.2f}%, stable)")
    ax.bar(x + bw / 2, b2_pct, width=bw, color=SRC_COL["Bulk2SC"], edgecolor="none",
           label=f"Bulk2SC (bistable: {lo_b2.min():.2f}–{lo_b2.max():.2f}% vs {hi_b2.min():.2f}–{hi_b2.max():.2f}%)")

    # Mark the 3 collapsed Bulk2SC chunks cleanly to the right of the blue bar
    for xi, v in zip(x + bw / 2, b2_pct):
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

    finalize_figure(fig, FIG / "QC_Fig8A_HSPC_Chunk_Bistability")


def build_fig8b_preharmony_identity():
    # Archived pre-Harmony 30-NN numbers (Real-A PCA-30, all COVID HSPC-labeled cells):
    #   PBISC fine: HSPC 4,158 / 4,639 (89.63%); non-HSPC 481 (10.37%)
    #   Bulk2SC fine: HSPC 0 (0.00%), T cell 4,250 (91.95%: T CD4 Helper 2,580, T CD8 Naive 1,272, other T 398),
    #                 Monocyte 264 (5.71%), DC/NK/B 108 (2.34%)
    pb_hspc = 4158 / 4639 * 100.0
    pb_other = 100.0 - pb_hspc

    b2_hspc = 0.0
    b2_t = 4250 / 4622 * 100.0
    b2_mono = 264 / 4622 * 100.0
    b2_other = 100.0 - b2_t - b2_mono

    apply_publication_style(FigureStyle(font_size=11.0, axes_linewidth=1.5))
    fig, ax = plt.subplots(figsize=(8.2, 3.35))
    fig.subplots_adjust(left=0.23, right=0.97, top=0.77, bottom=0.22)

    y = np.array([1.0, 0.0])
    h = 0.50

    # PBiSC row (y=1): 89.6% HSPC, 10.4% Other/Lymphoid
    ax.barh(1.0, pb_hspc, height=h, color="#0F4D92", edgecolor="white", lw=0.8)
    ax.barh(1.0, pb_other, left=pb_hspc, height=h, color="#B8C4D0", edgecolor="white", lw=0.8)
    ax.text(pb_hspc / 2, 1.0, f"HSPC  {pb_hspc:.1f}%", ha="center", va="center", fontsize=10.5, fontweight="bold", color="white")
    ax.text(pb_hspc + pb_other / 2, 1.0, f"{pb_other:.1f}%", ha="center", va="center", fontsize=9.0, color="#163149", fontweight="bold")

    # Bulk2SC row (y=0): 0.0% HSPC, 92.0% T cell, 5.7% Monocyte, 2.3% DC/NK/B
    ax.barh(0.0, b2_t, height=h, color="#B64342", edgecolor="white", lw=0.8)
    ax.barh(0.0, b2_mono, left=b2_t, height=h, color="#6B9E78", edgecolor="white", lw=0.8)
    ax.barh(0.0, b2_other, left=b2_t + b2_mono, height=h, color="#B8C4D0", edgecolor="white", lw=0.8)
    ax.text(b2_t / 2, 0.0, f"T cell  {b2_t:.1f}%  (0.0% HSPC)", ha="center", va="center", fontsize=10.5, fontweight="bold", color="white")
    ax.text(b2_t + b2_mono / 2, 0.0, f"{b2_mono:.1f}%", ha="center", va="center", fontsize=8.3, color="white", fontweight="bold")

    ax.set_yticks(y)
    ax.set_yticklabels(["PBiSC\n(n = 4,639)", "Bulk2SC\n(n = 4,622)"], fontsize=10.5, fontweight="bold")
    ax.get_yticklabels()[0].set_color("#0F4D92")
    ax.get_yticklabels()[1].set_color("#B64342")
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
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
    finalize_figure(fig, FIG / "QC_Fig8B_HSPC_PreHarmony_Identity")


def build_fig9a_cal_vs_meas_deg():
    deg = pd.read_csv(TAB / "fig5_deg_fidelity_5way.csv")
    groups = [
        ("sepsis", "T cell", "Sep\nT"), ("sepsis", "B cell", "Sep\nB"),
        ("sepsis", "NK cell", "Sep\nNK"), ("sepsis", "Monocyte", "Sep\nMono"),
        ("covid", "T cell", "COV\nT"), ("covid", "B cell", "COV\nB"),
        ("covid", "NK cell", "COV\nNK"), ("covid", "Monocyte", "COV\nMono"),
    ]
    def get_r(src):
        return [float(deg[(deg.cohort == c) & (deg.celltype == ct) & (deg.source == src)]["r"].iloc[0]) for c, ct, _ in groups]

    r_meas = get_r("bulk2scDiff_measured")
    r_cal = get_r("bulk2scDiff")
    r_pb = get_r("PBISC")

    apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=1.5))
    fig, ax = plt.subplots(figsize=(8.2, 3.35))
    fig.subplots_adjust(left=0.11, right=0.98, top=0.79, bottom=0.20)

    x = np.arange(len(groups))
    bw = 0.27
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

    ax.set_xticks(x)
    ax.set_xticklabels([g[2] for g in groups], fontsize=9.5)
    ax.set_ylabel("Unpaired logFC r vs Real", fontsize=10.2)
    ax.set_ylim(-0.15, 0.88)
    ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8])
    ax.set_title("60k Welch DEG | Calibration rescues Sepsis r, but large gap to PBiSC remains", fontsize=11.0, fontweight="bold", loc="left", pad=18, color="#163149")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 1.15), ncol=3, fontsize=8.8, frameon=False, handlelength=1.2, columnspacing=1.0)

    finalize_figure(fig, FIG / "QC_Fig9A_Bulk2scDiff_Cal_vs_Meas_DEG")


def build_fig9b_gene_shifts():
    gm_s = pd.read_csv(TAB / "qc_gene_means_sepsis.csv").set_index("gene")
    gm_c = pd.read_csv(TAB / "qc_gene_means_covid.csv").set_index("gene")

    genes = ["HBB", "JCHAIN", "MZB1", "TXNDC5", "DERL3", "DDX3Y", "USP9Y", "RPS4Y1"]
    lfc_s, lfc_c = [], []
    rows_out = []
    for g in genes:
        s_val = float(np.log2((gm_s.loc[g, "bulk2scDiff_cal"] + 1e-4) / (gm_s.loc[g, "bulk2scDiff_measured"] + 1e-4)))
        c_val = float(np.log2((gm_c.loc[g, "bulk2scDiff_cal"] + 1e-4) / (gm_c.loc[g, "bulk2scDiff_measured"] + 1e-4)))
        lfc_s.append(s_val); lfc_c.append(c_val)
        rows_out.append({
            "gene": g,
            "sepsis_log2_cal_vs_meas": round(s_val, 3),
            "covid_log2_cal_vs_meas": round(c_val, 3),
            "category": "Plasma/Erythroid rescue" if s_val > 0 else "5-donor Y-chr shift",
        })
    pd.DataFrame(rows_out).to_csv(TAB / "qc_bulk2scdiff_gene_shift_top.csv", index=False)

    apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=1.5))
    fig, ax = plt.subplots(figsize=(8.2, 3.45))
    fig.subplots_adjust(left=0.14, right=0.97, top=0.79, bottom=0.19)

    y = np.arange(len(genes))[::-1]
    bh = 0.36
    ax.axvline(0.0, color="#4D6274", lw=1.0)
    ax.axhline(2.5, color="#D0D8E0", ls="--", lw=1.0)

    ax.barh(y + bh / 2, lfc_s, height=bh, color="#9A4D8E", edgecolor="none", label="Sepsis (cal / measured)")
    ax.barh(y - bh / 2, lfc_c, height=bh, color="#42949E", edgecolor="none", label="COVID-19 (cal / measured)")

    for yi, vs, vc in zip(y, lfc_s, lfc_c):
        ax.text(vs + (0.12 if vs >= 0 else -0.12), yi + bh / 2, f"{vs:+.2f}",
                ha="left" if vs >= 0 else "right", va="center", fontsize=7.6, fontweight="bold", color="#7A3670")
        ax.text(vc + (0.12 if vc >= 0 else -0.12), yi - bh / 2, f"{vc:+.2f}",
                ha="left" if vc >= 0 else "right", va="center", fontsize=7.6, color="#2C6B73")

    ax.text(5.45, 5.2, "Plasma / Erythroid\nscale rescue", ha="right", va="center", fontsize=8.8, color="#4D6274", style="italic")
    ax.text(5.45, 1.0, "5-donor Y-chr\nover-shift (drift)", ha="right", va="center", fontsize=8.8, color="#B64342", style="italic")

    ax.set_yticks(y)
    ax.set_yticklabels(genes, fontsize=9.8, style="italic", fontweight="bold")
    ax.set_xlim(-3.3, 5.7)
    ax.set_xlabel(r"$\log_2$ (bulk2scDiff calibrated / measured mean UMI)", fontsize=10.2)
    ax.set_title("Gene-level calibration shifts: Ig/HBB rescue vs 5-donor sex-gene drift", fontsize=11.0, fontweight="bold", loc="left", pad=18, color="#163149")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 1.15), ncol=2, fontsize=9.0, frameon=False, handlelength=1.4)

    finalize_figure(fig, FIG / "QC_Fig9B_Bulk2scDiff_Gene_Shifts")


def main():
    build_fig8a_chunk_bistability()
    build_fig8b_preharmony_identity()
    build_fig9a_cal_vs_meas_deg()
    build_fig9b_gene_shifts()
    print("ALL 4 Q&A mechanism figures generated successfully!", flush=True)


if __name__ == "__main__":
    main()
