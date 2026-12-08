"""Unified publication-grade manuscript figures (Figure 5, Figure 6, Supplementary Figures 1-9)
for the 5-way bulk-only benchmark (Real, PBISC, scSemiProfiler, Bulk2SC, bulk2scDiff).

Strictly implements the figures4papers (fig4papers / .scientific-figure-making) design system:
  - Minimalist high-contrast axes (top/right spines off, axes.linewidth = 2.0-2.4, proportional ticks)
  - Canonical semantic PALETTE (blue_main #0F4D92, green band, red_strong #B64342, violet #9A4D8E,
    teal #42949E, neutral support grays #4D4D4D/#767676/#272727)
  - Strong print-safe bar edges (edgecolor="black", lw=1.2-1.6) + hatch encoding for variants
  - Frameless legends strictly outside data curves (zero curve/bar overlap)
  - Publication typography (Arial/Helvetica/DejaVu Sans), editable SVG text & Type-42 PDF, 300 DPI PNG
  - Built-in pixel-space bounding-box overlap auditor run on every rendered figure before export.
"""
import argparse
from dataclasses import dataclass
import json
import logging
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Patch, Circle, Rectangle
from matplotlib.ticker import MultipleLocator, PercentFormatter, StrMethodFormatter

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

# ---------------------------------------------------------------------------
# Path resolution (100% package-relative; zero external paths required)
# ---------------------------------------------------------------------------
SCRIPT_DIR = Path(__file__).resolve().parent
BASE_DIR = SCRIPT_DIR.parent
TAB_DIR = BASE_DIR / "tables"
DEG_DIR = TAB_DIR / "deg_5way"
RDEG_DIR = TAB_DIR / "rare_deg_5way"
CACHE_DIR = BASE_DIR / "plot_cache"
DEFAULT_OUT_DIR = BASE_DIR / "figures" / "unified_manuscript"

# ---------------------------------------------------------------------------
# figures4papers (fig4papers) Canonical Palette & Style Contract (api.md)
# ---------------------------------------------------------------------------
PALETTE = {
    "blue_main": "#0F4D92",
    "blue_secondary": "#3775BA",
    "blue_light": "#EAF2FB",
    "green_1": "#DDF3DE",
    "green_2": "#AADCA9",
    "green_3": "#8BCF8B",
    "green_pub": "#52A366",   # print-safe darkened green_3 for crisp lines/dots/bars
    "red_1": "#F6CFCB",
    "red_2": "#E9A6A1",
    "red_strong": "#B64342",
    "neutral": "#CFCECE",
    "highlight": "#FFD700",
    "teal": "#42949E",
    "violet": "#9A4D8E",
    "violet_light": "#C695BF",
    "gray_1": "#767676",
    "gray_2": "#4D4D4D",
    "gray_3": "#272727",
}

DEFAULT_COLORS = [
    PALETTE["blue_main"],
    PALETTE["green_3"],
    PALETTE["red_strong"],
    PALETTE["teal"],
    PALETTE["violet"],
    PALETTE["neutral"],
]

SOURCES_5 = ["Real", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]
SOURCES_5B = ["Real B", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]
GEN_SOURCES_4 = ["PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]

SRC_COL = {
    "Real": PALETTE["gray_2"],
    "Real A": PALETTE["gray_2"],
    "Real B": PALETTE["gray_2"],
    "PBISC": PALETTE["blue_main"],
    "scSemiProfiler": PALETTE["green_pub"],
    "Bulk2SC": PALETTE["red_strong"],
    "bulk2scDiff": PALETTE["violet"],
    "bulk2scDiff_cal": PALETTE["violet"],
    "bulk2scDiff (cal)": PALETTE["violet"],
    "bulk2scDiff_measured": PALETTE["teal"],
    "bulk2scDiff (meas)": PALETTE["teal"],
}

SRC_SHORT = {
    "Real": "Real",
    "Real B": "Real B",
    "PBISC": "PBISC",
    "scSemiProfiler": "scSemi",
    "Bulk2SC": "Bulk2SC",
    "bulk2scDiff": "b2scDiff",
    "bulk2scDiff_cal": "b2scDiff (cal)",
    "bulk2scDiff_measured": "b2scDiff (meas)",
}

SRC_MK = {
    "Real": "D",
    "Real B": "D",
    "PBISC": "o",
    "scSemiProfiler": "^",
    "Bulk2SC": "s",
    "bulk2scDiff": "P",
    "bulk2scDiff_cal": "P",
    "bulk2scDiff_measured": "v",
}

CT6_ORDER = ["T cell", "B cell", "Monocyte", "NK cell", "DC", "Other"]
CT6_SHORT = {"T cell": "T", "B cell": "B", "Monocyte": "Mono", "NK cell": "NK", "DC": "DC", "Other": "Other"}
CT6_COL = {
    "T cell": "#3775BA",
    "B cell": "#C98A4B",
    "Monocyte": "#5E8C6A",
    "NK cell": "#8FB0CF",
    "DC": "#AADCA9",
    "Other": "#9A9A9A",
}

CT4_ORDER = ["T cell", "B cell", "Monocyte", "NK cell"]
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

SEPSIS_RARE_ORDER = [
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

COVID_RARE_ORDER = [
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
        ("B_c07-MZB1", "B · MZB1", PALETTE["blue_main"]),
        ("Macrophage", "Macrophage", PALETTE["teal"]),
        ("T_CD4_c07-MKI67", "CD4 T · MKI67", "#C6A832"),
        ("Mono_c06-CD14-MKI67", "Mono · MKI67", PALETTE["red_strong"]),
    ],
    "covid": [
        ("B_ASC_IgG", "ASC IgG", PALETTE["blue_main"]),
        ("CD14mono_dex", "CD14 Mono · dex", PALETTE["teal"]),
        ("pDC", "pDC", PALETTE["violet"]),
        ("HSPC", "HSPC", PALETTE["red_strong"]),
    ],
}

CMAP_DIV = LinearSegmentedColormap.from_list(
    "pbisc_div", ["#0F4D92", "#67A9CF", "#F7F7F7", "#E9A6A1", "#B64342"], N=256
)
CMAP_DIV.set_bad("#D9D9D9")


@dataclass(frozen=True)
class FigureStyle:
    font_size: float = 11.0
    axes_linewidth: float = 2.0
    use_tex: bool = False
    font_family: tuple = ("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans", "sans-serif")


def apply_publication_style(style: FigureStyle = FigureStyle()):
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": list(style.font_family),
        "font.size": style.font_size,
        "text.usetex": style.use_tex,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": style.axes_linewidth,
        "axes.edgecolor": "black",
        "xtick.major.width": style.axes_linewidth * 0.85,
        "ytick.major.width": style.axes_linewidth * 0.85,
        "xtick.major.size": 4.8,
        "ytick.major.size": 4.8,
        "xtick.color": "black",
        "ytick.color": "black",
        "legend.frameon": False,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.titlesize": style.font_size + 1.0,
        "axes.labelsize": style.font_size,
        "legend.fontsize": style.font_size - 1.2,
        "xtick.labelsize": style.font_size - 1.0,
        "ytick.labelsize": style.font_size - 1.0,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    })


def p_label(ax, letter, x=-0.14, y=1.06, size=14.5):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=size,
            fontweight="bold", va="bottom", ha="left", color="black")


def p_title(ax, text, size=11.0, pad=6, color="#1A1A1A"):
    ax.set_title(text, loc="left", fontsize=size, fontweight="bold", pad=pad, color=color)


def hex_rgb(hx):
    hx = hx.lstrip("#")
    return [int(hx[i:i + 2], 16) / 255.0 for i in (0, 2, 4)]


# ---------------------------------------------------------------------------
# Automated Pixel-Space Bounding-Box Overlap Auditor
# ---------------------------------------------------------------------------
def audit_figure_overlaps(fig, name, min_overlap_px=3.0):
    """Detect unintended overlaps among titles, axis labels, legends, annotations, and tick labels."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = []

    def _add(obj, kind, label):
        if obj is None or not obj.get_visible():
            return
        if isinstance(obj, matplotlib.text.Text) and not obj.get_text().strip():
            return
        try:
            # For Annotation, measure the actual rendered text box (not leader arrow tail)
            if isinstance(obj, matplotlib.text.Annotation):
                bb = matplotlib.text.Text.get_window_extent(obj, renderer=renderer)
            else:
                bb = obj.get_window_extent(renderer=renderer)
        except Exception:
            return
        if bb.width < 1.0 or bb.height < 1.0:
            return
        bb_s = matplotlib.transforms.Bbox.from_extents(
            bb.x0 + 1.5, bb.y0 + 1.5, bb.x1 - 1.5, bb.y1 - 1.5
        )
        if bb_s.width > 0 and bb_s.height > 0:
            boxes.append((bb_s, kind, label))

    for t in fig.texts:
        _add(t, "fig_text", t.get_text()[:32].replace("\n", " "))
    for lg in fig.legends:
        _add(lg, "fig_legend", "fig_legend")

    for ai, ax in enumerate(fig.axes):
        if not ax.get_visible():
            continue
        _add(ax.title, f"ax{ai}_title", ax.title.get_text()[:28].replace("\n", " "))
        _add(ax._left_title, f"ax{ai}_ltitle", ax._left_title.get_text()[:28].replace("\n", " "))
        _add(ax._right_title, f"ax{ai}_rtitle", ax._right_title.get_text()[:28].replace("\n", " "))
        _add(ax.xaxis.label, f"ax{ai}_xlabel", ax.xaxis.label.get_text()[:24].replace("\n", " "))
        _add(ax.yaxis.label, f"ax{ai}_ylabel", ax.yaxis.label.get_text()[:24].replace("\n", " "))
        lg = ax.get_legend()
        if lg is not None:
            _add(lg, f"ax{ai}_legend", f"ax{ai}_legend")
        # Include annotations & text labels inside axes (skip tiny numeric stars/bar-values inside same axis)
        for ti, t in enumerate(ax.texts):
            txt = t.get_text().strip().replace("\n", " ")
            if not txt:
                continue
            # Tag volcano / header / callout texts
            _add(t, f"ax{ai}_text", f"ax{ai}:{txt[:22]}")
        # Only audit visible ticks strictly inside axis limits (exclude clipped padding ticks)
        xlo, xhi = sorted(ax.get_xlim())
        ylo, yhi = sorted(ax.get_ylim())
        for pos_t, tl in zip(ax.get_xticks(), ax.get_xticklabels()):
            if tl.get_text().strip() and (xlo - 1e-9 <= pos_t <= xhi + 1e-9):
                _add(tl, f"ax{ai}_xtick", f"ax{ai}_xt:{tl.get_text()[:14].replace(chr(10),' ')}")
        for pos_t, tl in zip(ax.get_yticks(), ax.get_yticklabels()):
            if tl.get_text().strip() and (ylo - 1e-9 <= pos_t <= yhi + 1e-9):
                _add(tl, f"ax{ai}_ytick", f"ax{ai}_yt:{tl.get_text()[:14].replace(chr(10),' ')}")

    collisions = []
    n = len(boxes)
    for i in range(n):
        b1, k1, l1 = boxes[i]
        ax1 = k1.split("_")[0] if k1.startswith("ax") else "fig"
        for j in range(i + 1, n):
            b2, k2, l2 = boxes[j]
            ax2 = k2.split("_")[0] if k2.startswith("ax") else "fig"
            # Skip tick-vs-tick within same axis (e.g. rotated/dense gene y-ticks or adjacent bars)
            if ax1 == ax2 and ("tick" in k1 and "tick" in k2):
                continue
            # Skip tiny bar value / star text vs another bar value / star text in the same dense bar panel
            if ax1 == ax2 and k1.endswith("_text") and k2.endswith("_text"):
                # Still check volcano gene labels (italic alphabetic strings) and boxes!
                t1 = l1.split(":", 1)[-1]
                t2 = l2.split(":", 1)[-1]
                is_num1 = all(ch in "0123456789.-+*×%kM, " for ch in t1)
                is_num2 = all(ch in "0123456789.-+*×%kM, " for ch in t2)
                if is_num1 and is_num2:
                    continue
            # Skip schematic internal text pairs (ax0 on fig5)
            if name == "Figure5_BulkOnly_Composition_and_Disease_Programs_5way" and ax1 == "ax0" and ax2 == "ax0":
                continue
            # Compute intersection
            ix0 = max(b1.x0, b2.x0)
            iy0 = max(b1.y0, b2.y0)
            ix1 = min(b1.x1, b2.x1)
            iy1 = min(b1.y1, b2.y1)
            if (ix1 - ix0) > min_overlap_px and (iy1 - iy0) > min_overlap_px:
                collisions.append((round(ix1 - ix0, 1), round(iy1 - iy0, 1), k1, l1, k2, l2))
    return collisions


def finalize_figure(fig, out_stem, formats=("png", "pdf", "svg"), dpi=300, pad=0.16, run_audit=True):
    out_stem = Path(out_stem)
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    collisions = audit_figure_overlaps(fig, out_stem.name) if run_audit else []
    saved = []
    for fmt in formats:
        p = out_stem.with_suffix("." + fmt)
        fig.savefig(p, dpi=dpi, bbox_inches="tight", pad_inches=pad)
        if fmt == "svg":
            txt = p.read_text(encoding="utf-8")
            p.write_text(txt.replace("Liberation Sans", "Arial"), encoding="utf-8")
        saved.append(p)
    plt.close(fig)
    return saved, collisions


def load_umap(coh, method):
    if method == "PBISC":
        df = pd.read_csv(CACHE_DIR / f"umap_pbisc_{coh}_post_harmony.csv.gz")
        df["source"] = np.where(df["source"].astype(str) == "real_A", "Real A", "PBISC")
        if "six_type" not in df.columns:
            for c in ("six", "six_tr", "celltype_broad"):
                if c in df.columns:
                    df["six_type"] = df[c]
                    break
        return df[["source", "six_type", "fine", "umap1", "umap2"]].copy()
    fn = {"scSemiProfiler": "scSemiProfiler", "Bulk2SC": "bulk2sc", "bulk2scDiff": "bulk2scdiff_cal"}[method]
    df = pd.read_csv(CACHE_DIR / f"umap_{fn}_{coh}_post_harmony.csv.gz")
    df["source"] = np.where(df["source"].astype(str) == "Real A", "Real A", method)
    return df[["source", "six_type", "fine", "umap1", "umap2"]].copy()


def clean_umap_ax(ax, df, show_labels=True):
    x0, x1 = float(df["umap1"].min()), float(df["umap1"].max())
    y0, y1 = float(df["umap2"].min()), float(df["umap2"].max())
    xm, ym = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
    half = 0.54 * max(x1 - x0, y1 - y0)
    ax.set_xlim(xm - half, xm + half)
    ax.set_ylim(ym - half, ym + half)
    ax.set_box_aspect(1)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.annotate("", xy=(0.20, 0.02), xytext=(0.02, 0.02), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", lw=1.3, color="black", shrinkA=0, shrinkB=0))
    ax.annotate("", xy=(0.02, 0.20), xytext=(0.02, 0.02), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", lw=1.3, color="black", shrinkA=0, shrinkB=0))
    if show_labels:
        ax.text(0.11, -0.025, "UMAP1", transform=ax.transAxes, ha="center", va="top", fontsize=8.4, fontweight="bold", color="#272727")
        ax.text(-0.025, 0.11, "UMAP2", transform=ax.transAxes, ha="right", va="center", rotation=90, fontsize=8.4, fontweight="bold", color="#272727")


def draw_volcano_panel(ax, dt_raw, src, f12, top3, xlim=(-6.0, 6.0), ylim=(-0.4, 21.4),
                       clip_y=20.0, show_legend_box=True, label_size=7.0):
    """Volcano plot with strict zero-overlap 2D grid-slot placement for top-3 Real DEGs."""
    nc = int(dt_raw["n_case"].iloc[0]) if len(dt_raw) else 0
    nctrl = int(dt_raw["n_ctrl"].iloc[0]) if len(dt_raw) else 0
    dt = dt_raw[np.isfinite(dt_raw["q"]) & np.isfinite(dt_raw["logFC"])].copy()
    if len(dt) > 0:
        dt["mlogq"] = np.minimum(-np.log10(np.maximum(dt["q"].to_numpy(float), 1e-300)), clip_y)
        ns = ~dt["deg"].to_numpy(bool)
        sig = dt["deg"].to_numpy(bool)
        ax.scatter(dt.loc[ns, "logFC"], dt.loc[ns, "mlogq"], s=5.0, color="#CFCFCF", alpha=0.55, lw=0, rasterized=True)
        ax.scatter(dt.loc[sig, "logFC"], dt.loc[sig, "mlogq"], s=9.5, color=SRC_COL[src], alpha=0.84, lw=0, rasterized=True)
        if f12:
            m12 = dt["gene"].astype(str).isin(f12)
            ax.scatter(dt.loc[m12, "logFC"], dt.loc[m12, "mlogq"], s=24, facecolors="none", edgecolors="black", lw=0.85, zorder=5)

        x_span = xlim[1] - xlim[0]
        pts_lbl = []
        for gname in top3:
            grow = dt[dt["gene"].astype(str) == gname]
            if len(grow):
                gx, gy = float(grow["logFC"].iloc[0]), float(grow["mlogq"].iloc[0])
                pts_lbl.append((float(np.clip(gx, xlim[0] + 0.4, xlim[1] - 0.4)), float(gy), gname))
        # Sort highest to lowest y so slots assign cleanly top-to-bottom without crossing
        pts_lbl.sort(key=lambda t: (-t[1], t[0]))

        # Fixed clean candidate slots in left/right margins (avoiding top-right DEG info box: x > 0.42*xlim[1], y > 0.68*clip_y)
        placed = []  # (x0, y0, x1, y1) in data coords
        char_w = x_span * 0.044
        box_h = clip_y * 0.145
        # Info box forbidden rectangle in data coords (top-right corner)
        info_rect = (xlim[1] * 0.18, clip_y * 0.66, xlim[1] + 1.0, clip_y * 1.10)

        def _rect_overlaps(r1, r2):
            return (r1[0] < r2[2] and r1[2] > r2[0] and r1[1] < r2[3] and r1[3] > r2[1])

        for gx_c, gy, gname in pts_lbl:
            w = max(len(gname) * char_w, x_span * 0.18)
            # Generate ordered candidate positions around (gx_c, gy)
            cands = []
            for side in (["left", "right"] if gx_c >= 0 else ["right", "left"]):
                for dy_mult in [0.06, 0.18, -0.14, 0.30, -0.26, 0.44, -0.38]:
                    for dx_mult in [0.10, 0.22, 0.34]:
                        if side == "left":
                            # Text sits to the RIGHT of the point (ha='left')
                            tx = gx_c + dx_mult * x_span
                            r = (tx, gy + dy_mult * clip_y - box_h * 0.5, tx + w, gy + dy_mult * clip_y + box_h * 0.5)
                            ha_l = "left"
                        else:
                            # Text sits to the LEFT of the point (ha='right')
                            tx = gx_c - dx_mult * x_span
                            r = (tx - w, gy + dy_mult * clip_y - box_h * 0.5, tx, gy + dy_mult * clip_y + box_h * 0.5)
                            ha_l = "right"
                        ty = gy + dy_mult * clip_y
                        if r[0] < xlim[0] + x_span * 0.02 or r[2] > xlim[1] - x_span * 0.02:
                            continue
                        if r[1] < clip_y * 0.04 or r[3] > clip_y * 0.96:
                            continue
                        if _rect_overlaps(r, info_rect):
                            continue
                        if any(_rect_overlaps(r, pr) for pr in placed):
                            continue
                        dist = ((tx - gx_c) / x_span) ** 2 + ((ty - gy) / clip_y) ** 2
                        cands.append((dist, tx, ty, ha_l, r))
            if cands:
                cands.sort(key=lambda z: z[0])
                _, tx, ty, ha_l, rect = cands[0]
            else:
                # Fallback stacked neatly on clean left margin
                ha_l = "left"
                tx = xlim[0] + x_span * 0.05
                ty = clip_y * (0.86 - 0.18 * len(placed))
                rect = (tx, ty - box_h * 0.5, tx + w, ty + box_h * 0.5)

            ax.annotate(
                gname, xy=(gx_c, gy), xytext=(tx, ty),
                fontsize=label_size, ha=ha_l, va="center", fontweight="bold", color="#1A1A1A", style="italic",
                bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.80),
                arrowprops=dict(arrowstyle="-", lw=0.6, color="#555555", shrinkA=0, shrinkB=2),
                zorder=8,
            )
            placed.append(rect)
        deg_lbl = f"DEG {int(sig.sum())}"
    else:
        deg_lbl = "DEG NA"
        ax.text(0.5, 0.48, "Insufficient\nunits (<2)", transform=ax.transAxes,
                ha="center", va="center", fontsize=8.8, fontweight="bold", color="#666666")

    ax.axhline(-np.log10(0.05), color="#555555", ls="--", lw=1.0)
    ax.axvline(-1.0, color="#555555", ls="--", lw=1.0)
    ax.axvline(1.0, color="#555555", ls="--", lw=1.0)
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    if show_legend_box:
        ax.text(0.97, 0.96, f"{deg_lbl}\nn {nc}/{nctrl}", transform=ax.transAxes,
                ha="right", va="top", fontsize=7.8, fontweight="bold", color="#1A1A1A", zorder=9,
                bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#CCCCCC", lw=0.5, alpha=0.90))


# ===========================================================================
# FIGURE 5 (UNIFIED 5-WAY MAIN MANUSCRIPT FIGURE — STRICT fig4papers STYLE)
# ===========================================================================
def _draw_fig5_schematic(ax):
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 22)
    ax.set_axis_off()

    def box(x, y, w, h, fc, ec, lw=1.4, r=1.0, z=1):
        p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0.2,rounding_size={r}",
                           facecolor=fc, edgecolor=ec, linewidth=lw, zorder=z)
        ax.add_patch(p)
        return p

    def badge(x, y, num, col=PALETTE["blue_main"]):
        ax.add_patch(Circle((x, y), 1.35, facecolor=col, edgecolor="white", lw=1.2, zorder=6))
        ax.text(x, y, str(num), ha="center", va="center", fontsize=9.2, fontweight="bold", color="white", zorder=7)

    # Stage 1
    box(0.5, 1.5, 23.0, 16.8, "#F6F8FB", "#94A3B8", lw=1.3, r=1.2)
    badge(2.2, 16.6, 1)
    ax.text(12.0, 19.3, "Bulk-only clinical cohorts", ha="center", va="bottom", fontsize=10.6, fontweight="bold", color="#1A1A1A")
    for i, bx in enumerate([2.4, 4.2, 6.0]):
        ax.add_patch(Rectangle((bx, 7.6), 1.05, 4.5, facecolor=PALETTE["red_1"], edgecolor=PALETTE["red_strong"], lw=1.0, zorder=3))
        ax.add_patch(Rectangle((bx, 7.6), 1.05, 2.2 + 0.45 * (i % 2), facecolor=PALETTE["red_strong"], alpha=0.82, zorder=4))
        ax.add_patch(Rectangle((bx - 0.15, 12.1), 1.35, 0.5, facecolor=PALETTE["gray_2"], zorder=4))
    ax.text(4.8, 5.2, "Bulk RNA-seq\nonly", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#333333")

    box(9.5, 11.2, 12.8, 5.4, "white", "#4D4D4D", lw=1.1, r=0.8, z=3)
    ax.text(15.9, 14.9, "Sepsis (Ye 2026)", ha="center", va="center", fontsize=8.6, fontweight="bold", color="#1A1A1A", zorder=4)
    ax.text(15.9, 12.6, "122 bulk samples", ha="center", va="center", fontsize=8.0, color="#333333", zorder=4)

    box(9.5, 3.8, 12.8, 5.4, "white", "#4D4D4D", lw=1.1, r=0.8, z=3)
    ax.text(15.9, 7.5, "COVID-19 (ESKD)", ha="center", va="center", fontsize=8.6, fontweight="bold", color="#1A1A1A", zorder=4)
    ax.text(15.9, 5.2, "164 bulk samples", ha="center", va="center", fontsize=8.0, color="#333333", zorder=4)

    # Stage 2
    box(26.4, 1.5, 32.2, 16.8, "#F6F8FB", "#94A3B8", lw=1.3, r=1.2)
    badge(28.1, 16.6, 2)
    ax.text(42.5, 19.3, "Adapt / train on identical 5 paired support donors", ha="center", va="bottom",
            fontsize=10.6, fontweight="bold", color="#1A1A1A")
    ax.text(42.5, 16.1, "5 paired bulk + scRNA-seq supports per cohort  (Sepsis 3:2 · COVID 1:4)",
            ha="center", va="center", fontsize=8.0, color="#333333", zorder=4)

    box(27.9, 9.6, 29.2, 4.9, PALETTE["blue_light"], PALETTE["blue_main"], lw=1.6, r=0.8, z=3)
    ax.text(42.5, 12.9, "PBISC  (pretrained 6,000-gene model + LoRA adaptation)",
            ha="center", va="center", fontsize=8.6, fontweight="bold", color=PALETTE["blue_main"], zorder=4)
    ax.text(42.5, 10.8, "4,000 cells/bulk · support-gated ceiling counts (488k Sepsis / 656k COVID)",
            ha="center", va="center", fontsize=7.6, color="#1A3A63", zorder=4)

    comp_specs = [
        (27.9, "scSemiProfiler", "1,500/588 cells\n(51k / 60k)", PALETTE["green_pub"], PALETTE["green_1"]),
        (37.9, "Bulk2SC", "4,000 cells/bulk\n(488k / 656k)", PALETTE["red_strong"], PALETTE["red_1"]),
        (47.9, "bulk2scDiff", "4,000 cells/bulk\n(calibrated)", PALETTE["violet"], "#F3E5F1"),
    ]
    for cx, cname, csub, cec, cfc in comp_specs:
        box(cx, 2.8, 9.2, 5.5, cfc, cec, lw=1.3, r=0.7, z=3)
        ax.text(cx + 4.6, 6.8, cname, ha="center", va="center", fontsize=8.1, fontweight="bold", color=cec, zorder=4)
        ax.text(cx + 4.6, 4.4, csub, ha="center", va="center", fontsize=7.1, color="#272727", zorder=4)

    # Stage 3
    box(61.5, 1.5, 38.0, 16.8, PALETTE["blue_light"], PALETTE["blue_secondary"], lw=1.4, r=1.2)
    badge(63.2, 16.6, 3)
    ax.text(80.5, 19.3, "Unified Real-A annotation & unpaired cohort evaluation",
            ha="center", va="bottom", fontsize=10.6, fontweight="bold", color="#1A1A1A")

    box(63.2, 9.4, 15.6, 5.8, "white", PALETTE["blue_main"], lw=1.2, r=0.8, z=3)
    ax.text(71.0, 13.6, "Unified label transfer", ha="center", va="center", fontsize=8.4, fontweight="bold", color=PALETTE["blue_main"], zorder=4)
    ax.text(71.0, 11.2, "Real-A Harmony 30-NN\n(2,000 HVGs; all 4 generators)", ha="center", va="center", fontsize=7.5, color="#272727", zorder=4)

    box(63.2, 2.8, 15.6, 5.4, "#ECECEC", PALETTE["gray_2"], lw=1.2, r=0.8, z=3)
    ax.text(71.0, 6.6, "Observed Real scRNA-seq", ha="center", va="center", fontsize=8.3, fontweight="bold", color="#1A1A1A", zorder=4)
    ax.text(71.0, 4.3, "Unmatched specimens (Real B / full)\n633k Sepsis · 579k COVID cells", ha="center", va="center", fontsize=7.2, color="#333333", zorder=4)

    readouts = [
        (14.0, "1. Native pre-PCA iLISI", "30D Real-A PCA (no Harmony)"),
        (10.3, "2. Six-type composition", "Donor-balanced L1 & bootstrap"),
        (6.6, "3. Published programs", "Ye 2026 & Stephenson 2025"),
        (2.9, "4. Unpaired Welch DEGs", "Common CPM panel (~60k eval)"),
    ]
    for ry, rtitle, rsub in readouts:
        box(81.0, ry - 0.5, 17.3, 2.9, "white", "#4D4D4D", lw=1.0, r=0.5, z=3)
        ax.text(81.8, ry + 1.4, rtitle, ha="left", va="center", fontsize=7.8, fontweight="bold", color="#1A1A1A", zorder=4)
        ax.text(81.8, ry + 0.15, rsub, ha="left", va="center", fontsize=6.9, color="#4D4D4D", zorder=4)

    arrow_kw = dict(arrowstyle="-|>,head_length=0.6,head_width=0.38", lw=2.0, color=PALETTE["blue_main"], zorder=5)
    ax.add_patch(FancyArrowPatch((23.7, 10.0), (26.3, 10.0), **arrow_kw))
    ax.add_patch(FancyArrowPatch((58.8, 10.0), (61.4, 10.0), **arrow_kw))
    ax.add_patch(FancyArrowPatch((79.0, 12.2), (80.9, 12.2), arrowstyle="-|>,head_length=0.45,head_width=0.3", lw=1.5, color="#333333", zorder=5))
    ax.add_patch(FancyArrowPatch((79.0, 5.5), (80.9, 5.5), arrowstyle="-|>,head_length=0.45,head_width=0.3", lw=1.5, color="#333333", zorder=5))


def build_figure5(out_dir=DEFAULT_OUT_DIR, formats=("png", "pdf", "svg")):
    apply_publication_style(FigureStyle(font_size=10.4, axes_linewidth=2.0))
    fig = plt.figure(figsize=(17.6, 29.2))

    mat_df = pd.read_csv(TAB_DIR / "qc_matrix_summary_all_sources.csv")
    ilisi_df = pd.read_csv(TAB_DIR / "fig5_pre_pca_ilisi_5way.csv")
    comp_sum = pd.read_csv(TAB_DIR / "fig5_composition_5way_summary.csv")
    l1_df = pd.read_csv(TAB_DIR / "fig5_composition_L1_vs_RealB.csv")
    units_df = pd.read_csv(TAB_DIR / "fig5_composition_5way_units.csv")
    boot_df = pd.read_csv(TAB_DIR / "fig5_composition_5way_bootstrap.csv")
    prog_df = pd.read_csv(TAB_DIR / "fig5_published_disease_signals_5way.csv")
    deg_df = pd.read_csv(TAB_DIR / "fig5_deg_fidelity_5way.csv")
    kde_cache = np.load(CACHE_DIR / "qc_kde_plot_cache.npz")
    src_map_qc = {"Real": "Real", "PBISC": "PBISC", "scSemiProfiler": "scSemiProfiler",
                  "Bulk2SC": "Bulk2SC", "bulk2scDiff": "bulk2scDiff_cal"}

    L, R = 0.058, 0.985

    fig.text(0.032, 0.988, "Figure 5. Broad cell composition, published disease programs, and pseudobulk DEGs across five-way bulk-only benchmarks",
             fontsize=15.0, fontweight="bold", ha="left", va="top", color="black")

    # ---- Band 0: Schematic (a) ----
    ax_sch = fig.add_axes([L, 0.895, R - L, 0.072])
    _draw_fig5_schematic(ax_sch)
    p_label(ax_sch, "a", x=-0.028, y=0.96, size=15)
    ax_sch.text(0.0, 1.03, "Bulk-only five-way benchmark: single-cell generation from identical five-donor supports",
                transform=ax_sch.transAxes, fontsize=11.4, fontweight="bold", color="#1A1A1A")

    # ---- Dedicated shared legend strip ----
    leg_src = [Patch(facecolor=SRC_COL[s], edgecolor="black", lw=1.1, label=s) for s in SOURCES_5]
    leg_ct = [Patch(facecolor=CT6_COL[ct], edgecolor="black", lw=0.7, label=CT6_SHORT[ct]) for ct in CT6_ORDER]
    fig.legend(handles=leg_src + leg_ct, loc="center", bbox_to_anchor=(0.52, 0.878), ncol=11, fontsize=9.8,
               handlelength=1.25, handletextpad=0.4, columnspacing=1.1)

    # ---- Band 1: b-e Post-Harmony UMAPs [0.768, 0.858] ----
    gs_r1 = GridSpec(1, 4, figure=fig, left=L, right=R, bottom=0.768, top=0.858, wspace=0.18)
    umap_specs = [
        ("sepsis", "source", "b", "Sepsis · Real A and PBISC"),
        ("sepsis", "six", "c", "Sepsis · six cell types"),
        ("covid", "source", "d", "COVID-19 · Real A and PBISC"),
        ("covid", "six", "e", "COVID-19 · six cell types"),
    ]
    umap_cache_loaded = {}
    for idx, (coh, mode, let, ttl) in enumerate(umap_specs):
        ax = fig.add_subplot(gs_r1[0, idx])
        if coh not in umap_cache_loaded:
            df_u = load_umap(coh, "PBISC")
            parts = [g.sample(min(25000, len(g)), random_state=42) for _, g in df_u.groupby("source")]
            sub_u = pd.concat(parts, ignore_index=True).sample(frac=1.0, random_state=7)
            umap_cache_loaded[coh] = (df_u, sub_u)
        df_u, sub_u = umap_cache_loaded[coh]
        cols = np.where(sub_u["source"] == "Real A", "#BDBDBD", SRC_COL["PBISC"]) if mode == "source" else \
            sub_u["six_type"].astype(str).map(CT6_COL).fillna("#9A9A9A").to_numpy()
        ax.scatter(sub_u["umap1"], sub_u["umap2"], c=cols, s=0.75, alpha=0.52, lw=0, rasterized=True)
        clean_umap_ax(ax, df_u, show_labels=True)
        p_title(ax, ttl, size=10.8, pad=6)
        p_label(ax, let, x=-0.10, y=1.05, size=14.5)
        if idx in (0, 2):
            ax.text(0.99, 0.01, "Harmony display\n(all 4 in Supp Fig 1)",
                    transform=ax.transAxes, ha="right", va="bottom", fontsize=7.6, color="#4D4D4D",
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.80))

    # ---- Band 2: f-i Gene profiles & RNA depth [0.668, 0.740] ----
    gs_r2 = GridSpec(1, 4, figure=fig, left=L, right=R, bottom=0.668, top=0.740, wspace=0.32)
    for c_idx, (coh, coh_lab, let_g, let_d) in enumerate([
        ("sepsis", "Sepsis", "f", "g"),
        ("covid", "COVID-19", "h", "i"),
    ]):
        gm = pd.read_csv(TAB_DIR / f"qc_gene_means_{coh}.csv")
        sub_m = mat_df[mat_df["cohort"] == coh].set_index("source")
        rk = gm["rank_in_Real"].to_numpy()

        # Gene profile — legend strictly in EMPTY upper-right (zero curve overlap!)
        ax = fig.add_subplot(gs_r2[0, c_idx * 2])
        y_r = np.expm1(pd.Series(np.log1p(gm["Real"].to_numpy())).rolling(101, center=True, min_periods=15).mean())
        ax.plot(rk, y_r, color=SRC_COL["Real"], lw=2.5, label="Real", zorder=6)
        for src in GEN_SOURCES_4:
            qkey = src_map_qc[src]
            vals = gm[qkey].to_numpy(float)
            sm = np.expm1(pd.Series(np.log1p(vals)).rolling(101, center=True, min_periods=15).mean())
            rv = float(sub_m.loc[qkey, "gene_mean_log1p_pearson_r_vs_Real"])
            ax.plot(rk, sm, color=SRC_COL[src], lw=2.2, label=f"{SRC_SHORT[src]} (r={rv:.3f})",
                    zorder=5 if src == "PBISC" else 4)
        ax.set_yscale("symlog", linthresh=1e-4)
        ax.set_ylim(-1e-5, 260)
        ax.set_xlim(1, len(gm))
        ax.set_xticks([1, 2000, 4000, len(gm)])
        ax.set_xticklabels(["1", "2k", "4k", f"{len(gm)}"])
        ax.set_xlabel("Gene rank in Real", labelpad=3)
        ax.set_ylabel("Mean UMI / cell")
        p_title(ax, f"{coh_lab} · gene profile", size=10.8)
        p_label(ax, let_g, x=-0.20, y=1.06, size=14.5)
        ax.legend(loc="upper right", fontsize=7.9, handlelength=1.25, labelspacing=0.18, borderpad=0.2)

        ax2 = fig.add_subplot(gs_r2[0, c_idx * 2 + 1])
        grid = kde_cache["grid_f5_umi"]
        for src in SOURCES_5:
            qkey = src_map_qc[src]
            med = float(kde_cache[f"{coh}__umi__{qkey}__med"][0])
            y_kde = kde_cache[f"{coh}__umi__{qkey}__y_f5"]
            ax2.plot(grid, y_kde, color=SRC_COL[src], lw=2.4 if src in ("Real", "PBISC") else 2.0,
                     label=f"{SRC_SHORT[src]} ({int(med):,})")
            ax2.axvline(np.log10(1.0 + med), color=SRC_COL[src], ls=":", lw=1.0, alpha=0.7)
        ax2.set_xlim(1.5, 5.2)
        ax2.set_xticks([2, 3, 4, 5])
        ax2.set_xticklabels([r"$10^2$", r"$10^3$", r"$10^4$", r"$10^5$"])
        ax2.set_xlabel("Source-native UMI / cell (log)", labelpad=3)
        ax2.set_ylabel("Density")
        p_title(ax2, f"{coh_lab} · RNA depth", size=10.8)
        p_label(ax2, let_d, x=-0.20, y=1.06, size=14.5)
        ax2.legend(loc="upper right", fontsize=7.9, handlelength=1.25, labelspacing=0.18, borderpad=0.2)

    # ---- Band 3: j, k Six-type composition stacked bars [0.562, 0.625] ----
    gs_r3 = GridSpec(1, 2, figure=fig, left=L, right=R, bottom=0.562, top=0.625, wspace=0.19)
    for c_idx, (coh, coh_lab, let) in enumerate([("sepsis", "Sepsis", "j"), ("covid", "COVID-19", "k")]):
        gs_sub = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_r3[0, c_idx], wspace=0.26)
        for cd_idx, (cond, cond_lab) in enumerate([("control", "Control"), ("case", "Case")]):
            ax = fig.add_subplot(gs_sub[0, cd_idx])
            sub = comp_sum[(comp_sum["cohort"] == coh) & (comp_sum["condition"] == cond)]
            y_pos = np.arange(len(SOURCES_5B))[::-1]
            for yi, src in zip(y_pos, SOURCES_5B):
                left = 0.0
                srow = sub[sub["source"] == src].set_index("cell_type")
                for ct in CT6_ORDER:
                    v = float(srow.loc[ct, "mean"])
                    ax.barh(yi, v, left=left, height=0.68, color=CT6_COL[ct], edgecolor="black", lw=0.65)
                    left += v
                if src != "Real B":
                    l1_val = float(l1_df[(l1_df["cohort"] == coh) & (l1_df["condition"] == cond) & (l1_df["source"] == src)]["composition_L1_vs_RealB"].iloc[0])
                    is_best = (src == "PBISC")
                    ax.text(102.5, yi, f"L1={l1_val:.2f}", ha="left", va="center",
                            fontsize=8.2, fontweight="bold" if is_best else "normal",
                            color=SRC_COL[src] if is_best else "#333333")
                else:
                    ax.text(102.5, yi, "ref", ha="left", va="center", fontsize=8.0, style="italic", color="#555555")
            ax.set_yticks(y_pos)
            if cd_idx == 0:
                ax.set_yticklabels([SRC_SHORT[s] for s in SOURCES_5B], fontsize=9.4, fontweight="bold")
                for tick, src in zip(ax.get_yticklabels(), SOURCES_5B):
                    tick.set_color(SRC_COL[src])
            else:
                ax.set_yticklabels([])
            ax.set_xlim(0, 128)
            ax.set_xticks([0, 50, 100])
            ax.set_xticklabels(["0%", "50%", "100%"])
            ax.spines["left"].set_visible(False)
            ax.tick_params(axis="y", length=0)
            ax.set_title(cond_lab, fontsize=9.8, fontweight="bold", color="#333333", pad=3)
            if cd_idx == 0:
                p_label(ax, let, x=-0.26, y=1.18, size=14.5)
                ax.text(-0.15, 1.19, f"{coh_lab} · composition (6-type % & L1 vs Real B)",
                        transform=ax.transAxes, fontsize=10.8, fontweight="bold", color="#1A1A1A", ha="left", va="bottom")

    # ---- Band 4: l (pre-PCA iLISI) & m (Donor-level cell fractions) [0.450, 0.523] ----
    gs_r4 = GridSpec(1, 2, figure=fig, left=L, right=R, bottom=0.450, top=0.523, width_ratios=[0.42, 0.58], wspace=0.20)

    ax_il = fig.add_subplot(gs_r4[0, 0])
    srcs_il = ["Real B", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff", "bulk2scDiff_measured"]
    x_grp = np.array([0.0, 1.0])
    bw = 0.135
    for i, s in enumerate(srcs_il):
        offs = (i - (len(srcs_il) - 1) / 2.0) * bw
        vals, sds = [], []
        for coh in ["sepsis", "covid"]:
            row = ilisi_df[(ilisi_df["cohort"] == coh) & (ilisi_df["source"] == s)].iloc[0]
            vals.append(float(row["ilisi_mean_of_medians"]))
            sds.append(float(row["ilisi_sd_of_medians"]))
        ax_il.bar(x_grp + offs, vals, width=bw * 0.88, yerr=sds, capsize=2.5,
                  color=SRC_COL[s], edgecolor="black", lw=1.25, error_kw=dict(ecolor="black", elinewidth=1.2),
                  label=SRC_SHORT[s], hatch="///" if s == "bulk2scDiff_measured" else None)
        for bx, bv, sd in zip(x_grp + offs, vals, sds):
            ax_il.text(bx, bv + sd + 0.045, f"{bv:.2f}", ha="center", va="bottom",
                       fontsize=7.8, fontweight="bold", color="black", rotation=90)
    ax_il.axhline(1.0, color="#4D4D4D", ls="--", lw=1.3)
    ax_il.set_ylim(0, 2.52)
    ax_il.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0])
    ax_il.set_xticks(x_grp)
    ax_il.set_xticklabels(["Sepsis (Ye 2026)", "COVID-19 (ESKD)"], fontsize=10.0, fontweight="bold")
    ax_il.set_ylabel("Pre-PCA iLISI vs Real A ↑")
    p_title(ax_il, "iLISI · pre-integration 30D PCA (dashed = 1.0)", size=10.8, pad=6)
    p_label(ax_il, "l", x=-0.14, y=1.06, size=14.5)
    ax_il.legend(loc="upper right", ncol=3, fontsize=7.6, handlelength=1.2, columnspacing=0.7, labelspacing=0.18)

    gs_m = GridSpecFromSubplotSpec(1, 3, subplot_spec=gs_r4[0, 1], wspace=0.30)
    rng = np.random.default_rng(20261207)
    groups_m = [("sepsis", "control", "Sep\nCtl"), ("sepsis", "case", "Sep\nCase"),
                ("covid", "control", "COV\nCtl"), ("covid", "case", "COV\nCase")]
    ylims_m = {"T cell": (0, 114), "B cell": (0, 64), "Monocyte": (0, 76)}
    for m_i, ct in enumerate(["T cell", "B cell", "Monocyte"]):
        ax = fig.add_subplot(gs_m[0, m_i])
        ax.axvline(1.5, color="#CCCCCC", ls="--", lw=1.1, zorder=0)
        ymax_d = ylims_m[ct][1]
        for gi, (coh, cond, _) in enumerate(groups_m):
            sub_u = units_df[(units_df["cohort"] == coh) & (units_df["condition"] == cond)]
            sub_b = boot_df[(boot_df["cohort"] == coh) & (boot_df["condition"] == cond) & (boot_df["cell_type"] == ct)].set_index("source")
            for si, src in enumerate(SOURCES_5B):
                xpos = gi + (si - 2.0) * 0.165
                vals = sub_u.loc[sub_u["source"] == src, ct].to_numpy(float)
                jit = rng.uniform(-0.035, 0.035, size=len(vals))
                ax.scatter(xpos + jit, vals, s=7.5, color=SRC_COL[src], alpha=0.48, lw=0, rasterized=True)
                mu, sd = float(np.mean(vals)), float(np.std(vals, ddof=1))
                ax.errorbar(xpos, mu, yerr=sd, fmt="o", ms=2.8, color="black", ecolor="black",
                            elinewidth=1.1, capsize=1.6, zorder=5)
                if src != "Real B" and src in sub_b.index:
                    star = str(sub_b.loc[src, "stars_48"])
                    if star != "ns":
                        ax.text(xpos, ymax_d * 0.91, star, ha="center", va="bottom", fontsize=6.6,
                                fontweight="bold", color=SRC_COL[src], rotation=90)
        ax.set_xlim(-0.55, 3.55)
        ax.set_ylim(ylims_m[ct])
        ax.set_xticks(np.arange(4))
        ax.set_xticklabels([g[2] for g in groups_m], fontsize=8.4)
        ax.set_ylabel(f"{CT6_SHORT[ct]} (%)", fontsize=9.4)
        ax.set_title(CT6_SHORT[ct], fontsize=9.8, fontweight="bold", color="#272727", pad=3)
        if m_i == 0:
            p_label(ax, "m", x=-0.34, y=1.12, size=14.5)
            ax.text(-0.16, 1.13, "Donor-level fractions (%, T / B / Mono; bootstrap vs Real B; all 6 types in Supp Fig 2)",
                    transform=ax.transAxes, fontsize=10.2, fontweight="bold", color="#1A1A1A", ha="left", va="bottom")

    # ---- Band 5: n, o Published cell-type disease signals [0.308, 0.406] ----
    gs_r5 = GridSpec(1, 2, figure=fig, left=0.155, right=R, bottom=0.308, top=0.406, wspace=0.52)
    offsets_p = np.linspace(-0.28, 0.28, len(SOURCES_5B))
    for c_idx, (coh, title_c, xlim, let) in enumerate([
        ("sepsis", "Sepsis · signals reported by Ye et al. 2026", (-5.4, 5.6), "n"),
        ("covid", "COVID-19 · signals reported by Stephenson et al. 2025", (-2.6, 5.2), "o"),
    ]):
        ax = fig.add_subplot(gs_r5[0, c_idx])
        sub = prog_df[prog_df["cohort"] == coh].copy()
        progs = sub[["cell_type", "program_label", "published_direction"]].drop_duplicates().reset_index(drop=True)
        n_rows = len(progs)
        for ri, pr in progs.iterrows():
            y_base = n_rows - 1 - ri
            if pr["published_direction"] == "up":
                ax.axhspan(y_base - 0.42, y_base + 0.42, xmin=(0 - xlim[0]) / (xlim[1] - xlim[0]), xmax=1.0, color="#EEF2F7", zorder=0)
            else:
                ax.axhspan(y_base - 0.42, y_base + 0.42, xmin=0.0, xmax=(0 - xlim[0]) / (xlim[1] - xlim[0]), color="#EEF2F7", zorder=0)
            for si, src in enumerate(SOURCES_5B):
                row = sub[(sub["cell_type"] == pr["cell_type"]) & (sub["program_label"] == pr["program_label"]) & (sub["source"] == src)]
                if len(row) == 0 or not np.isfinite(row["mean_diff"].iloc[0]):
                    continue
                r0 = row.iloc[0]
                yy = y_base - offsets_p[si]
                diff, lo, hi = float(r0["mean_diff"]), float(r0["ci95_lo"]), float(r0["ci95_hi"])
                sig = bool(r0["sig_published_side"])
                col = SRC_COL[src]
                ax.plot([lo, hi], [yy, yy], color=col, lw=1.7, alpha=0.90, zorder=3)
                ax.scatter(diff, yy, s=42, marker=SRC_MK[src],
                           facecolor=col if sig else "white", edgecolor="black" if sig else col, lw=1.1, zorder=4)
        ax.axvline(0.0, color="#333333", ls="--", lw=1.3, zorder=1)
        ax.set_xlim(xlim)
        ax.set_ylim(-0.55, n_rows - 0.45)
        ax.set_yticks(np.arange(n_rows))
        ylabels = [f"[{r['cell_type'].replace(' cell', '').replace('Monocyte', 'Mono')}]  {r['program_label']}"
                   for _, r in progs.iloc[::-1].iterrows()]
        ax.set_yticklabels(ylabels, fontsize=8.8)
        ax.set_xlabel(r"$\log_2$ FC (case − control) with 95% Welch CI", fontsize=9.6, labelpad=3)
        ax.set_title(title_c, fontsize=10.8, fontweight="bold", loc="left", pad=18, color="#1A1A1A")
        p_label(ax, let, x=-0.42, y=1.06, size=14.5)
        cnts = sub.groupby("source")["sig_published_side"].sum().to_dict()
        summary_txt = "  |  ".join([f"{SRC_SHORT[s]}: {int(cnts.get(s, 0))}/{n_rows}" for s in SOURCES_5B])
        ax.text(0.0, 1.015, f"P<0.05 published side: {summary_txt}",
                transform=ax.transAxes, ha="left", va="bottom", fontsize=8.0, color="#4D4D4D")

    # ---- Program marker legend strip at y = 0.281 ----
    mk_h = [Line2D([], [], marker=SRC_MK[s], ls="-", color=SRC_COL[s], mfc=SRC_COL[s], mec="black", ms=6.2, lw=1.6, label=s)
            for s in SOURCES_5B] + [
        Line2D([], [], marker="o", ls="", color="#4D4D4D", mfc="#4D4D4D", mec="black", ms=6.0, label="Filled: P < 0.05 (published side)"),
        Line2D([], [], marker="o", ls="", color="#4D4D4D", mfc="white", mec="#4D4D4D", ms=6.0, label="Open: ns"),
        Patch(facecolor="#EEF2F7", edgecolor="#94A3B8", lw=0.8, label="Shaded: published direction"),
    ]
    fig.legend(handles=mk_h, loc="center", bbox_to_anchor=(0.52, 0.281), ncol=8, fontsize=8.8,
               handlelength=1.25, handletextpad=0.35, columnspacing=0.95)

    # ---- Band 6 & Band 7: p (Sepsis T) & q (COVID T) ----
    volc_bands = [(0.207, 0.256, "sepsis", "Sepsis", "p", 3),
                  (0.130, 0.179, "covid", "COVID-19", "q", 4)]
    for row_idx, (yb, yt, coh, coh_lab, let, supp_num) in enumerate(volc_bands):
        gs_v = GridSpec(1, 5, figure=fig, left=L, right=R, bottom=yb, top=yt, wspace=0.22)
        rt = pd.read_csv(DEG_DIR / f"deg_{coh}_Tcell_Real.csv.gz")
        top3 = list(rt.dropna(subset=["q"]).sort_values("q").head(3)["gene"].astype(str))
        f12 = set(FIXED12[(coh, "T cell")])
        for c_idx, src in enumerate(SOURCES_5):
            ax = fig.add_subplot(gs_v[0, c_idx])
            dt_raw = pd.read_csv(DEG_DIR / f"deg_{coh}_Tcell_{src}.csv.gz")
            draw_volcano_panel(ax, dt_raw, src, f12, top3, xlim=(-6.2, 6.2), ylim=(-0.4, 21.4), clip_y=20.0, label_size=6.8)
            ax.set_title(f"T · {src}", fontsize=9.8, fontweight="bold", color=SRC_COL[src], pad=4)
            if c_idx == 0:
                ax.set_ylabel(r"$-\log_{10} q$", fontsize=9.2)
                p_label(ax, let, x=-0.28, y=1.18, size=14.5)
                ax.text(-0.10, 1.19,
                        f"{coh_lab} · T-cell pseudobulk DEGs across five sources (all four lineages in Supp Fig {supp_num})",
                        transform=ax.transAxes, fontsize=10.4, fontweight="bold", color="#1A1A1A", ha="left", va="bottom")
            if row_idx == 1:
                ax.set_xlabel(r"$\log_2$ FC (case − control)", fontsize=9.0, labelpad=3)

    # ---- Band 8: r, s, t (Unpaired logFC r, Recall, AUROC) [0.036, 0.098] ----
    gs_r8 = GridSpec(1, 3, figure=fig, left=L, right=R, bottom=0.036, top=0.098, wspace=0.23)
    deg_gen = deg_df[deg_df["source"].isin(GEN_SOURCES_4)].copy()
    groups_d = [(c, ct) for c in ["sepsis", "covid"] for ct in CT4_ORDER]
    x_d = np.arange(len(groups_d))
    x_labs_d = [ct.replace(" cell", "").replace("Monocyte", "Mono") for _, ct in groups_d]
    bw_d = 0.19

    metric_specs = [
        ("r", "Unpaired logFC r ↑", (-0.36, 0.96), None, "r"),
        ("recall_same_sign", "Direction-matched DEG recall ↑", (0.0, 0.96), None, "s"),
        ("AUROC", "Real-DEG ranking AUROC ↑", (0.45, 1.18), 0.5, "t"),
    ]
    for pi, (col, ttl, ylim, ref_y, let) in enumerate(metric_specs):
        ax = fig.add_subplot(gs_r8[0, pi])
        ax.axvline(3.5, color="#BDBDBD", ls="--", lw=1.2, zorder=0)
        if ref_y is not None:
            ax.axhline(ref_y, color="#666666", ls=":", lw=1.2, zorder=1)
        if col == "r":
            ax.axhline(0.0, color="black", lw=1.1, zorder=1)
        rh_map = {}
        if col == "AUROC":
            for gi, (coh, ct) in enumerate(groups_d):
                rh = float(deg_gen[(deg_gen["cohort"] == coh) & (deg_gen["celltype"] == ct)]["real_splithalf_AUROC"].iloc[0])
                rh_map[(coh, ct)] = rh
                ax.plot([gi - 0.40, gi + 0.40], [rh, rh], color="black", lw=2.0, ls="--", zorder=5)

        for si, src in enumerate(GEN_SOURCES_4):
            offs = (si - 1.5) * bw_d
            vals = []
            for coh, ct in groups_d:
                row = deg_gen[(deg_gen["cohort"] == coh) & (deg_gen["celltype"] == ct) & (deg_gen["source"] == src)]
                vals.append(float(row[col].iloc[0]) if len(row) else np.nan)
            ax.bar(x_d + offs, [v if np.isfinite(v) else 0.0 for v in vals], width=bw_d * 0.88,
                   color=SRC_COL[src], edgecolor="black", lw=1.1, label=src)
            for gi, (xi, v) in enumerate(zip(x_d + offs, vals)):
                if np.isfinite(v):
                    if col == "AUROC":
                        rh = rh_map[groups_d[gi]]
                        # Never cross the dashed split-half line! Place cleanly inside bottom of tall bar or above max(v, rh)
                        if v >= 0.66:
                            ax.text(xi, 0.475, f"{v:.2f}", ha="center", va="bottom",
                                    fontsize=6.6, fontweight="bold", rotation=90, color="white", zorder=6)
                        else:
                            ax.text(xi, v + 0.018, f"{v:.2f}", ha="center", va="bottom",
                                    fontsize=6.6, fontweight="bold", rotation=90, color="black", zorder=6)
                    else:
                        va = "bottom" if v >= 0 else "top"
                        dy = 0.018 * (ylim[1] - ylim[0]) * (1 if v >= 0 else -1)
                        ax.text(xi, v + dy, f"{v:.2f}", ha="center", va=va,
                                fontsize=6.6, fontweight="bold", rotation=90, color="black")
                else:
                    ax.text(xi, ylim[0] + 0.04 * (ylim[1] - ylim[0]), "×", ha="center", va="bottom",
                            fontsize=8.2, fontweight="bold", color=SRC_COL[src])
        if col == "AUROC":
            ax.legend(handles=[Line2D([], [], color="black", ls="--", lw=2.0, label="Real split-half"),
                               Line2D([], [], marker="x", ls="", color=SRC_COL["scSemiProfiler"], ms=6.0, mew=1.6, label="× infeasible")],
                      loc="lower right", bbox_to_anchor=(1.0, 1.01), ncol=2, fontsize=7.8,
                      handlelength=1.3, columnspacing=0.9, borderpad=0.1)
        ax.set_ylim(ylim)
        ax.set_xticks(x_d)
        ax.set_xticklabels(x_labs_d, fontsize=8.8, fontweight="bold")
        ax.text(1.5, -0.19, "Sepsis", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=9.4, fontweight="bold")
        ax.text(5.5, -0.19, "COVID-19", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=9.4, fontweight="bold")
        p_title(ax, ttl, size=10.8, pad=7)
        p_label(ax, let, x=-0.12, y=1.08, size=14.5)

    fig.text(L, 0.007,
             "All four generators evaluated under unified Real-A 30-NN Harmony transfer labels. Panel m bootstrap: 49,999 patient-block resamples vs Real B (within-cohort BH q across 48 tests: * q<0.05, ** q<0.01, *** q<0.001). Panels p-t: ~60k eval subsets on common CPM panel (scSemiProfiler Sepsis B cell n=12/1 infeasible, marked ×).",
             fontsize=8.4, color="#4D4D4D")
    return finalize_figure(fig, Path(out_dir) / "Figure5_BulkOnly_Composition_and_Disease_Programs_5way", formats=formats)


# ===========================================================================
# FIGURE 6 (UNIFIED 5-WAY MAIN MANUSCRIPT FIGURE — STRICT fig4papers STYLE)
# ===========================================================================
def build_figure6(out_dir=DEFAULT_OUT_DIR, formats=("png", "pdf", "svg")):
    apply_publication_style(FigureStyle(font_size=10.6, axes_linewidth=2.0))
    fig = plt.figure(figsize=(17.6, 21.8))

    gs_main = GridSpec(
        4, 2, figure=fig,
        height_ratios=[1.38, 1.02, 1.12, 1.50],
        wspace=0.35, hspace=0.36,
        top=0.922, bottom=0.058, left=0.115, right=0.975,
    )

    shares_df = pd.read_csv(TAB_DIR / "fig6_rare_parent_shares_5way.csv")
    prof_df = pd.read_csv(TAB_DIR / "fig6_interpatient_similarity_5way.csv")
    summ_df = pd.read_csv(TAB_DIR / "fig6_similarity_summary_5way.csv")
    rng = np.random.default_rng(20261207)

    fig.text(0.03, 0.978, "Figure 6. Assigned rare populations and molecular profiles across five-way bulk-only benchmarks",
             fontsize=15.0, fontweight="bold", ha="left", va="top", color="black")

    leg_top = [Patch(facecolor=SRC_COL[s], edgecolor="black", lw=1.1, label=s) for s in SOURCES_5] + [
        Line2D([], [], marker="o", ls="", color="#4D4D4D", mec="black", ms=6.2, label="Left-edge dot (a,b) = true zero"),
        Line2D([], [], color="#4D4D4D", ls="--", lw=1.5, label="Cross-state Real median (e,f)"),
    ]
    fig.legend(handles=leg_top, loc="upper center", bbox_to_anchor=(0.53, 0.955),
               ncol=7, fontsize=9.6, handlelength=1.25, handletextpad=0.4, columnspacing=1.0)

    # ---- Row 0: a, b Pooled case abundance (5-way, crisp edges) ----
    bar_h = 0.158
    x_min = 1e-4
    for c_idx, (coh, order_list, title_c, let) in enumerate([
        ("sepsis", SEPSIS_RARE_ORDER, "Sepsis · 14 prespecified rare states", "a"),
        ("covid", COVID_RARE_ORDER, "COVID-19 · 13 prespecified rare states", "b"),
    ]):
        ax = fig.add_subplot(gs_main[0, c_idx])
        sub = shares_df[shares_df["cohort"] == coh]
        n_st = len(order_list)
        focal_map = {k: col for k, _, col in FOCAL4[coh]}
        for ri, (sub_key, _) in enumerate(order_list):
            y_base = n_st - 1 - ri
            if ri % 2 == 1:
                ax.axhspan(y_base - 0.46, y_base + 0.46, color="#F5F7FA", zorder=0)
            for si, src in enumerate(SOURCES_5B):
                yy = y_base + (2.0 - si) * bar_h
                row = sub[(sub["subset"] == sub_key) & (sub["source"] == src)]
                pct = float(row["percent_parent"].iloc[0]) if len(row) else 0.0
                col = SRC_COL[src]
                if pct > 0:
                    ax.barh(yy, max(pct, x_min) - x_min, left=x_min, height=bar_h * 0.85,
                            color=col, edgecolor="black", lw=0.55, alpha=0.95, zorder=3)
                else:
                    ax.scatter(x_min * 1.22, yy, s=24, marker="o", facecolor=col, edgecolor="black", lw=0.5, zorder=5)
            if sub_key in focal_map:
                ax.scatter(-0.018, y_base, s=44, marker="s", facecolor=focal_map[sub_key], edgecolor="black", lw=0.7,
                           transform=ax.get_yaxis_transform(), clip_on=False, zorder=6)
        ax.set_xscale("log")
        ax.set_xlim(x_min, 120)
        ax.set_xticks([1e-3, 1e-2, 1e-1, 1, 10, 100])
        ax.set_xticklabels([r"$10^{-3}$", r"$10^{-2}$", r"$10^{-1}$", "1", "10", "100"])
        ax.set_ylim(-0.6, n_st - 0.4)
        ax.set_yticks(np.arange(n_st))
        ax.set_yticklabels([d for _, d in order_list[::-1]], fontsize=9.6, fontweight="bold")
        ax.tick_params(axis="y", pad=12)
        ax.set_xlabel("Cases: % of parent lineage (log; all case cells for HSC/HSPC)", fontsize=9.6)
        ax.grid(axis="x", color="#E2E2E2", lw=0.8, zorder=0)
        ax.set_title(title_c, fontsize=11.6, fontweight="bold", loc="left", pad=20, color="#1A1A1A")
        p_label(ax, let, x=-0.22, y=1.06, size=15)
        pops = [f"{SRC_SHORT[s]}: {int((sub[sub['source'] == s]['n_target'] > 0).sum())}/{n_st}" for s in SOURCES_5B]
        ax.text(0.0, 1.014, "Populated (>0 cells): " + "  |  ".join(pops),
                transform=ax.transAxes, ha="left", va="bottom", fontsize=8.3, color="#4D4D4D")

    # ---- Row 1: c, d Rare-state UMAP localization (Real A vs PBISC 60k) ----
    for c_idx, (coh, coh_lab, let) in enumerate([("sepsis", "Sepsis", "c"), ("covid", "COVID-19", "d")]):
        gs_u = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_main[1, c_idx], width_ratios=[1.15, 0.85], wspace=0.05)
        ax_u = fig.add_subplot(gs_u[0, 0])
        ax_k = fig.add_subplot(gs_u[0, 1])
        ax_k.set_axis_off()

        df_u = load_umap(coh, "PBISC")
        bg = df_u.sample(min(50000, len(df_u)), random_state=3)
        ax_u.scatter(bg["umap1"], bg["umap2"], c="#E4E4E4", s=0.75, lw=0, rasterized=True)
        key_rows = []
        for st_key, st_disp, col in FOCAL4[coh]:
            r_sub = df_u[(df_u["source"] == "Real A") & (df_u["fine"].astype(str) == st_key)]
            g_sub = df_u[(df_u["source"] != "Real A") & (df_u["fine"].astype(str) == st_key)]
            if len(r_sub):
                ax_u.scatter(r_sub["umap1"], r_sub["umap2"], s=8.0, color=col, alpha=0.75, lw=0, rasterized=True, zorder=3)
            if len(g_sub):
                ax_u.scatter(g_sub["umap1"], g_sub["umap2"], s=25, marker="^", facecolor=col, edgecolor="black", lw=0.55, zorder=5)
            key_rows.append((st_disp, col, len(r_sub), len(g_sub)))
        clean_umap_ax(ax_u, df_u, show_labels=True)
        p_title(ax_u, f"{coh_lab} · rare-state location (Real A vs PBISC 60k)", size=11.4, pad=7)
        p_label(ax_u, let, x=-0.18, y=1.05, size=15)

        ax_k.set_xlim(0, 1); ax_k.set_ylim(0, 1)
        for ki, (st_disp, col, nr, ng) in enumerate(key_rows):
            yy = 0.84 - ki * 0.18
            ax_k.scatter(0.08, yy, s=70, facecolor=col, edgecolor="black", lw=0.7, marker="o", zorder=4)
            ax_k.text(0.17, yy + 0.025, st_disp, ha="left", va="center", fontsize=10.0, fontweight="bold", color="#1A1A1A")
            ax_k.text(0.17, yy - 0.045, f"{nr:,} / {ng:,} cells", ha="left", va="center", fontsize=9.0, color="#4D4D4D")
        ax_k.text(0.08, 0.14, "Real A ●  /  PBISC ▲", fontsize=9.5, fontweight="bold", color="#1A1A1A")
        ax_k.text(0.08, 0.03, "Published 60k PBISC subset\nAll 4 generators in Supp Fig 5", fontsize=8.4, color="#4D4D4D")

    # ---- Row 2: e, f Inter-patient similarity — medians cleanly ABOVE all sample dots! ----
    for c_idx, (coh, coh_lab, let) in enumerate([("sepsis", "Sepsis", "e"), ("covid", "COVID-19", "f")]):
        ax = fig.add_subplot(gs_main[2, c_idx])
        f4 = FOCAL4[coh]
        sub_p = prof_df[prof_df["cohort"] == coh]
        sub_s = summ_df[summ_df["cohort"] == coh]
        bw = 0.165
        for gi, (st_key, _, _) in enumerate(f4):
            cb_val = float(sub_s[sub_s["subset"] == st_key]["cross_state_real_median_r"].iloc[0])
            ax.plot([gi - 0.43, gi + 0.43], [cb_val, cb_val], color="#4D4D4D", ls="--", lw=1.35, zorder=1)
            for si, src in enumerate(SOURCES_5):
                xpos = gi + (si - 2.0) * bw
                row_s = sub_s[(sub_s["subset"] == st_key) & (sub_s["source"] == src)].iloc[0]
                n_p = int(row_s["n_profiles"])
                med = float(row_s["median_r"])
                q25, q75 = float(row_s["q25_r"]), float(row_s["q75_r"])
                col = SRC_COL[src]
                if n_p > 0 and np.isfinite(med):
                    ax.bar(xpos, med, width=bw * 0.88, color=col, edgecolor="black", lw=1.2, alpha=0.92, zorder=2)
                    pts = sub_p[(sub_p["subset"] == st_key) & (sub_p["source"] == src)]["median_interpatient_r"].to_numpy(float)
                    jit = rng.uniform(-bw * 0.22, bw * 0.22, size=len(pts))
                    ax.scatter(xpos + jit, pts, s=11, facecolor="white", edgecolor="#222222", lw=0.5, alpha=0.80, zorder=4, rasterized=True)
                    ax.plot([xpos, xpos], [q25, q75], color="black", lw=2.0, zorder=5)
                    # Place median label cleanly ABOVE max(sample dots, q75, med) — ZERO dot overlap!
                    top_y = max(float(np.nanmax(pts)) if len(pts) else med, q75, med)
                    ax.text(xpos, top_y + 0.035, f"{med:.2f}", ha="center", va="bottom",
                            fontsize=7.6, fontweight="bold", color="black", rotation=90, zorder=6)
                else:
                    ax.text(xpos, 0.03, "0", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=col)
                ax.text(xpos, -0.60, f"{n_p}", ha="center", va="top", fontsize=7.8, fontweight="bold", color=col)
        ax.axhline(0.0, color="black", lw=1.1, zorder=1)
        ax.set_xlim(-0.55, 3.55)
        ax.set_ylim(-0.54, 1.18)
        ax.set_yticks([-0.5, 0.0, 0.5, 1.0])
        ax.set_xticks(np.arange(4))
        ax.set_xticklabels([d for _, d, _ in f4], fontsize=10.0, fontweight="bold")
        ax.tick_params(axis="x", pad=18)
        ax.set_ylabel("Median Pearson r vs other-patient Real ↑", fontsize=9.8)
        p_title(ax, f"{coh_lab} · rare-state similarity to Real (2,000 HVGs)", size=11.4, pad=7)
        p_label(ax, let, x=-0.16, y=1.06, size=15)

    # ---- Row 3: g, h Canonical rare-state marker heatmaps (all 5 sources) ----
    im_hm = None
    for c_idx, (coh, coh_lab, let) in enumerate([("sepsis", "Sepsis", "g"), ("covid", "COVID-19", "h")]):
        ax = fig.add_subplot(gs_main[3, c_idx])
        npz = np.load(TAB_DIR / f"fig6_marker_heatmap_5way_{coh}.npz", allow_pickle=True)
        genes = list(npz["genes"])
        Z = npz["z"]
        srcs = npz["source"].astype(str)
        subs = npz["subset"].astype(str)
        mrs = npz["median_r"].astype(float)
        f4 = FOCAL4[coh]
        st_col_map = {k: col for k, _, col in f4}

        order_ix, state_bounds = [], []
        for st_key, _, _ in f4:
            for s in SOURCES_5:
                ix = np.flatnonzero((subs == st_key) & (srcs == s))
                if len(ix) > 1:
                    ix = ix[np.argsort(-np.nan_to_num(mrs[ix], nan=-99))]
                order_ix.extend(ix.tolist())
            state_bounds.append(len(order_ix))
        order_ix = np.array(order_ix, dtype=int)
        Z_ord = Z[order_ix].T
        srcs_ord = srcs[order_ix]
        subs_ord = subs[order_ix]

        im_hm = ax.imshow(np.clip(Z_ord, -2.5, 2.5), cmap=CMAP_DIV, vmin=-2.5, vmax=2.5,
                          aspect="auto", interpolation="nearest", rasterized=True)
        for b in state_bounds[:-1]:
            ax.axvline(b - 0.5, color="black", lw=1.4)
        ax.set_yticks(np.arange(len(genes)))
        ax.set_yticklabels(genes, fontsize=8.8, style="italic", fontweight="bold")
        ax.set_xticks([])
        ax.set_xlabel(f"Eligible sample × rare-state profiles (n = {len(order_ix)})", fontsize=9.8)
        for sp in ax.spines.values():
            sp.set_visible(True); sp.set_linewidth(1.3); sp.set_edgecolor("black")

        pos = ax.get_position()
        st_h = 0.0085
        ax_src = fig.add_axes([pos.x0, pos.y1 + 0.002, pos.width, st_h])
        ax_st = fig.add_axes([pos.x0, pos.y1 + 0.002 + st_h + 0.0015, pos.width, st_h])
        ax_src.imshow(np.array([hex_rgb(SRC_COL[s]) for s in srcs_ord])[None, :, :], aspect="auto", interpolation="nearest", rasterized=True)
        ax_st.imshow(np.array([hex_rgb(st_col_map[s]) for s in subs_ord])[None, :, :], aspect="auto", interpolation="nearest", rasterized=True)
        for a_ in (ax_src, ax_st):
            a_.set_xticks([]); a_.set_yticks([])
            for sp in a_.spines.values():
                sp.set_visible(True); sp.set_linewidth(0.7); sp.set_edgecolor("black")
        ax_st.text(-0.012, 0.5, "State", transform=ax_st.transAxes, fontsize=8.0, fontweight="bold", ha="right", va="center", color="#272727")
        ax_src.text(-0.012, 0.5, "Source", transform=ax_src.transAxes, fontsize=8.0, fontweight="bold", ha="right", va="center", color="#272727")
        fig.text(pos.x0, pos.y1 + 0.002 + 2 * st_h + 0.008,
                 f"{coh_lab} · rare-state markers ({len(genes)} genes, Real-A+B balanced-state z)",
                 fontsize=11.4, fontweight="bold", color="#1A1A1A", ha="left", va="bottom")
        fig.text(pos.x0 - 0.056, pos.y1 + 0.002 + 2 * st_h + 0.008, let,
                 fontsize=15, fontweight="bold", color="black", ha="left", va="bottom")

    cax = fig.add_axes([0.115, 0.024, 0.16, 0.009])
    cb = fig.colorbar(im_hm, cax=cax, orientation="horizontal")
    cb.set_ticks([-2.5, 0, 2.5])
    cb.outline.set_linewidth(1.2)
    cb.ax.tick_params(labelsize=8.8, length=3.0, width=1.2)
    fig.text(0.29, 0.0285, "Real-A+B balanced-state z (clipped ±2.5)", fontsize=9.2, fontweight="bold", va="center", color="#1A1A1A")
    fig.patches.append(Rectangle((0.62, 0.024), 0.014, 0.009, facecolor="#D9D9D9", edgecolor="black", lw=0.8, transform=fig.transFigure))
    fig.text(0.642, 0.0285, "Grey: unmeasured gene (TRAC in Sepsis, IL3RA in COVID-19)", fontsize=9.2, va="center", color="#1A1A1A")
    fig.text(0.115, 0.004,
             "a, b: Real B vs full generated cases (dots = 0 cells); c, d: Real A vs PBISC 60k; e-h: Real A+B vs all four generators (open circles = sample profiles, bars = median, black bars = IQR, numbers below x-axis = eligible profile count).",
             fontsize=8.4, color="#4D4D4D")
    return finalize_figure(fig, Path(out_dir) / "Figure6_Assigned_Rare_Populations_and_Molecular_Profiles_5way", formats=formats)


# ===========================================================================
# SUPP FIG 1: All 4 Generators Post-Harmony UMAP Gallery + Post-Harmony iLISI
# ===========================================================================
def build_supp1(out_dir=DEFAULT_OUT_DIR, formats=("png", "pdf", "svg")):
    apply_publication_style(FigureStyle(font_size=10.8, axes_linewidth=2.0))
    il_df = pd.read_csv(TAB_DIR / "fig5_post_harmony_ilisi_5way.csv")
    il_map = il_df.set_index(["cohort", "source"])

    fig = plt.figure(figsize=(16.6, 20.6))
    gs_u = GridSpec(4, 4, figure=fig, left=0.06, right=0.98, top=0.920, bottom=0.262, wspace=0.14, hspace=0.32)

    for c_idx, (coh, coh_lab) in enumerate([("sepsis", "Sepsis"), ("covid", "COVID-19")]):
        r_src, r_ct = c_idx * 2, c_idx * 2 + 1
        for m_idx, meth in enumerate(GEN_SOURCES_4):
            df = load_umap(coh, meth)
            parts = [g.sample(min(25000, len(g)), random_state=42) for _, g in df.groupby("source")]
            sub = pd.concat(parts, ignore_index=True).sample(frac=1.0, random_state=7)

            row_il = il_map.loc[(coh, meth)]
            post_v = float(row_il["ilisi_post_mean_of_medians"])
            pre_v = float(row_il["ilisi_pre_mean_of_medians"])

            ax = fig.add_subplot(gs_u[r_src, m_idx])
            cols = np.where(sub["source"] == "Real A", "#BDBDBD", SRC_COL[meth])
            ax.scatter(sub["umap1"], sub["umap2"], c=cols, s=0.72, alpha=0.48, lw=0, rasterized=True)
            clean_umap_ax(ax, df, show_labels=(m_idx == 0))
            ax.set_title(f"{coh_lab} · Real A vs {meth}", fontsize=10.8, fontweight="bold", color=SRC_COL[meth], pad=16)
            ax.text(0.50, 1.008, f"Post-Harmony iLISI = {post_v:.2f}  (pre-PCA: {pre_v:.2f})",
                    transform=ax.transAxes, ha="center", va="bottom",
                    fontsize=8.6, fontweight="bold", color="#272727")
            p_label(ax, chr(ord("a") + c_idx * 8 + m_idx), x=-0.05, y=1.055, size=13.5)
            if m_idx == 0:
                ax.text(-0.16, 0.5, f"{coh_lab}\nBy source", transform=ax.transAxes, rotation=90,
                        ha="center", va="center", fontsize=11.0, fontweight="bold", color="black")

            ax2 = fig.add_subplot(gs_u[r_ct, m_idx])
            ct_cols = sub["six_type"].astype(str).map(CT6_COL).fillna("#9A9A9A").to_numpy()
            ax2.scatter(sub["umap1"], sub["umap2"], c=ct_cols, s=0.72, alpha=0.58, lw=0, rasterized=True)
            clean_umap_ax(ax2, df, show_labels=(m_idx == 0))
            ax2.set_title(f"{coh_lab} · {meth} (six types)", fontsize=10.2, fontweight="bold", color="#333333", pad=5)
            p_label(ax2, chr(ord("a") + c_idx * 8 + 4 + m_idx), x=-0.05, y=1.02, size=13.5)
            if m_idx == 0:
                ax2.text(-0.16, 0.5, f"{coh_lab}\nSix types", transform=ax2.transAxes, rotation=90,
                         ha="center", va="center", fontsize=11.0, fontweight="bold", color="black")

    # ---- Bottom quantitative summary band (q, r): Pre-PCA vs Post-Harmony 30D PCA iLISI ----
    gs_il = GridSpec(1, 2, figure=fig, left=0.065, right=0.98, top=0.182, bottom=0.056, wspace=0.16)
    src_il_order = [
        ("Real B", "Real B", PALETTE["gray_2"], None),
        ("PBISC", "PBISC", SRC_COL["PBISC"], None),
        ("scSemiProfiler", "scSemi-\nProfiler", SRC_COL["scSemiProfiler"], None),
        ("Bulk2SC", "Bulk2SC", SRC_COL["Bulk2SC"], None),
        ("bulk2scDiff", "bulk2scDiff\n(cal)", SRC_COL["bulk2scDiff"], None),
        ("bulk2scDiff_measured", "bulk2scDiff\n(meas)", SRC_COL["bulk2scDiff_measured"], "///"),
    ]
    x_il = np.arange(len(src_il_order))
    bw = 0.36
    for c_idx, (coh, coh_lab, let) in enumerate([
        ("sepsis", "Sepsis (Ye 2026)", "q"),
        ("covid", "COVID-19 (Imperial ESKD)", "r"),
    ]):
        ax = fig.add_subplot(gs_il[0, c_idx])
        ax.axhline(1.0, color="#4D4D4D", ls="--", lw=1.3, zorder=1)
        for si, (skey, slab, col, hatch) in enumerate(src_il_order):
            r = il_map.loc[(coh, skey)]
            v_pre = float(r["ilisi_pre_mean_of_medians"])
            sd_pre = float(r["ilisi_pre_sd_of_medians"])
            v_post = float(r["ilisi_post_mean_of_medians"])
            sd_post = float(r["ilisi_post_sd_of_medians"])

            ax.bar(si - bw / 2, v_pre, width=bw, color=PALETTE["neutral"], edgecolor="black", lw=1.2,
                   hatch=hatch, yerr=sd_pre, error_kw=dict(ecolor="black", elinewidth=1.0, capsize=2.0), zorder=3)
            ax.bar(si + bw / 2, v_post, width=bw, color=col, edgecolor="black", lw=1.35,
                   hatch=hatch, yerr=sd_post, error_kw=dict(ecolor="black", elinewidth=1.1, capsize=2.2), zorder=3)

            ax.text(si - bw / 2, v_pre + sd_pre + 0.035, f"{v_pre:.2f}",
                    ha="center", va="bottom", fontsize=8.1, color="#4D4D4D", fontweight="bold")
            ax.text(si + bw / 2, v_post + sd_post + 0.035, f"{v_post:.2f}",
                    ha="center", va="bottom", fontsize=8.6, color="black", fontweight="bold")

        ax.set_xlim(-0.62, len(src_il_order) - 0.38)
        ax.set_ylim(0.0, 2.24)
        ax.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0])
        ax.set_xticks(x_il)
        ax.set_xticklabels([s[1] for s in src_il_order], fontsize=9.2, fontweight="bold")
        if c_idx == 0:
            ax.set_ylabel("30D PCA iLISI vs Real A ↑", fontsize=10.4, fontweight="bold")
        p_title(ax, f"{coh_lab} · Pre-PCA vs Post-Harmony 30D PCA iLISI (dashed = 1.0)", size=10.8, pad=6)
        p_label(ax, let, x=-0.08, y=1.05, size=14.0)
        bar_leg = [
            Patch(facecolor=PALETTE["neutral"], edgecolor="black", lw=1.1, label="Pre-PCA (before Harmony)"),
            Patch(facecolor=PALETTE["blue_main"], edgecolor="black", lw=1.2, label="Post-Harmony (after Harmony, 20 iter; colored by source)"),
        ]
        ax.legend(handles=bar_leg, loc="upper right", ncol=1, fontsize=8.4, handlelength=1.4, labelspacing=0.25)

    src_h = [Line2D([], [], marker="o", ls="", mfc="#BDBDBD", mec="black", mew=0.6, ms=7.5, label="Real A")] + [
        Line2D([], [], marker="o", ls="", mfc=SRC_COL[m], mec="black", mew=0.6, ms=7.5, label=m) for m in GEN_SOURCES_4
    ]
    fig.legend(handles=src_h, loc="upper center", bbox_to_anchor=(0.52, 0.957), ncol=5, fontsize=10.8, handletextpad=0.35)
    ct_h = [Patch(facecolor=CT6_COL[ct], edgecolor="black", lw=0.8, label=f"{ct} ({CT6_SHORT[ct]})") for ct in CT6_ORDER]
    fig.legend(handles=ct_h, loc="center", bbox_to_anchor=(0.52, 0.228), ncol=6, fontsize=10.2, handlelength=1.25)
    fig.text(0.04, 0.986,
             "Supplementary Figure 1. Post-Harmony display UMAPs and post-Harmony 30D PCA iLISI across all generators vs Real A",
             fontsize=13.8, fontweight="bold", ha="left", va="top", color="black")
    fig.text(0.065, 0.005,
             "a–p: pairwise post-Harmony 30D PCA UMAPs (2,000 Real-A HVGs, 30 PCs, Harmony max_iter = 20; ≤25,000 cells/source shown); subtitles report 30D post-Harmony and pre-PCA iLISI vs Real A.\n"
             "q, r: full 30D PCA iLISI (perplexity 30, k = 90, 10,000 queries × 3 seeds; mean of seed medians ± s.d.) across Real B, all four generators, and bulk2scDiff (meas) sensitivity.",
             fontsize=8.4, color="#4D4D4D", linespacing=1.35)
    return finalize_figure(fig, Path(out_dir) / "SuppFig1_PostHarmony_UMAPs_All4Generators_5way", formats=formats)


# ===========================================================================
# SUPP FIG 2: All 6 Broad Donor Fractions + 12-Gene Disease Heatmaps
# ===========================================================================
def build_supp2(out_dir=DEFAULT_OUT_DIR, formats=("png", "pdf", "svg")):
    apply_publication_style(FigureStyle(font_size=10.6, axes_linewidth=2.0))
    units = pd.read_csv(TAB_DIR / "fig5_composition_5way_units.csv")
    boot = pd.read_csv(TAB_DIR / "fig5_composition_5way_bootstrap.csv")
    rng = np.random.default_rng(20261207)

    fig = plt.figure(figsize=(18.4, 20.6))
    gs_outer = GridSpec(2, 1, figure=fig, height_ratios=[0.98, 1.12], hspace=0.22,
                        top=0.920, bottom=0.045, left=0.06, right=0.935)

    gs_top = GridSpecFromSubplotSpec(2, 3, subplot_spec=gs_outer[0], wspace=0.24, hspace=0.40)
    groups = [("sepsis", "control", "Sepsis\nCtl"), ("sepsis", "case", "Sepsis\nCase"),
              ("covid", "control", "COVID\nCtl"), ("covid", "case", "COVID\nCase")]
    ylims = {"T cell": (0, 110), "B cell": (0, 64), "Monocyte": (0, 74), "NK cell": (0, 62), "DC": (0, 27), "Other": (0, 35)}

    for idx, ct in enumerate(CT6_ORDER):
        ax = fig.add_subplot(gs_top[idx // 3, idx % 3])
        ax.axvline(1.5, color="#BDBDBD", ls="--", lw=1.2, zorder=0)
        ymax_d = ylims[ct][1]
        for gi, (coh, cond, _) in enumerate(groups):
            sub_u = units[(units["cohort"] == coh) & (units["condition"] == cond)]
            sub_b = boot[(boot["cohort"] == coh) & (boot["condition"] == cond) & (boot["cell_type"] == ct)].set_index("source")
            for si, src in enumerate(SOURCES_5B):
                xpos = gi + (si - 2.0) * 0.16
                vals = sub_u.loc[sub_u["source"] == src, ct].to_numpy(float)
                jit = rng.uniform(-0.036, 0.036, size=len(vals))
                ax.scatter(xpos + jit, vals, s=11, color=SRC_COL[src], alpha=0.48, lw=0, rasterized=True)
                mu, sd = float(np.mean(vals)), float(np.std(vals, ddof=1))
                ax.errorbar(xpos, mu, yerr=sd, fmt="o", ms=3.4, color="black", ecolor="black", elinewidth=1.25, capsize=2.0, zorder=5)
                if src != "Real B" and src in sub_b.index:
                    star = str(sub_b.loc[src, "stars_48"])
                    if star != "ns":
                        ax.text(xpos, ymax_d * 0.92, star, ha="center", va="bottom", fontsize=7.6,
                                fontweight="bold", color=SRC_COL[src])
        ax.set_xlim(-0.55, 3.55)
        ax.set_ylim(ylims[ct])
        ax.set_xticks(np.arange(4))
        ax.set_xticklabels([g[2] for g in groups], fontsize=9.6, fontweight="bold")
        ax.set_ylabel(f"{CT6_SHORT[ct]} (%)")
        p_title(ax, f"{ct} (% of PBMCs)", size=11.4)
        p_label(ax, chr(ord("a") + idx), x=-0.15, y=1.06, size=14.5)

    gs_bot = GridSpecFromSubplotSpec(2, 4, subplot_spec=gs_outer[1], wspace=0.36, hspace=0.34)
    im_ref = None
    for r_idx, (coh, coh_lab) in enumerate([("sepsis", "Sepsis"), ("covid", "COVID-19")]):
        npz = np.load(TAB_DIR / f"fig5_supp15_12gene_heatmaps_{coh}.npz", allow_pickle=True)
        for c_idx, ct in enumerate(CT4_ORDER):
            ax = fig.add_subplot(gs_bot[r_idx, c_idx])
            genes = list(npz[f"{ct}__genes"])
            mats, src_tags, cond_tags, bounds = [], [], [], []
            cur = 0
            for src in SOURCES_5B:
                zm = npz[f"{ct}__{src}__z"]
                cd = npz[f"{ct}__{src}__cond"]
                if zm.shape[0] == 0:
                    continue
                mats.append(zm.T)
                src_tags.extend([src] * zm.shape[0])
                cond_tags.extend(list(cd))
                cur += zm.shape[0]
                bounds.append(cur)
            M = np.hstack(mats)
            im_ref = ax.imshow(np.clip(M, -2.5, 2.5), cmap=CMAP_DIV, vmin=-2.5, vmax=2.5,
                               aspect="auto", interpolation="nearest", rasterized=True)
            for b in bounds[:-1]:
                ax.axvline(b - 0.5, color="black", lw=1.2)
            ax.set_yticks(np.arange(len(genes)))
            ax.set_yticklabels(genes, fontsize=8.8, style="italic", fontweight="bold")
            ax.set_xticks([])
            for sp in ax.spines.values():
                sp.set_visible(True); sp.set_linewidth(1.3); sp.set_edgecolor("black")

            pos = ax.get_position()
            st_h = 0.0085
            ax_c = fig.add_axes([pos.x0, pos.y1 + 0.002, pos.width, st_h])
            ax_s = fig.add_axes([pos.x0, pos.y1 + 0.002 + st_h + 0.0015, pos.width, st_h])
            ax_c.imshow(np.array([hex_rgb("#D9D9D9" if c == "control" else "#272727") for c in cond_tags])[None, :, :], aspect="auto", interpolation="nearest", rasterized=True)
            ax_s.imshow(np.array([hex_rgb(SRC_COL[s]) for s in src_tags])[None, :, :], aspect="auto", interpolation="nearest", rasterized=True)
            for a_ in (ax_c, ax_s):
                a_.set_xticks([]); a_.set_yticks([])
                for sp in a_.spines.values():
                    sp.set_visible(True); sp.set_linewidth(0.7); sp.set_edgecolor("black")
            if c_idx == 0:
                ax_s.text(-0.02, 0.5, "Src", transform=ax_s.transAxes, fontsize=7.8, fontweight="bold", ha="right", va="center", color="#272727")
                ax_c.text(-0.02, 0.5, "Cond", transform=ax_c.transAxes, fontsize=7.8, fontweight="bold", ha="right", va="center", color="#272727")
            let_hm = chr(ord("g") + r_idx * 4 + c_idx)
            fig.text(pos.x0, pos.y1 + 0.002 + 2 * st_h + 0.006, f"{coh_lab} · {ct}",
                     fontsize=11.0, fontweight="bold", color="#1A1A1A", ha="left", va="bottom")
            fig.text(pos.x0 - 0.032, pos.y1 + 0.002 + 2 * st_h + 0.006, let_hm,
                     fontsize=14.5, fontweight="bold", color="black", ha="left", va="bottom")

    cax = fig.add_axes([0.950, 0.12, 0.012, 0.30])
    cb = fig.colorbar(im_ref, cax=cax)
    cb.set_ticks([-2.5, 0, 2.5])
    cb.outline.set_linewidth(1.3)
    cb.set_label("Real-B-standardized z (clipped ±2.5)", fontsize=10.0, fontweight="bold")

    leg_h = [Patch(facecolor=SRC_COL[s], edgecolor="black", lw=1.0, label=s) for s in SOURCES_5B] + [
        Patch(facecolor="#D9D9D9", edgecolor="black", lw=0.8, label="Control"),
        Patch(facecolor="#272727", edgecolor="black", lw=0.8, label="Case"),
    ]
    fig.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.495, 0.955), ncol=7, fontsize=10.2)
    fig.text(0.06, 0.984, "Supplementary Figure 2. Six-lineage donor-level PBMC composition and twelve-gene disease-program heatmaps (5-way)",
             fontsize=14.4, fontweight="bold", ha="left", va="top", color="black")
    fig.text(0.06, 0.012,
             "a-f: donor × condition units (visit-averaged), mean ± s.d. (black); stars = two-sided centered patient-block bootstrap vs Real B (49,999 resamples; within-cohort BH q across 48 tests: * q<0.05, ** q<0.01, *** q<0.001). g-n: twelve fixed disease-program genes standardized to Real B (top strips: Source / Condition).",
             fontsize=8.6, color="#4D4D4D")
    return finalize_figure(fig, Path(out_dir) / "SuppFig2_Donor_Composition_and_12Gene_Heatmaps_5way", formats=formats)


# ===========================================================================
# SUPP FIGS 3 & 4: Complete Per-Cohort Welch DEG Reliability + 4x5 Volcanoes
# ===========================================================================
def build_supp_deg_cohort(coh, supp_num, out_dir=DEFAULT_OUT_DIR, formats=("png", "pdf", "svg")):
    apply_publication_style(FigureStyle(font_size=10.4, axes_linewidth=2.0))
    coh_lab = "Sepsis (Ye 2026)" if coh == "sepsis" else "COVID-19 (Imperial ESKD)"
    df = pd.read_csv(TAB_DIR / "fig5_deg_fidelity_5way.csv")
    sub = df[(df["cohort"] == coh) & (df["source"].isin(GEN_SOURCES_4))].copy()

    fig = plt.figure(figsize=(18.4, 21.6))
    gs_outer = GridSpec(2, 1, figure=fig, height_ratios=[0.84, 1.54], hspace=0.20,
                        top=0.922, bottom=0.048, left=0.065, right=0.98)

    gs_top = GridSpecFromSubplotSpec(2, 3, subplot_spec=gs_outer[0], wspace=0.25, hspace=0.44)
    x = np.arange(len(CT4_ORDER))
    x_labs = [ct.replace(" cell", "").replace("Monocyte", "Mono") for ct in CT4_ORDER]
    bw = 0.19
    panels = [
        ("r", "Raw logFC r vs Real ↑", (-0.30, 0.98), None),
        ("r_disattenuated", "Disattenuated logFC r (200 splits) ↑", (-0.28, 1.25), 1.0),
        ("slope_corrected", "Reliability-corrected slope (ideal = 1.0)", (-0.48, 2.22), 1.0),
        ("recall_same_sign", "Direction-matched DEG recall ↑", (0.0, 0.96), None),
        ("f1_fixed", "Fixed-threshold DEG F1 (unsigned) ↑", (0.0, 0.96), None),
        ("AUROC", "Real-DEG ranking AUROC ↑", (0.42, 1.12), 0.5),
    ]
    for pi, (col, title_p, ylim, ref_y) in enumerate(panels):
        ax = fig.add_subplot(gs_top[pi // 3, pi % 3])
        if ref_y is not None:
            ax.axhline(ref_y, color="#666666", ls=":", lw=1.2, zorder=1)
        if col in ("r", "r_disattenuated", "slope_corrected"):
            ax.axhline(0.0, color="black", lw=1.1, zorder=1)
        rh_map = {}
        if col == "AUROC":
            for gi, ct in enumerate(CT4_ORDER):
                rh = float(sub[sub["celltype"] == ct]["real_splithalf_AUROC"].iloc[0])
                rh_map[ct] = rh
                ax.plot([gi - 0.41, gi + 0.41], [rh, rh], color="black", lw=2.2, ls="--", zorder=5)

        for si, src in enumerate(GEN_SOURCES_4):
            offs = (si - 1.5) * bw
            vals = []
            for ct in CT4_ORDER:
                row = sub[(sub["celltype"] == ct) & (sub["source"] == src)]
                vals.append(float(row[col].iloc[0]) if len(row) else np.nan)
            cap_hi = ylim[1] - 0.06 * (ylim[1] - ylim[0])
            vals_plot = [float(np.clip(v, ylim[0], cap_hi)) if np.isfinite(v) else np.nan for v in vals]
            ax.bar(x + offs, [vp if np.isfinite(vp) else 0.0 for vp in vals_plot], width=bw * 0.88,
                   color=SRC_COL[src], edgecolor="black", lw=1.25, label=src)
            for gi, (xi, v, vp) in enumerate(zip(x + offs, vals, vals_plot)):
                if np.isfinite(v):
                    if col == "AUROC":
                        if v >= 0.65:
                            ax.text(xi, 0.445, f"{v:.2f}", ha="center", va="bottom",
                                    fontsize=7.6, fontweight="bold", rotation=90, color="white", zorder=6)
                        else:
                            ax.text(xi, v + 0.018, f"{v:.2f}", ha="center", va="bottom",
                                    fontsize=7.6, fontweight="bold", rotation=90, color="black", zorder=6)
                    else:
                        va = "bottom" if vp >= 0 else "top"
                        dy = 0.022 * (ylim[1] - ylim[0]) * (1 if vp >= 0 else -1)
                        lbl = f"{v:.2f}*" if v > cap_hi else f"{v:.2f}"
                        ax.text(xi, np.clip(vp + dy, ylim[0] + 0.04 * (ylim[1] - ylim[0]), ylim[1] - 0.02 * (ylim[1] - ylim[0])),
                                lbl, ha="center", va=va, fontsize=7.6, fontweight="bold", rotation=90, color="black",
                                bbox=dict(boxstyle="square,pad=0.04", fc="white", ec="none", alpha=0.78), zorder=6)
                else:
                    ax.text(xi, ylim[0] + 0.05 * (ylim[1] - ylim[0]), "×", ha="center", va="bottom",
                            fontsize=9.0, fontweight="bold", color=SRC_COL[src])
        ax.set_ylim(ylim)
        ax.set_xticks(x)
        ax.set_xticklabels(x_labs, fontsize=10.0, fontweight="bold")
        p_title(ax, title_p, size=11.0)
        p_label(ax, chr(ord("a") + pi), x=-0.13, y=1.06, size=14.5)

    gs_bot = GridSpecFromSubplotSpec(4, 5, subplot_spec=gs_outer[1], wspace=0.22, hspace=0.33)
    for r_idx, ct in enumerate(CT4_ORDER):
        rt = pd.read_csv(DEG_DIR / f"deg_{coh}_{CT4_FILE[ct]}_Real.csv.gz")
        top3 = list(rt.dropna(subset=["q"]).sort_values("q").head(3)["gene"].astype(str))
        f12 = set(FIXED12[(coh, ct)])
        for c_idx, src in enumerate(SOURCES_5):
            ax = fig.add_subplot(gs_bot[r_idx, c_idx])
            dt_raw = pd.read_csv(DEG_DIR / f"deg_{coh}_{CT4_FILE[ct]}_{src}.csv.gz")
            draw_volcano_panel(ax, dt_raw, src, f12, top3, xlim=(-6.5, 6.5), ylim=(-0.4, 21.4), clip_y=20.0, label_size=7.0)
            if r_idx == 0:
                ax.set_title(src, fontsize=12.0, fontweight="bold", color=SRC_COL[src], pad=8)
            if c_idx == 0:
                ax.set_ylabel(f"{ct}\n" + r"$-\log_{10} q$", fontsize=10.0, fontweight="bold")
                p_label(ax, chr(ord("g") + r_idx), x=-0.34, y=1.02, size=14.5)
            if r_idx == 3:
                ax.set_xlabel(r"$\log_2$ FC (case − control)", fontsize=9.8)

    leg_h = [Patch(facecolor=SRC_COL[s], edgecolor="black", lw=1.1, label=s) for s in GEN_SOURCES_4] + [
        Line2D([], [], color="black", ls="--", lw=2.2, label="Real split-half AUROC benchmark"),
        Line2D([], [], marker="x", ls="", color="#4D4D4D", ms=7.2, mew=1.8, label="× = unavailable / undefined"),
    ]
    fig.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.52, 0.955), ncol=6, fontsize=10.2)
    fig.text(0.065, 0.985, f"Supplementary Figure {supp_num}. {coh_lab} — five-way pseudobulk Welch DEG reliability metrics and four-lineage volcano plots",
             fontsize=14.4, fontweight="bold", ha="left", va="top", color="black")
    fig.text(0.065, 0.014,
             "Welch t-test on log2(CPM+1) across common shared panel (>=20 cells/visit/type; ~60k eval subsets for generators). Dashed lines: BH q<0.05 & |log2FC|>=1; -log10 q clipped at 20; black rings = 12 fixed program genes; italics = top 3 Real DEGs. * indicates value clipped at y-axis ceiling.",
             fontsize=8.6, color="#4D4D4D")
    fname = f"SuppFig{supp_num}_{'Sepsis' if coh == 'sepsis' else 'COVID'}_Welch_DEG_5way"
    return finalize_figure(fig, Path(out_dir) / fname, formats=formats)


# ===========================================================================
# SUPP FIG 5: Rare Patient Proportions + All-4-Generator Rare UMAPs
# ===========================================================================
def build_supp5(out_dir=DEFAULT_OUT_DIR, formats=("png", "pdf", "svg")):
    apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=2.0))
    u = pd.read_csv(TAB_DIR / "fig6_rare_patient_units_5way.csv.gz")
    boot = pd.read_csv(TAB_DIR / "fig6_rare_patient_bootstrap_5way.csv")
    rng = np.random.default_rng(20261207)

    fig = plt.figure(figsize=(18.4, 19.8))
    gs_outer = GridSpec(2, 1, figure=fig, height_ratios=[1.05, 1.05], hspace=0.24,
                        top=0.904, bottom=0.062, left=0.058, right=0.98)

    gs_top = GridSpecFromSubplotSpec(2, 4, subplot_spec=gs_outer[0], wspace=0.26, hspace=0.42)
    sepsis_avail = [s for s in ["B_c07-MZB1", "Macrophage", "T_CD4_c07-MKI67", "Mono_c06-CD14-MKI67", "T_CD8_c06-MKI67"]
                    if s in set(u[u["cohort"] == "sepsis"]["subset"])][:4]
    covid_avail = [s for s in ["B_ASC_IgG", "CD14mono_dex", "pDC", "HSPC", "CD14mono_IFN"]
                   if s in set(u[u["cohort"] == "covid"]["subset"])][:4]

    for r_idx, (coh, st_list, conds, cond_labs) in enumerate([
        ("sepsis", sepsis_avail, ["control", "ICU control", "case"], ["HC", "ICU", "Sepsis"]),
        ("covid", covid_avail, ["control", "case"], ["Negative", "Positive"]),
    ]):
        cu = u[u["cohort"] == coh]
        cb = boot[boot["cohort"] == coh]
        for c_idx, sub_st in enumerate(st_list):
            ax = fig.add_subplot(gs_top[r_idx, c_idx])
            su = cu[cu["subset"] == sub_st]
            sb = cb[cb["subset"] == sub_st]
            ymax_v = float(np.nanpercentile(su["pct_all"].to_numpy(float), 99.5)) if len(su) else 1.0
            ymax_plot = max(ymax_v * 1.35, 0.25)
            for gi, cond in enumerate(conds):
                sg = su[su["group"] == cond]
                sbg = sb[sb["condition"] == cond].set_index("source")
                for si, src in enumerate(SOURCES_5):
                    xpos = gi + (si - 2.0) * 0.155
                    vals = sg.loc[sg["source"] == src, "pct_all"].to_numpy(float)
                    if len(vals) == 0:
                        continue
                    jit = rng.uniform(-0.032, 0.032, size=len(vals))
                    ax.scatter(xpos + jit, np.minimum(vals, ymax_plot * 0.89), s=10.5, color=SRC_COL[src], alpha=0.48, lw=0, rasterized=True)
                    mu, sd = float(np.mean(vals)), float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0
                    ax.errorbar(xpos, min(mu, ymax_plot * 0.87), yerr=min(sd, ymax_plot * 0.35),
                                fmt="o", ms=3.2, color="black", ecolor="black", elinewidth=1.2, capsize=1.8, zorder=5)
                    if src != "Real" and src in sbg.index:
                        star = str(sbg.loc[src, "stars"])
                        if star != "ns":
                            ax.text(xpos, ymax_plot * 0.92, star, ha="center", va="bottom", fontsize=7.6,
                                    fontweight="bold", color=SRC_COL[src])
            ax.set_xlim(-0.55, len(conds) - 0.45)
            ax.set_ylim(-0.03 * ymax_plot, ymax_plot)
            ax.set_xticks(np.arange(len(conds)))
            ax.set_xticklabels(cond_labs, fontsize=9.8, fontweight="bold")
            if c_idx == 0:
                ax.set_ylabel("% of all cells / patient")
            p_title(ax, f"{'Sepsis' if coh == 'sepsis' else 'COVID'} · {sub_st}", size=10.8)
            p_label(ax, chr(ord("a") + r_idx * 4 + c_idx), x=-0.18, y=1.06, size=14.5)

    gs_bot = GridSpecFromSubplotSpec(2, 4, subplot_spec=gs_outer[1], wspace=0.16, hspace=0.26)
    for r_idx, (coh, coh_lab) in enumerate([("sepsis", "Sepsis"), ("covid", "COVID-19")]):
        f4 = FOCAL4[coh]
        for c_idx, meth in enumerate(GEN_SOURCES_4):
            ax = fig.add_subplot(gs_bot[r_idx, c_idx])
            df = load_umap(coh, meth)
            bg = df.sample(min(50000, len(df)), random_state=3)
            ax.scatter(bg["umap1"], bg["umap2"], c="#E4E4E4", s=0.72, lw=0, rasterized=True)
            cnt_lines = []
            for st_key, st_disp, col in f4:
                r_sub = df[(df["source"] == "Real A") & (df["fine"].astype(str) == st_key)]
                g_sub = df[(df["source"] != "Real A") & (df["fine"].astype(str) == st_key)]
                if len(r_sub):
                    ax.scatter(r_sub["umap1"], r_sub["umap2"], s=7.2, color=col, alpha=0.74, lw=0, rasterized=True, zorder=3)
                if len(g_sub):
                    ax.scatter(g_sub["umap1"], g_sub["umap2"], s=21, marker="^", facecolor=col, edgecolor="black", lw=0.5, zorder=5)
                cnt_lines.append(f"{st_disp}: {len(r_sub)}/{len(g_sub)}")
            clean_umap_ax(ax, df, show_labels=False)
            ax.set_title(f"{coh_lab} · Real A vs {meth}", fontsize=10.8, fontweight="bold", color=SRC_COL[meth], pad=5)
            if coh == "covid" and meth in ("Bulk2SC", "bulk2scDiff"):
                ax.text(0.02, 0.98, "\n".join(cnt_lines), transform=ax.transAxes, ha="left", va="top",
                        fontsize=7.8, fontweight="bold", color="#1A1A1A",
                        bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="#BDBDBD", lw=0.7, alpha=0.92))
            else:
                ax.text(0.98, 0.02, "\n".join(cnt_lines), transform=ax.transAxes, ha="right", va="bottom",
                        fontsize=7.8, fontweight="bold", color="#1A1A1A",
                        bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="#BDBDBD", lw=0.7, alpha=0.92))
            p_label(ax, chr(ord("i") + r_idx * 4 + c_idx), x=-0.05, y=1.02, size=14.5)

    leg_top = [Line2D([], [], marker="o", ls="", mfc=SRC_COL[s], mec="black", mew=0.6, ms=7.2, label=s) for s in SOURCES_5]
    fig.legend(handles=leg_top, loc="upper center", bbox_to_anchor=(0.515, 0.958), ncol=5, fontsize=10.8)
    s_leg = [Line2D([], [], marker="^", ls="", mfc=c, mec="black", mew=0.7, ms=7.5, label=f"Sepsis: {d}") for _, d, c in FOCAL4["sepsis"]]
    c_leg = [Line2D([], [], marker="^", ls="", mfc=c, mec="black", mew=0.7, ms=7.5, label=f"COVID: {d}") for _, d, c in FOCAL4["covid"]]
    fig.legend(handles=s_leg + c_leg, loc="lower center", bbox_to_anchor=(0.515, 0.019), ncol=4, fontsize=9.6)
    fig.text(0.058, 0.985, "Supplementary Figure 5. Patient-level rare-population frequencies and four-generator post-Harmony UMAP localization (5-way)",
             fontsize=14.4, fontweight="bold", ha="left", va="top", color="black")
    fig.text(0.058, 0.004,
             "a-h: patient-level frequencies (visits pooled, mean ± s.d.; stars = 49,999-resample patient-block bootstrap vs Real, within-cohort BH q). i-p: Real A circles vs ~60k generated triangles (counts = Real A / generator).",
             fontsize=8.6, color="#4D4D4D")
    return finalize_figure(fig, Path(out_dir) / "SuppFig5_Rare_Patient_Frequencies_and_UMAPs_5way", formats=formats)


# ===========================================================================
# SUPP FIG 6: Rare-Population Case-vs-Control DEGs (Summary + 4x5 Volcanoes)
# ===========================================================================
def build_supp6(out_dir=DEFAULT_OUT_DIR, formats=("png", "pdf", "svg")):
    apply_publication_style(FigureStyle(font_size=10.4, axes_linewidth=2.0))
    df = pd.read_csv(TAB_DIR / "fig6_rare_deg_summary_5way.csv")
    gen = df[df["source"].isin(GEN_SOURCES_4)].copy()

    fig = plt.figure(figsize=(18.4, 22.0))
    gs_outer = GridSpec(2, 1, figure=fig, height_ratios=[0.96, 1.44], hspace=0.22,
                        top=0.922, bottom=0.048, left=0.072, right=0.98)

    gs_top = GridSpecFromSubplotSpec(2, 2, subplot_spec=gs_outer[0], wspace=0.24, hspace=0.52)
    bw = 0.19
    for c_idx, (coh, coh_lab) in enumerate([("sepsis", "Sepsis"), ("covid", "COVID-19")]):
        sub = gen[gen["cohort"] == coh].copy()
        real_s = df[(df["cohort"] == coh) & (df["source"] == "Real") & df["feasible"]].sort_values(["n_real_DEG", "display_name"], ascending=[False, True])
        states = list(real_s["subset"])
        disp_labs = [f"{r.display_name}\n(DEG:{int(r.n_real_DEG)})" for r in real_s.itertuples()]
        x = np.arange(len(states))

        ax = fig.add_subplot(gs_top[0, c_idx])
        ax.axhline(0.0, color="black", lw=1.1)
        for si, src in enumerate(GEN_SOURCES_4):
            offs = (si - 1.5) * bw
            vals, feas = [], []
            for st in states:
                row = sub[(sub["subset"] == st) & (sub["source"] == src)]
                if len(row) and bool(row["feasible"].iloc[0]) and np.isfinite(row["logFC_r"].iloc[0]):
                    vals.append(float(row["logFC_r"].iloc[0])); feas.append(True)
                else:
                    vals.append(0.0); feas.append(False)
            ax.bar(x + offs, vals, width=bw * 0.88, color=SRC_COL[src], edgecolor="black", lw=1.25, label=src)
            for xi, v, ok in zip(x + offs, vals, feas):
                if ok:
                    ax.text(xi, v + (0.028 if v >= 0 else -0.028), f"{v:.2f}", ha="center",
                            va="bottom" if v >= 0 else "top", fontsize=7.6, fontweight="bold", rotation=90, color="black")
                else:
                    ax.text(xi, 0.025, "×", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=SRC_COL[src])
        ax.set_ylim(-0.30, 0.98)
        ax.set_xticks(x)
        ax.set_xticklabels(disp_labs, fontsize=8.6, fontweight="bold", rotation=16, ha="right")
        ax.set_ylabel("Rare-state logFC r vs Real ↑")
        p_title(ax, f"{coh_lab} · rare-population case vs control logFC correlation", size=11.4)
        p_label(ax, "a" if c_idx == 0 else "b", x=-0.13, y=1.06, size=14.5)

        ax2 = fig.add_subplot(gs_top[1, c_idx])
        real_deg5 = real_s[real_s["n_real_DEG"] >= 5]
        states2 = list(real_deg5["subset"])
        disp_labs2 = [f"{r.display_name}\n(DEG:{int(r.n_real_DEG)})" for r in real_deg5.itertuples()]
        x2 = np.arange(len(states2))
        ax2.axhline(0.5, color="#666666", ls=":", lw=1.2)
        for si, src in enumerate(GEN_SOURCES_4):
            offs = (si - 1.5) * bw
            vals, feas = [], []
            for st in states2:
                row = sub[(sub["subset"] == st) & (sub["source"] == src)]
                if len(row) and bool(row["feasible"].iloc[0]) and np.isfinite(row["AUROC"].iloc[0]):
                    vals.append(float(row["AUROC"].iloc[0])); feas.append(True)
                else:
                    vals.append(0.0); feas.append(False)
            ax2.bar(x2 + offs, vals, width=bw * 0.88, color=SRC_COL[src], edgecolor="black", lw=1.25)
            for xi, v, ok in zip(x2 + offs, vals, feas):
                if ok:
                    ax2.text(xi, v + 0.018, f"{v:.2f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", rotation=90, color="black")
                else:
                    ax2.text(xi, 0.42, "×", ha="center", va="bottom", fontsize=8.6, fontweight="bold", color=SRC_COL[src])
        ax2.set_ylim(0.38, 1.08)
        ax2.set_xticks(x2)
        ax2.set_xticklabels(disp_labs2, fontsize=8.8, fontweight="bold", rotation=16, ha="right")
        ax2.set_ylabel("Real-DEG ranking AUROC ↑")
        p_title(ax2, f"{coh_lab} · rare-population Real-DEG ranking AUROC (≥5 Real DEGs)", size=11.4)
        p_label(ax2, "c" if c_idx == 0 else "d", x=-0.13, y=1.06, size=14.5)

    gs_bot = GridSpecFromSubplotSpec(4, 5, subplot_spec=gs_outer[1], wspace=0.22, hspace=0.34)
    rows_spec = [
        ("sepsis", "Mono_c01-CD14-HLA-DRA", "Sepsis · Mono HLA-DRA"),
        ("sepsis", "gdT", "Sepsis · γδ T"),
        ("covid", "CD14mono_IFN", "COVID · CD14 Mono IFN"),
        ("covid", "pDC", "COVID · pDC"),
    ]
    for r_idx, (coh, st, st_lab) in enumerate(rows_spec):
        rt = pd.read_csv(RDEG_DIR / f"rare_deg_{coh}_{st}_Real.csv.gz")
        top3 = list(rt.loc[rt["deg"]].sort_values("q").head(3)["gene"].astype(str))
        for c_idx, src in enumerate(SOURCES_5):
            ax = fig.add_subplot(gs_bot[r_idx, c_idx])
            srow = df[(df["cohort"] == coh) & (df["subset"] == st) & (df["source"] == src)]
            p_file = RDEG_DIR / f"rare_deg_{coh}_{st}_{src}.csv.gz"
            if len(srow) and bool(srow["feasible"].iloc[0]) and p_file.exists():
                dt = pd.read_csv(p_file)
                draw_volcano_panel(ax, dt, src, None, top3, xlim=(-8.0, 8.0), ylim=(-0.3, 16.0),
                                   clip_y=15.0, show_legend_box=False, label_size=7.0)
                nc, nctrl = int(srow["n_case"].iloc[0]), int(srow["n_ctrl"].iloc[0])
                ndeg = int((dt["deg"].to_numpy(bool) & np.isfinite(dt["q"]) & np.isfinite(dt["logFC"])).sum())
                au_v = float(srow["AUROC"].iloc[0]) if np.isfinite(srow["AUROC"].iloc[0]) else np.nan
                r_v = float(srow["logFC_r"].iloc[0]) if np.isfinite(srow["logFC_r"].iloc[0]) else np.nan
                info = f"DEG {ndeg} ({nc}/{nctrl})" if src == "Real" else f"DEG {ndeg} ({nc}/{nctrl})\nr={r_v:.2f}  AUROC={au_v:.2f}"
                ax.text(0.97, 0.95, info, transform=ax.transAxes, ha="right", va="top", fontsize=7.6, fontweight="bold", color="#1A1A1A",
                        zorder=9, bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#CCCCCC", lw=0.5, alpha=0.90))
            else:
                nc = int(srow["n_case"].iloc[0]) if len(srow) else 0
                nctrl = int(srow["n_ctrl"].iloc[0]) if len(srow) else 0
                ax.axhline(-np.log10(0.05), color="#555555", ls="--", lw=1.0)
                ax.axvline(-1.0, color="#555555", ls="--", lw=1.0)
                ax.axvline(1.0, color="#555555", ls="--", lw=1.0)
                ax.set_xlim(-8.0, 8.0); ax.set_ylim(-0.3, 16.0)
                ax.text(0.5, 0.5, f"Infeasible\n({nc}/{nctrl} eligible units)", transform=ax.transAxes,
                        ha="center", va="center", fontsize=8.8, fontweight="bold", color="#666666")
            if r_idx == 0:
                ax.set_title(src, fontsize=12.0, fontweight="bold", color=SRC_COL[src], pad=8)
            if c_idx == 0:
                ax.set_ylabel(f"{st_lab}\n" + r"$-\log_{10} q$", fontsize=9.6, fontweight="bold")
                p_label(ax, chr(ord("e") + r_idx), x=-0.38, y=1.02, size=14.5)
            if r_idx == 3:
                ax.set_xlabel(r"$\log_2$ FC (case − control)", fontsize=9.8)

    leg_h = [Patch(facecolor=SRC_COL[s], edgecolor="black", lw=1.1, label=s) for s in GEN_SOURCES_4] + [
        Line2D([], [], marker="x", ls="", color="#4D4D4D", ms=7.2, mew=1.8, label="× = infeasible (<3 units/arm)"),
    ]
    fig.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.52, 0.955), ncol=5, fontsize=10.4)
    fig.text(0.072, 0.985, "Supplementary Figure 6. Rare-population case-vs-control differential expression recovery across all five sources",
             fontsize=14.4, fontweight="bold", ha="left", va="top", color="black")
    fig.text(0.072, 0.014,
             "Rare-population Welch tests use log2(CPM+1), >=10 cells/visit and >=3 units/arm (samples in Sepsis; patient-condition in COVID-19). Dashed lines: BH q<0.05 & |log2FC|>=1; -log10 q clipped at 15; italics label top 3 Real DEGs.",
             fontsize=8.6, color="#4D4D4D")
    return finalize_figure(fig, Path(out_dir) / "SuppFig6_Rare_Population_Disease_DEGs_5way", formats=formats)


# ===========================================================================
# SUPP FIG 7: Unified Matrix QC, Gene Dropout & 30-NN Transfer Confidence
# ===========================================================================
def build_supp7(out_dir=DEFAULT_OUT_DIR, formats=("png", "pdf", "svg")):
    apply_publication_style(FigureStyle(font_size=10.8, axes_linewidth=2.0))
    mat_df = pd.read_csv(TAB_DIR / "qc_matrix_summary_all_sources.csv")
    ann_qc = pd.read_csv(TAB_DIR / "qc_annotation_transfer_summary.csv")
    kde_cache = np.load(CACHE_DIR / "qc_kde_plot_cache.npz")
    bxp_all = json.loads((CACHE_DIR / "qc_transfer_conf_bxpstats.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(4, 3, figsize=(18.4, 21.0))
    plt.subplots_adjust(wspace=0.32, hspace=0.48, top=0.925, bottom=0.050, left=0.065, right=0.98)

    sources_plot = [
        ("Real", "Real", "-", 2.5),
        ("PBISC", "PBISC", "-", 2.4),
        ("scSemiProfiler", "scSemiProfiler", "-", 2.2),
        ("Bulk2SC", "Bulk2SC", "-", 2.3),
        ("bulk2scDiff_cal", "bulk2scDiff (cal)", "-", 2.3),
        ("bulk2scDiff_measured", "bulk2scDiff (meas)", "--", 1.8),
    ]
    grid_u = kde_cache["grid_qc_umi"]
    grid_g = kde_cache["grid_qc_gpc"]

    for r_idx, (coh, coh_title) in enumerate([("sepsis", "Sepsis (Ye 2026)"), ("covid", "COVID-19 (Imperial ESKD)")]):
        ax = axes[r_idx, 0]
        for key, lab, ls, lw in sources_plot:
            med = float(kde_cache[f"{coh}__umi__{key}__med"][0])
            y = kde_cache[f"{coh}__umi__{key}__y_qc"]
            ax.plot(grid_u, y, color=SRC_COL[key], ls=ls, lw=lw, label=f"{lab} ({int(med):,})")
            ax.axvline(np.log10(1.0 + med), color=SRC_COL[key], ls=":", lw=1.0, alpha=0.65)
        ax.set_xlim(1.2, 6.1)
        ax.set_xticks([2, 3, 4, 5, 6]); ax.set_xticklabels([r"$10^2$", r"$10^3$", r"$10^4$", r"$10^5$", r"$10^6$"])
        ax.set_xlabel("Panel UMI / cell (log scale)"); ax.set_ylabel("Density")
        p_title(ax, f"{coh_title} · UMI depth distribution", size=11.4)
        p_label(ax, "a" if r_idx == 0 else "d", x=-0.18, y=1.06, size=14.5)
        ax.legend(loc="upper right", fontsize=8.4, handlelength=1.4, labelspacing=0.22)

        ax = axes[r_idx, 1]
        for key, lab, ls, lw in sources_plot[1:]:
            gmed = float(kde_cache[f"{coh}__gpc__{key}__med"][0])
            yg = kde_cache[f"{coh}__gpc__{key}__y_qc"]
            ax.plot(grid_g, yg, color=SRC_COL[key], ls=ls, lw=lw, label=f"{lab} ({int(gmed)})")
            ax.axvline(gmed, color=SRC_COL[key], ls=":", lw=1.0, alpha=0.65)
        ax.set_xlim(0, 1250)
        ax.set_xlabel("Detected genes / cell (panel counts > 0)"); ax.set_ylabel("Density")
        p_title(ax, f"{coh_title} · detected genes per cell", size=11.4)
        p_label(ax, "b" if r_idx == 0 else "e", x=-0.18, y=1.06, size=14.5)
        ax.legend(loc="upper right", fontsize=8.4, handlelength=1.4, labelspacing=0.22)

        ax = axes[r_idx, 2]
        sub_m = mat_df[mat_df["cohort"] == coh].set_index("source")
        srcs_bar = ["Real", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff_cal", "bulk2scDiff_measured"]
        x = np.arange(len(srcs_bar))
        max_umis = [float(sub_m.loc[s, "umi_max"]) for s in srcs_bar]
        p99_umis = [float(sub_m.loc[s, "umi_p99"]) for s in srcs_bar]
        gt10k = [int(sub_m.loc[s, "cells_umi_gt10k"]) for s in srcs_bar]
        gt50k = [int(sub_m.loc[s, "cells_umi_gt50k"]) for s in srcs_bar]
        bars = ax.bar(x, max_umis, width=0.58, color=[SRC_COL[s] for s in srcs_bar], edgecolor="black", lw=1.35, alpha=0.92)
        bars[-1].set_hatch("///")
        ax.scatter(x, p99_umis, marker="_", s=180, color="black", lw=2.6, zorder=5, label="99th percentile UMI")
        ax.set_yscale("log"); ax.set_ylim(1e3, 6.0e6)
        ax.set_xticks(x)
        ax.set_xticklabels(["Real", "PBISC", "scSemi", "Bulk2SC", "b2scDiff\n(cal)", "b2scDiff\n(meas)"], fontsize=9.0, fontweight="bold")
        ax.set_ylabel("Max cell UMI (log scale)")
        for xi, mv, n10, n50 in zip(x, max_umis, gt10k, gt50k):
            tag = f"{mv/1e6:.2f}M" if mv >= 1e6 else f"{mv/1e3:.1f}k"
            sub_tag = f"\n>10k:{n10:,}" + (f"\n>50k:{n50:,}" if n50 > 0 else "")
            ax.text(xi, mv * 1.20, tag + sub_tag, ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#1A1A1A", linespacing=1.05)
        p_title(ax, f"{coh_title} · extreme-UMI tail audit", size=11.4)
        p_label(ax, "c" if r_idx == 0 else "f", x=-0.18, y=1.06, size=14.5)
        ax.legend(loc="upper left", fontsize=8.8)

    for r_idx, (coh, coh_title) in enumerate([("sepsis", "Sepsis (Ye 2026)"), ("covid", "COVID-19 (Imperial ESKD)")]):
        gm = pd.read_csv(TAB_DIR / f"qc_gene_means_{coh}.csv")
        sub_m = mat_df[mat_df["cohort"] == coh].set_index("source")

        # Gene mean cliff — legend strictly in EMPTY upper-right (zero curve overlap!)
        ax = axes[r_idx + 2, 0]
        rk = gm["rank_in_Real"].to_numpy()
        y_real = np.expm1(pd.Series(np.log1p(gm["Real"].to_numpy())).rolling(101, center=True, min_periods=15).mean())
        ax.plot(rk, y_real, color=SRC_COL["Real"], lw=2.5, label="Real (ref)", zorder=6)
        for key, lab, ls, lw in sources_plot[1:]:
            vals = gm[key].to_numpy(float)
            sm = np.expm1(pd.Series(np.log1p(vals)).rolling(101, center=True, min_periods=15).mean())
            rv = float(sub_m.loc[key, "gene_mean_log1p_pearson_r_vs_Real"])
            ax.plot(rk, sm, color=SRC_COL[key], ls=ls, lw=lw, label=f"{lab} (r={rv:.3f})", zorder=5 if key == "PBISC" else 4)
        ax.set_yscale("symlog", linthresh=1e-4); ax.set_ylim(-1e-5, 320); ax.set_xlim(1, len(gm))
        ax.set_xticks([1, 2000, 4000, len(gm)])
        ax.set_xlabel("Gene rank in Real"); ax.set_ylabel("Mean UMI / cell (101-rank smooth)")
        p_title(ax, f"{coh_title} · gene mean & low-expr cliff", size=11.4)
        p_label(ax, "g" if r_idx == 0 else "j", x=-0.18, y=1.06, size=14.5)
        ax.legend(loc="upper right", fontsize=8.0, handlelength=1.4, labelspacing=0.18)

        ax = axes[r_idx + 2, 1]
        srcs_g = ["PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff_cal", "bulk2scDiff_measured"]
        x = np.arange(len(srcs_g)); w = 0.26; tot_ref = len(gm)
        z_ref = [tot_ref - int(sub_m.loc[s, "genes_gt0_in_shared_ref"]) for s in srcs_g]
        z_deg = [int(sub_m.loc[s, "n_zero_in_deg_panel"]) for s in srcs_g]
        z_hvg = [int(sub_m.loc[s, "n_zero_in_2000_hvgs"]) for s in srcs_g]
        b1 = ax.bar(x - w, z_ref, width=w, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.2, label=f"Shared ref ({tot_ref})")
        b2 = ax.bar(x, z_deg, width=w, color=PALETTE["red_2"], edgecolor="black", lw=1.2, label="DEG-tested genes")
        b3 = ax.bar(x + w, z_hvg, width=w, color=PALETTE["red_strong"], edgecolor="black", lw=1.2, label="2,000 HVGs")
        for bars in (b1, b2, b3):
            for rect in bars:
                h = rect.get_height()
                if h > 0:
                    ax.text(rect.get_x() + rect.get_width() / 2, h + 18, f"{int(h)}", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
        ax.set_xticks(x)
        ax.set_xticklabels(["PBISC", "scSemi", "Bulk2SC", "b2scDiff\n(cal)", "b2scDiff\n(meas)"], fontsize=9.0, fontweight="bold")
        ax.set_ylabel("All-zero genes (count)")
        ax.set_ylim(0, max(max(z_ref) * 1.32, 260))
        p_title(ax, f"{coh_title} · all-zero gene dropout", size=11.4)
        p_label(ax, "h" if r_idx == 0 else "k", x=-0.18, y=1.06, size=14.5)
        ax.legend(loc="upper left", fontsize=8.4)

        ax = axes[r_idx + 2, 2]
        srcs_c = ["Real B", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff_cal", "bulk2scDiff_measured"]
        sub_a = ann_qc[ann_qc["cohort"] == coh].set_index("source")
        bp = ax.bxp([bxp_all[coh][s] for s in srcs_c], positions=np.arange(len(srcs_c)), widths=0.52,
                    patch_artist=True, showfliers=False, medianprops=dict(color="black", lw=2.2),
                    whiskerprops=dict(color="black", lw=1.4), capprops=dict(color="black", lw=1.4))
        for patch, s in zip(bp["boxes"], srcs_c):
            patch.set_facecolor(SRC_COL[s]); patch.set_alpha(0.84)
            patch.set_edgecolor("black"); patch.set_linewidth(1.35)
            if s == "bulk2scDiff_measured":
                patch.set_hatch("///")
        for xi, s in enumerate(srcs_c):
            nf = int(sub_a.loc[s, "n_fine_populated_60k"])
            nt = int(sub_a.loc[s, "n_ref_fine"])
            med = float(sub_a.loc[s, "conf_median"])
            ax.text(xi, 1.03, f"med {med:.2f}\n{nf}/{nt} fine*", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#1A1A1A")
        ax.set_ylim(0.0, 1.26); ax.set_yticks([0.0, 0.25, 0.5, 0.75, 1.0])
        ax.axhline(0.5, color="#666666", ls="--", lw=1.2)
        ax.set_xticks(np.arange(len(srcs_c)))
        ax.set_xticklabels(["Real B", "PBISC", "scSemi", "Bulk2SC", "b2scDiff\n(cal)", "b2scDiff\n(meas)"], fontsize=8.8, fontweight="bold")
        ax.set_ylabel("30-NN transfer confidence")
        p_title(ax, f"{coh_title} · transfer confidence & fine states", size=11.4)
        p_label(ax, "i" if r_idx == 0 else "l", x=-0.18, y=1.06, size=14.5)

    fig.text(0.065, 0.978, "Supplementary Figure 7. Single-cell matrix QC: RNA depth, sparsity, gene-dropout audit, and 30-NN label-transfer confidence",
             fontsize=14.4, fontweight="bold", ha="left", va="top", color="black")
    fig.text(0.065, 0.012,
             "* Fine states populated at the ~60k-cell scale (published 60k subset for PBISC, Bulk2SC, and bulk2scDiff (cal); full annotated sets for scSemiProfiler, bulk2scDiff (meas), and Real B). Confidence boxes summarize all annotated cells.",
             fontsize=8.6, color="#4D4D4D")
    return finalize_figure(fig, Path(out_dir) / "SuppFig7_Matrix_QC_GeneDropout_and_TransferConf", formats=formats)


# ===========================================================================
# SUPP FIG 8: Sample-Level UMI Depth Variation & Mechanism Audit
# ===========================================================================
def build_supp8(out_dir=DEFAULT_OUT_DIR, formats=("png", "pdf", "svg")):
    apply_publication_style(FigureStyle(font_size=10.8, axes_linewidth=2.0))
    fig = plt.figure(figsize=(18.4, 20.0))
    gs = GridSpec(4, 4, figure=fig, height_ratios=[1.05, 1.0, 1.0, 1.0], wspace=0.38, hspace=0.52,
                  top=0.925, bottom=0.052, left=0.075, right=0.98)

    overlap = pd.read_csv(TAB_DIR / "qc_common_panel_umi_overlap.csv").set_index("cohort")
    common_sum = pd.read_csv(TAB_DIR / "qc_common_panel_umi_summary.csv")
    common_samp = pd.read_csv(TAB_DIR / "qc_common_panel_umi_samples.csv")
    depth_b2d = pd.read_csv(TAB_DIR / "qc_bulk2scdiff_panel_umi_spread.csv")
    sens_b2s = pd.read_csv(TAB_DIR / "qc_bulk2sc_umi_cv_sensitivity.csv")
    pb_sum = pd.read_csv(TAB_DIR / "qc_pbisc_umi_depth_summary.csv").set_index("cohort")
    pb_assoc = pd.read_csv(TAB_DIR / "qc_pbisc_umi_target_association.csv")
    pb_runs = pd.read_csv(TAB_DIR / "qc_pbisc_covid_reference_depth_archive.csv").set_index("archive")
    matched_sum = pd.read_csv(TAB_DIR / "qc_matched_panel_umi_summary.csv")
    stage_meta = json.loads((CACHE_DIR / "qc_scsemi_export_stages.json").read_text(encoding="utf-8"))

    COH_LAB = {"covid": "COVID-19", "sepsis": "Sepsis"}
    MODELS = {"PBISC": "PBiSC", "Bulk2SC": "Bulk2SC", "bulk2scDiff_cal": "bulk2scDiff (cal)"}
    right_ecdf = 1000 * np.ceil(common_samp.median_umi.max() / 1000)

    ecdf_specs = [
        (0, "sepsis", "Real & scSemiProfiler", ("Real", "scSemiProfiler"), "a"),
        (1, "covid", "Real & scSemiProfiler", ("Real", "scSemiProfiler"), "b"),
        (2, "sepsis", "K4000 models", tuple(MODELS), "c"),
        (3, "covid", "K4000 models", tuple(MODELS), "d"),
    ]
    lbl_map = {"Real": "Real", "scSemiProfiler": "scSemi", **MODELS}
    for col_i, coh, name, src_set, let in ecdf_specs:
        ax = fig.add_subplot(gs[0, col_i])
        info = overlap.loc[coh]
        for s, ls in zip(src_set, ["-", "--", "-."]):
            keep = (common_samp.cohort == coh) & (common_samp.source == s)
            x, ties = np.unique(common_samp.loc[keep, "median_umi"], return_counts=True)
            cv = common_sum.loc[(common_sum.cohort == coh) & (common_sum.source == s), "cv"].iat[0]
            ax.step(np.r_[0, x, right_ecdf], np.r_[0, np.cumsum(ties) / ties.sum(), 1], where="post",
                    color=SRC_COL[s], ls=ls, lw=2.5, label=f"{lbl_map[s]} ({cv:.2%})")
        n_s = int(info.real_scsemi_n_samples) if col_i < 2 else int(info.k4000_n_samples)
        p_title(ax, f"{COH_LAB[coh]} · {name}\n({n_s} samples, {int(info.n_panel_genes):,} genes)", size=10.2)
        p_label(ax, let, x=-0.20, y=1.08, size=14.5)
        ax.set(xlim=(0, right_ecdf), ylim=(0, 1.04), xlabel="Median panel UMI / sample")
        if col_i == 0:
            ax.set_ylabel("Samples (%)")
        ax.xaxis.set_major_locator(MultipleLocator(1000))
        ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        ax.yaxis.set_major_locator(MultipleLocator(0.5))
        ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0, symbol=""))
        ax.legend(loc="lower right", fontsize=8.3, handlelength=1.4)

    # Row 1: e & f
    ax_e = fig.add_subplot(gs[1, :2])
    n_rep = int(pb_assoc["n_repeats"].iloc[0]) if "n_repeats" in pb_assoc.columns else 20
    y_e = np.arange(len(pb_assoc))
    for key, lab, shift, col in [
        ("depth_only_oof_r2", "Assigned reads only", -0.16, PALETTE["gray_1"]),
        ("expression_pcs_oof_r2", "Normalized bulk expression", 0.16, PALETTE["blue_main"]),
    ]:
        vals = pb_assoc[key]
        lo, hi = pb_assoc[f"{key}_min"], pb_assoc[f"{key}_max"]
        ax_e.barh(y_e + shift, vals, height=0.27, color=col, edgecolor="black", lw=1.3, label=lab,
                  xerr=np.vstack([vals - lo, hi - vals]), error_kw=dict(ecolor="black", elinewidth=1.4, capsize=3.0))
        for val, yy, l_, h_ in zip(vals, y_e + shift, lo, hi):
            xp = (h_ + 0.025) if val > 0 else (l_ - 0.025)
            ax_e.text(xp, yy, f"{val:.2f}".replace("-", "−"), va="center", ha="left" if val > 0 else "right", fontsize=10.2, fontweight="bold")
    ax_e.axvline(0, color="black", lw=1.3)
    ax_e.set(xlim=(-0.28, 0.96), ylim=(1.48, -0.78), xlabel=f"Donor-held-out $R^2$ (median, range of {n_rep} seeded 5-fold splits)")
    ax_e.set_yticks(y_e, [COH_LAB[c] for c in pb_assoc.cohort], fontweight="bold")
    ax_e.xaxis.set_major_locator(MultipleLocator(0.25))
    p_title(ax_e, "PBiSC · bulk features predicting generated sample UMI depth", size=11.4)
    p_label(ax_e, "e", x=-0.11, y=1.06, size=14.5)
    ax_e.legend(loc="upper right", ncol=2, fontsize=9.4)

    ax_f = fig.add_subplot(gs[1, 2:])
    sc_keys = ["cv_observed", "cv_composition_only", "cv_fixed_composition"]
    y_f = np.arange(len(sc_keys))
    for coh, offs, col in [("covid", -0.15, PALETTE["blue_secondary"]), ("sepsis", 0.15, PALETTE["blue_main"])]:
        vals = pb_sum.loc[coh, sc_keys].to_numpy(float) * 100
        ax_f.barh(y_f + offs, vals, height=0.26, color=col, edgecolor="black", lw=1.3, label=COH_LAB[coh])
        for v, yy in zip(vals, y_f + offs):
            ax_f.text(v + 0.35, yy, f"{v:.2f}%", va="center", fontsize=10.0, fontweight="bold")
    ax_f.set(xlim=(0, 18.8), ylim=(2.5, -0.78), xlabel="CV of sample-median panel UMI (%)")
    ax_f.set_yticks(y_f, ["Observed", "Composition only", "Fixed composition"], fontweight="bold")
    ax_f.xaxis.set_major_locator(MultipleLocator(5))
    p_title(ax_f, "PBiSC · sample UMI CV sensitivity to cell-type composition", size=11.4)
    p_label(ax_f, "f", x=-0.16, y=1.06, size=14.5)
    ax_f.legend(loc="upper right", ncol=2, fontsize=9.4)

    # Row 2: g & h
    ax_g = fig.add_subplot(gs[2, :2])
    cols_v = [PALETTE["violet_light"], PALETTE["violet"]]
    for y_i, (_, row) in enumerate(depth_b2d.iterrows()):
        ax_g.hlines(y_i - 0.12, row.cell_p01, row.cell_p99, color=cols_v[0], lw=6.0)
        ax_g.hlines(y_i + 0.12, row.median_min, row.median_max, color=cols_v[1], lw=3.2)
        ax_g.scatter(row.cell_median, y_i - 0.12, marker="o", facecolor=cols_v[0], edgecolor="black", lw=1.1, s=50, zorder=4)
        ax_g.scatter(row.median_of_sample_medians, y_i + 0.12, marker="D", facecolor=cols_v[1], edgecolor="black", lw=1.0, s=36, zorder=4)
    left_v = 200 * np.floor(depth_b2d.cell_p01.min() / 200)
    right_v = 200 * (np.ceil(depth_b2d.cell_p99.max() / 200) + 1)
    ax_g.set(xlabel="Panel UMI", ylim=(1.45, -0.74), xlim=(left_v, right_v))
    ax_g.set_yticks(range(len(depth_b2d)), [COH_LAB[c] for c in depth_b2d.cohort], fontweight="bold")
    ax_g.xaxis.set_major_locator(MultipleLocator(400))
    ax_g.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    p_title(ax_g, "bulk2scDiff (cal) · near-constant sample UMI scale", size=11.4)
    p_label(ax_g, "g", x=-0.11, y=1.06, size=14.5)
    ax_g.legend(handles=[
        Line2D([0], [0], marker="o", color=cols_v[0], mec="black", lw=4.5, label="Cells (P1–P99)"),
        Line2D([0], [0], marker="D", color=cols_v[1], mec="black", lw=3.0, label="Sample medians (range)"),
    ], loc="upper right", ncol=2, fontsize=9.2)

    ax_h = fig.add_subplot(gs[2, 2:])
    sc_b2s = ["observed", "composition_only", "fixed_composition"]
    for offs, coh in [(-0.15, "covid"), (0.15, "sepsis")]:
        d_s = sens_b2s[sens_b2s.cohort == coh].set_index("scenario")
        lvls = np.arange(len(sc_b2s)) + offs
        vals = 100 * d_s.loc[sc_b2s, "cv"].to_numpy()
        col = PALETTE["red_2"] if coh == "covid" else PALETTE["red_strong"]
        ax_h.barh(lvls, vals, height=0.26, color=col, edgecolor="black", lw=1.3, label=COH_LAB[coh])
        for yy, v in zip(lvls, vals):
            ax_h.text(v + 0.35, yy, f"{v:.2f}%", fontsize=10.0, va="center", fontweight="bold")
    ax_h.set(xlabel="CV of sample-median panel UMI (%)", xlim=(0, 18.8), ylim=(2.5, -0.78))
    ax_h.set_yticks(range(3), ["Observed", "Composition only", "Fixed composition"], fontweight="bold")
    ax_h.xaxis.set_major_locator(MultipleLocator(5))
    p_title(ax_h, "Bulk2SC · sample UMI CV sensitivity to cell-type composition", size=11.4)
    p_label(ax_h, "h", x=-0.16, y=1.06, size=14.5)
    ax_h.legend(loc="upper right", ncol=2, fontsize=9.4)

    # Row 3: i, j, k, l
    earlier = pb_runs.loc["earlier_ceiling_d0"]
    latest = pb_runs.loc["latest_ceiling_d1"]
    legacy = pb_runs.loc[["legacy_k4000_poisson_d0", "legacy_target_bulk_x256_floor_d0"]]

    ax_i = fig.add_subplot(gs[3, 0])
    cats = np.arange(2)
    for row, offs, name, col in [(earlier, -0.18, "Earlier D0", PALETTE["gray_1"]), (latest, 0.18, "Latest D1", PALETTE["blue_main"])]:
        bars = ax_i.bar(cats + offs, [row.cv_pct, row.cv_both_ceiling_eligible_pct], width=0.33, label=name, color=col, edgecolor="black", lw=1.3)
        ax_i.bar_label(bars, fmt="%.2f%%", padding=4, fontsize=9.0, fontweight="bold")
    ax_i.set_xticks(cats, [f"All {int(earlier.n_samples)}", f"Eligible both\n(n={int(earlier.n_both_ceiling_eligible)})"], fontweight="bold")
    ax_i.set_ylabel("CV of sample median UMI (%)")
    ax_i.set_ylim(0, 36); ax_i.yaxis.set_major_locator(MultipleLocator(10))
    ax_i.legend(loc="upper left", ncol=2, fontsize=8.4)
    p_title(ax_i, "PBiSC COVID · ceiling runs", size=10.6)
    p_label(ax_i, "i", x=-0.20, y=1.06, size=14.5)

    ax_j = fig.add_subplot(gs[3, 1])
    bars = ax_j.bar(cats, legacy.cv_pct, width=0.52, color=[PALETTE["gray_1"], PALETTE["violet"]], edgecolor="black", lw=1.3)
    ax_j.bar_label(bars, fmt="%.2f%%", padding=4, fontsize=9.2, fontweight="bold")
    ax_j.set_xticks(cats, ["Poisson", "Target bulk ×256\n+ floor"], fontweight="bold")
    ax_j.set_ylim(0, 36); ax_j.yaxis.set_major_locator(MultipleLocator(10))
    ax_j.text(0.03, 0.95, f"Same {int(earlier.n_samples)} target samples", transform=ax_j.transAxes, va="top", fontsize=8.8, color="#4D4D4D")
    p_title(ax_j, "PBiSC · legacy checkpoint", size=10.6)
    p_label(ax_j, "j", x=-0.20, y=1.06, size=14.5)

    saved_sc = matched_sum[matched_sum.source.eq("scSemiProfiler")].set_index("cohort")
    for idx_k, (coh, col, let) in enumerate([("covid", PALETTE["teal"], "k"), ("sepsis", PALETTE["blue_main"], "l")]):
        ax_k = fig.add_subplot(gs[3, 2 + idx_k])
        row = saved_sc.loc[coh]
        st = stage_meta[coh]
        mapped = float(st["mapped_expected_cv_pct"])
        vals = [0.0, mapped, 100 * row.cv]
        bars = ax_k.bar(np.arange(3), vals, width=0.56, color=[PALETTE["neutral"], PALETTE["gray_1"], col], edgecolor="black", lw=1.3)
        ax_k.bar_label(bars, labels=["≈0", "≈0" if mapped == 0 else f"{mapped:.3f}", f"{vals[-1]:.3f}"], padding=4, fontsize=9.0, fontweight="bold")
        ax_k.set_xticks(np.arange(3), ["Export\nexpected", "Panel map\nexpected", "Poisson\nstored"], fontsize=8.8, fontweight="bold")
        ax_k.set_ylim(0, 4.7); ax_k.yaxis.set_major_locator(MultipleLocator(1))
        if idx_k == 0:
            ax_k.set_ylabel("CV of sample median UMI (%)")
        ax_k.text(0.03, 0.95, f"{int(row.n_samples)} samples · exp UMI {int(st['export_expected_umi']):,}",
                  transform=ax_k.transAxes, va="top", fontsize=8.2, color="#4D4D4D")
        p_title(ax_k, f"scSemi · {COH_LAB[coh]}", size=10.6)
        p_label(ax_k, let, x=-0.20, y=1.06, size=14.5)

    fig.text(0.075, 0.978, "Supplementary Figure 8. Sample-level UMI depth variation across shared gene panels and generator-specific mechanisms",
             fontsize=14.4, fontweight="bold", ha="left", va="top", color="black")
    fig.text(0.075, 0.012,
             "a-d: Empirical CDFs of sample-median panel UMI on cohort-specific shared gene panels (five-source exact sample overlap = 0; K4000 = PBiSC, Bulk2SC, bulk2scDiff). e-l: Mechanistic decomposition of sample-level depth variation in PBiSC, bulk2scDiff, Bulk2SC, and scSemiProfiler.",
             fontsize=8.6, color="#4D4D4D")
    return finalize_figure(fig, Path(out_dir) / "SuppFig8_Sample_UMI_Depth_Variation_Audit", formats=formats)


# ===========================================================================
# SUPP FIG 9: Comparator Failure-Mode Mechanisms (STRICT fig4papers STYLE)
# ===========================================================================
def build_supp9(out_dir=DEFAULT_OUT_DIR, formats=("png", "pdf", "svg")):
    apply_publication_style(FigureStyle(font_size=11.4, axes_linewidth=2.2))
    fig, axes = plt.subplots(2, 2, figsize=(18.0, 10.6))
    plt.subplots_adjust(wspace=0.30, hspace=0.60, top=0.865, bottom=0.105, left=0.078, right=0.98)

    # Panel a: HSPC chunk bistability
    ax = axes[0, 0]
    df_h = pd.read_csv(TAB_DIR / "qc_hspc_chunk_bistability_covid.csv")
    short_labs = df_h["chunk"].tolist()
    pb_arr = df_h["PBISC_HSPC_pct"].to_numpy(float)
    b2_arr = df_h["Bulk2SC_HSPC_pct"].to_numpy(float)
    lo_b2, hi_b2 = b2_arr[b2_arr < 0.1], b2_arr[b2_arr >= 0.1]
    x = np.arange(len(short_labs)); bw = 0.36
    ax.bar(x - bw / 2, pb_arr, width=bw, color=SRC_COL["PBISC"], edgecolor="black", lw=1.35,
           label=f"PBiSC ({pb_arr.min():.2f}–{pb_arr.max():.2f}%, stable)")
    ax.bar(x + bw / 2, b2_arr, width=bw, color=SRC_COL["Bulk2SC"], edgecolor="black", lw=1.35,
           label=f"Bulk2SC (bistable: {lo_b2.min():.2f}–{lo_b2.max():.2f}% vs {hi_b2.min():.2f}–{hi_b2.max():.2f}%)")
    for xi, v in zip(x + bw / 2, b2_arr):
        if v < 0.1:
            ax.text(xi + 0.04, v + 0.045, f"{v:.2f}%", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color=SRC_COL["Bulk2SC"])
    ax.set_xticks(x); ax.set_xticklabels(short_labs, fontsize=9.8, fontweight="bold")
    ax.set_xlabel("Independent Harmony annotation chunk (COVID-19, ~60k cells each)")
    ax.set_ylabel("HSPC-assigned (%)")
    ax.set_ylim(0, 1.44); ax.set_yticks([0.0, 0.4, 0.8, 1.2])
    p_title(ax, "COVID-19 · HSPC fraction across 11 Harmony chunks", size=12.0, pad=28)
    p_label(ax, "a", x=-0.12, y=1.18, size=15)
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.015), ncol=2, fontsize=9.0, handlelength=1.25, columnspacing=1.0, borderpad=0.1)

    # Panel b: Pre-Harmony identity
    ax = axes[0, 1]
    pre = json.loads((CACHE_DIR / "qc_hspc_preharmony_identity.json").read_text(encoding="utf-8"))
    pb_hspc = pre["PBISC"]["n_hspc"] / pre["PBISC"]["n_total"] * 100.0
    pb_other = 100.0 - pb_hspc
    b2_t = pre["Bulk2SC"]["n_t_cell"] / pre["Bulk2SC"]["n_total"] * 100.0
    b2_mono = pre["Bulk2SC"]["n_monocyte"] / pre["Bulk2SC"]["n_total"] * 100.0
    b2_other = 100.0 - b2_t - b2_mono
    h = 0.50
    ax.barh(1.0, pb_hspc, height=h, color=PALETTE["blue_main"], edgecolor="black", lw=1.3)
    ax.barh(1.0, pb_other, left=pb_hspc, height=h, color=PALETTE["neutral"], edgecolor="black", lw=1.3)
    ax.text(pb_hspc / 2, 1.0, f"HSPC  {pb_hspc:.1f}%", ha="center", va="center", fontsize=11.0, fontweight="bold", color="white")
    ax.text(pb_hspc + pb_other / 2, 1.0, f"{pb_other:.1f}%", ha="center", va="center", fontsize=9.4, color="#1A1A1A", fontweight="bold")
    ax.barh(0.0, b2_t, height=h, color=PALETTE["red_strong"], edgecolor="black", lw=1.3)
    ax.barh(0.0, b2_mono, left=b2_t, height=h, color=PALETTE["green_pub"], edgecolor="black", lw=1.3)
    ax.barh(0.0, b2_other, left=b2_t + b2_mono, height=h, color=PALETTE["neutral"], edgecolor="black", lw=1.3)
    ax.text(b2_t / 2, 0.0, f"T cell  {b2_t:.1f}%  (0.0% HSPC)", ha="center", va="center", fontsize=10.8, fontweight="bold", color="white")
    ax.text(b2_t + b2_mono / 2, 0.0, f"{b2_mono:.1f}%", ha="center", va="center", fontsize=8.4, color="white", fontweight="bold")
    ax.set_yticks([1.0, 0.0])
    ax.set_yticklabels([f"PBiSC\n(n={pre['PBISC']['n_total']:,})", f"Bulk2SC\n(n={pre['Bulk2SC']['n_total']:,})"], fontsize=10.4, fontweight="bold")
    ax.get_yticklabels()[0].set_color(PALETTE["blue_main"]); ax.get_yticklabels()[1].set_color(PALETTE["red_strong"])
    ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100]); ax.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax.set_xlabel("Pre-Harmony 30-NN identity in Real-A PCA space (%)")
    ax.set_ylim(-0.55, 1.55)
    p_title(ax, "COVID-19 · Pre-Harmony identity of Post-Harmony 'HSPC' cells", size=12.0, pad=28)
    p_label(ax, "b", x=-0.18, y=1.18, size=15)
    leg_b = [Patch(facecolor=PALETTE["blue_main"], edgecolor="black", lw=1.0, label="HSPC"),
             Patch(facecolor=PALETTE["red_strong"], edgecolor="black", lw=1.0, label="T cell"),
             Patch(facecolor=PALETTE["green_pub"], edgecolor="black", lw=1.0, label="Monocyte"),
             Patch(facecolor=PALETTE["neutral"], edgecolor="black", lw=1.0, label="Other")]
    ax.legend(handles=leg_b, loc="lower left", bbox_to_anchor=(0.0, 1.015), ncol=4, fontsize=9.4, handlelength=1.2, columnspacing=1.1, borderpad=0.1)

    # Panel c: bulk2scDiff calibrated vs measured vs PBiSC DEG r
    ax = axes[1, 0]
    deg = pd.read_csv(TAB_DIR / "fig5_deg_fidelity_5way.csv")
    groups = [("sepsis", "T cell", "Sep\nT"), ("sepsis", "B cell", "Sep\nB"),
              ("sepsis", "NK cell", "Sep\nNK"), ("sepsis", "Monocyte", "Sep\nMono"),
              ("covid", "T cell", "COV\nT"), ("covid", "B cell", "COV\nB"),
              ("covid", "NK cell", "COV\nNK"), ("covid", "Monocyte", "COV\nMono")]
    get_r = lambda s: [float(deg[(deg.cohort == c) & (deg.celltype == ct) & (deg.source == s)]["r"].iloc[0]) for c, ct, _ in groups]
    r_meas, r_cal, r_pb = get_r("bulk2scDiff_measured"), get_r("bulk2scDiff"), get_r("PBISC")
    x = np.arange(len(groups)); bw = 0.27
    ax.axhline(0.0, color="black", lw=1.2); ax.axvline(3.5, color="#BDBDBD", ls="--", lw=1.3)
    ax.bar(x - bw, r_meas, width=bw * 0.90, color=PALETTE["teal"], edgecolor="black", lw=1.2, hatch="///", label="bulk2scDiff (meas)")
    ax.bar(x, r_cal, width=bw * 0.90, color=PALETTE["violet"], edgecolor="black", lw=1.2, label="bulk2scDiff (cal)")
    ax.bar(x + bw, r_pb, width=bw * 0.90, color=PALETTE["blue_main"], edgecolor="black", lw=1.2, label="PBiSC (paired LoRA)")
    for xi, v in zip(x - bw, r_meas):
        ax.text(xi, v + (0.028 if v >= 0 else -0.028), f"{v:.2f}", ha="center", va="bottom" if v >= 0 else "top", fontsize=7.6, fontweight="bold", color="#245C64")
    for xi, v in zip(x, r_cal):
        ax.text(xi, v + 0.028, f"{v:.2f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#6B2F62")
    for xi, v in zip(x + bw, r_pb):
        ax.text(xi, v + 0.028, f"{v:.2f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=PALETTE["blue_main"])
    ax.set_xticks(x); ax.set_xticklabels([g[2] for g in groups], fontsize=9.8, fontweight="bold")
    ax.set_ylabel("Unpaired logFC r vs Real")
    ax.set_ylim(-0.20, 0.92); ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8])
    p_title(ax, "60k Welch DEG · calibration rescues Sepsis r, large gap to PBiSC remains", size=11.6, pad=28)
    p_label(ax, "c", x=-0.12, y=1.18, size=15)
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.015), ncol=3, fontsize=9.2, handlelength=1.3, columnspacing=1.0, borderpad=0.1)

    # Panel d: Gene-level calibration shifts
    ax = axes[1, 1]
    gm_s = pd.read_csv(TAB_DIR / "qc_gene_means_sepsis.csv").set_index("gene")
    gm_c = pd.read_csv(TAB_DIR / "qc_gene_means_covid.csv").set_index("gene")
    genes = ["HBB", "JCHAIN", "MZB1", "TXNDC5", "DERL3", "DDX3Y", "USP9Y", "RPS4Y1"]
    lfc_s = [float(np.log2((gm_s.loc[g, "bulk2scDiff_cal"] + 1e-4) / (gm_s.loc[g, "bulk2scDiff_measured"] + 1e-4))) for g in genes]
    lfc_c = [float(np.log2((gm_c.loc[g, "bulk2scDiff_cal"] + 1e-4) / (gm_c.loc[g, "bulk2scDiff_measured"] + 1e-4))) for g in genes]
    y = np.arange(len(genes))[::-1]; bh = 0.36
    ax.axvline(0.0, color="black", lw=1.3); ax.axhline(2.5, color="#BDBDBD", ls="--", lw=1.2)
    ax.barh(y + bh / 2, lfc_s, height=bh, color=PALETTE["violet"], edgecolor="black", lw=1.2, label="Sepsis (cal / meas)")
    ax.barh(y - bh / 2, lfc_c, height=bh, color=PALETTE["teal"], edgecolor="black", lw=1.2, label="COVID-19 (cal / meas)")
    for yi, vs, vc in zip(y, lfc_s, lfc_c):
        ax.text(vs + (0.14 if vs >= 0 else -0.14), yi + bh / 2, f"{vs:+.2f}", ha="left" if vs >= 0 else "right", va="center", fontsize=8.4, fontweight="bold", color="#6B2F62")
        ax.text(vc + (0.14 if vc >= 0 else -0.14), yi - bh / 2, f"{vc:+.2f}", ha="left" if vc >= 0 else "right", va="center", fontsize=8.4, fontweight="bold", color="#245C64")
    ax.text(5.75, 5.2, "Plasma / Erythroid\nscale rescue", ha="right", va="center", fontsize=9.4, fontweight="bold", color="#3A4F63", style="italic")
    ax.text(5.75, 1.0, "5-donor Y-chr\nover-shift (drift)", ha="right", va="center", fontsize=9.4, fontweight="bold", color=PALETTE["red_strong"], style="italic")
    ax.set_yticks(y); ax.set_yticklabels(genes, fontsize=10.2, style="italic", fontweight="bold")
    ax.set_xlim(-3.6, 6.0)
    ax.set_xlabel(r"$\log_2$ (bulk2scDiff calibrated / measured mean UMI)")
    p_title(ax, "bulk2scDiff · Ig/HBB scale rescue vs 5-donor sex-gene drift", size=11.6, pad=28)
    p_label(ax, "d", x=-0.18, y=1.18, size=15)
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.015), ncol=2, fontsize=9.4, handlelength=1.3, columnspacing=1.0, borderpad=0.1)

    fig.text(0.078, 0.968, "Supplementary Figure 9. Comparator failure-mode mechanisms: Bulk2SC Harmony HSPC artifact and bulk2scDiff calibration trade-off",
             fontsize=14.0, fontweight="bold", ha="left", va="top", color="black")
    fig.text(0.078, 0.015,
             f"a-b: Post-Harmony HSPC assignment in Bulk2SC is bistable across ~60k Harmony chunks and consists predominantly of pre-Harmony T cells ({b2_t:.1f}%, 0.0% HSPC), whereas PBiSC is stable and {pb_hspc:.1f}% true HSPC pre-Harmony. c-d: Gene-wise calibration in bulk2scDiff rescues Sepsis plasma/erythroid scale but introduces 5-donor Y-chromosome drift.",
             fontsize=8.8, color="#4D4D4D")
    return finalize_figure(fig, Path(out_dir) / "SuppFig9_Comparator_Failure_Mode_Mechanisms", formats=formats)


# ---------------------------------------------------------------------------
# Dispatcher
# ---------------------------------------------------------------------------
BUILDERS = {
    "fig5": lambda out, fmts: build_figure5(out, fmts),
    "fig6": lambda out, fmts: build_figure6(out, fmts),
    "supp1": lambda out, fmts: build_supp1(out, fmts),
    "supp2": lambda out, fmts: build_supp2(out, fmts),
    "supp3": lambda out, fmts: build_supp_deg_cohort("sepsis", 3, out, fmts),
    "supp4": lambda out, fmts: build_supp_deg_cohort("covid", 4, out, fmts),
    "supp5": lambda out, fmts: build_supp5(out, fmts),
    "supp6": lambda out, fmts: build_supp6(out, fmts),
    "supp7": lambda out, fmts: build_supp7(out, fmts),
    "supp8": lambda out, fmts: build_supp8(out, fmts),
    "supp9": lambda out, fmts: build_supp9(out, fmts),
}


def render_all_unified(out_dir=DEFAULT_OUT_DIR, formats=("png", "pdf", "svg"), keys=None):
    saved_all = []
    for key in (keys if keys is not None else list(BUILDERS.keys())):
        saved, _ = BUILDERS[key](out_dir, formats)
        saved_all.extend(saved)
    return saved_all


def main():
    parser = argparse.ArgumentParser(description="Build fig4papers-compliant unified Figure 5, Figure 6, and Supplementary Figures 1-9.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--only", nargs="+", choices=list(BUILDERS.keys()), default=list(BUILDERS.keys()))
    parser.add_argument("--formats", nargs="+", default=["png", "pdf", "svg"])
    args = parser.parse_args()

    t0 = time.time()
    total = 0
    total_collisions = 0
    for key in args.only:
        ts = time.time()
        saved, cols = BUILDERS[key](args.out_dir, tuple(args.formats))
        total += len(saved)
        total_collisions += len(cols)
        print(f"[OK] {key:6s} -> {saved[0].name} ({len(saved)} files, {time.time() - ts:.1f}s) | overlap_audit={len(cols)}")
        for c in cols[:8]:
            print(f"       OVERLAP dx={c[0]}px dy={c[1]}px : [{c[2]}] '{c[3]}' <-> [{c[4]}] '{c[5]}'")
    print(f"Done: {total} files written to {args.out_dir} in {time.time() - t0:.1f}s | total_overlaps={total_collisions}")


if __name__ == "__main__":
    main()
