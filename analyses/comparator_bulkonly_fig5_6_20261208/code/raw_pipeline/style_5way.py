"""Shared publication figure style for 5-way comparison (Real, PBISC, scSemiProfiler, Bulk2SC, bulk2scDiff).
Follows F:/PBISC/.scientific-figure-making/SKILL.md, design-theory.md, and api.md.
"""
import logging
from dataclasses import dataclass
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

PALETTE = {
    "blue_main": "#0F4D92",
    "blue_secondary": "#3775BA",
    "green_1": "#DDF3DE",
    "green_2": "#AADCA9",
    "green_3": "#8BCF8B",
    "green_strong": "#1E8E68",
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
    "magenta": "#EA84DD",
}

# Canonical 5-way source ordering and semantic colors
SOURCES_5 = ["Real", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]
SOURCES_5B = ["Real B", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]
GEN_SOURCES_4 = ["PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]

SRC_COL = {
    "Real": "#595959",
    "Real A": "#595959",
    "Real B": "#595959",
    "PBISC": "#0F4D92",
    "scSemiProfiler": "#1E8E68",
    "Bulk2SC": "#B64342",
    "bulk2scDiff": "#9A4D8E",
    "bulk2scDiff_cal": "#9A4D8E",
    "bulk2scDiff (cal)": "#9A4D8E",
    "bulk2scDiff_measured": "#42949E",
    "bulk2scDiff (meas)": "#42949E",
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

# Matching Fig 5 broad six-type colors
CT6_ORDER = ["T cell", "B cell", "Monocyte", "NK cell", "DC", "Other"]
CT6_SHORT = {"T cell": "T", "B cell": "B", "Monocyte": "Mono", "NK cell": "NK", "DC": "DC", "Other": "Other"}
CT6_COL = {
    "T cell": "#4C6E91",
    "B cell": "#C98A4B",
    "Monocyte": "#5E8C6A",
    "NK cell": "#8FB0CF",
    "DC": "#A8C79C",
    "Other": "#9A9A9A",
}

CT4_ORDER = ["T cell", "B cell", "Monocyte", "NK cell"]


@dataclass(frozen=True)
class FigureStyle:
    font_size: int = 12
    axes_linewidth: float = 1.6
    font_family: tuple = ("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans", "sans-serif")


def apply_publication_style(style: FigureStyle = FigureStyle()):
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": list(style.font_family),
        "font.size": style.font_size,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": style.axes_linewidth,
        "xtick.major.width": style.axes_linewidth * 0.85,
        "ytick.major.width": style.axes_linewidth * 0.85,
        "xtick.major.size": 4.2,
        "ytick.major.size": 4.2,
        "legend.frameon": False,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.titlesize": style.font_size + 1,
        "axes.labelsize": style.font_size,
        "legend.fontsize": style.font_size - 1.5,
        "xtick.labelsize": style.font_size - 1.2,
        "ytick.labelsize": style.font_size - 1.2,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    })


def panel_label(ax, letter, x=-0.12, y=1.06, size=16):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=size, fontweight="bold", va="bottom", ha="left", color="black")


def panel_title(ax, text, size=12.5, pad=7):
    ax.set_title(text, loc="left", fontsize=size, fontweight="bold", pad=pad, color=PALETTE["gray_3"])


def finalize_figure(fig, out_path, formats=("png", "pdf", "svg"), dpi=300, close=True, pad=0.14):
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    saved = []
    for fmt in formats:
        p = out.with_suffix("." + fmt)
        fig.savefig(p, dpi=dpi, bbox_inches="tight", pad_inches=pad)
        if fmt == "svg":
            txt = p.read_text(encoding="utf-8")
            p.write_text(txt.replace("Liberation Sans", "Arial"), encoding="utf-8")
        saved.append(p)
    if close:
        plt.close(fig)
    return saved
