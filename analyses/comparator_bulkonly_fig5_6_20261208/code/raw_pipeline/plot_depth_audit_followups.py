"""Plot the archived PBiSC run comparison and audited scSemiProfiler export stages."""

from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.ticker import MultipleLocator

from style_5way import FigureStyle, PALETTE, apply_publication_style, finalize_figure, panel_title, plt


ROOT = Path(__file__).resolve().parents[1]


def reference_depth():
    runs = pd.read_csv(ROOT / "tables/qc_pbisc_covid_reference_depth_archive.csv").set_index("archive")
    earlier = runs.loc["earlier_ceiling_d0"]
    latest = runs.loc["latest_ceiling_d1"]
    legacy = runs.loc[["legacy_k4000_poisson_d0", "legacy_target_bulk_x256_floor_d0"]]
    assert runs.n_samples.nunique() == runs.n_genes.nunique() == 1
    assert earlier.n_both_ceiling_eligible == latest.n_both_ceiling_eligible
    assert legacy.checkpoint_sha256.notna().all() and legacy.checkpoint_sha256.nunique() == 1

    fig, (ceiling, checkpoint) = plt.subplots(1, 2, sharey=True, figsize=(9.4, 4.0),
                                              gridspec_kw={"width_ratios": [1.25, 1]})
    categories = np.arange(2)
    for row, offset, name, color in [
        (earlier, -0.18, "Earlier D0", PALETTE["gray_1"]),
        (latest, 0.18, "Latest D1", PALETTE["blue_main"]),
    ]:
        bars = ceiling.bar(categories + offset, [row.cv_pct, row.cv_both_ceiling_eligible_pct],
                           width=0.33, label=name, color=color)
        ceiling.bar_label(bars, fmt="%.2f%%", padding=4, fontsize=11.5)
    ceiling.set_xticks(categories, [f"All {int(earlier.n_samples)}",
                                  f"Eligible in both\n(n = {int(earlier.n_both_ceiling_eligible)})"])
    ceiling.set_ylabel("CV of sample median panel UMI (%)")
    ceiling.legend(loc="upper left", ncol=2)
    panel_title(ceiling, "a   Ceiling runs", size=15)

    bars = checkpoint.bar(categories, legacy.cv_pct, width=0.57,
                          color=[PALETTE["gray_1"], PALETTE["violet"]])
    checkpoint.bar_label(bars, fmt="%.2f%%", padding=4, fontsize=11.5)
    checkpoint.set_xticks(categories, ["Poisson", "Target bulk ×256\n+ floor"])
    checkpoint.text(0.02, 0.96, f"Same {int(earlier.n_samples)} target samples",
                    transform=checkpoint.transAxes, va="top", fontsize=11, color=PALETTE["gray_2"])
    panel_title(checkpoint, "b   Same legacy checkpoint", size=15)
    ceiling.set_ylim(0, 34)
    ceiling.yaxis.set_major_locator(MultipleLocator(10))
    for ax in (ceiling, checkpoint):
        ax.tick_params(axis="x", length=0, pad=7)
    fig.tight_layout(pad=1.1, w_pad=2.4)
    finalize_figure(fig, ROOT / "figures/QC_Fig8_PBiSC_ReferenceDepth_Archive")


def scsemi_export_depth():
    saved = pd.read_csv(ROOT / "tables/qc_matched_panel_umi_summary.csv")
    saved = saved[saved.source.eq("scSemiProfiler")].set_index("cohort")
    # Pre-Poisson CVs and export scales are from the stage replay documented in the QC report.
    stages = (
        ("covid", "a   COVID-19", 1439, 0.0, PALETTE["teal"]),
        ("sepsis", "b   Sepsis", 1982, 3.214, PALETTE["blue_main"]),
    )
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(9.4, 4.05))
    x = np.arange(3)
    for ax, (cohort, title, expected, mapped, color) in zip(axes, stages):
        row = saved.loc[cohort]
        values = [0.0, mapped, 100 * row.cv]
        bars = ax.bar(x, values, width=0.57, color=[PALETTE["neutral"], PALETTE["gray_1"], color])
        ax.bar_label(bars, labels=["≈0", "≈0" if mapped == 0 else f"{mapped:.3f}", f"{values[-1]:.3f}"],
                     padding=4, fontsize=11.5)
        ax.set_xticks(x, ["Export\nexpected", "Panel mapping\nexpected", "Poisson\nstored"])
        ax.tick_params(axis="x", length=0, pad=7)
        ax.text(0.02, 0.96, f"{int(row.n_samples)} samples  |  Export expected UMI {expected:,}",
                transform=ax.transAxes, ha="left", va="top", fontsize=11, color=PALETTE["gray_2"])
        panel_title(ax, title, size=15)
    axes[0].set_ylabel("CV of sample median UMI (%)")
    axes[0].set_ylim(0, 4.45)
    axes[0].yaxis.set_major_locator(MultipleLocator(1))
    fig.tight_layout(pad=1.1, w_pad=2.4)
    finalize_figure(fig, ROOT / "figures/QC_Fig9_scSemiProfiler_ExportPanelPoisson")


if __name__ == "__main__":
    apply_publication_style(FigureStyle(font_size=12, axes_linewidth=1.7))
    reference_depth()
    scsemi_export_depth()
