"""Render the common-panel depth audit for bulk2scDiff and Bulk2SC."""

import h5py
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, StrMethodFormatter

from common_panel_umi import COMPARATORS, SAMPLES
from matched_panel_umi import COHORT_LABELS, INTEGRATION, OUT_ROOT, column, matched_real_counts
from style_5way import FigureStyle, PALETTE, SRC_COL, apply_publication_style, finalize_figure, panel_label, panel_title, plt


DEPTH_TABLE = OUT_ROOT / "tables/qc_bulk2scdiff_panel_umi_spread.csv"
REWEIGHT_TABLE = OUT_ROOT / "tables/qc_bulk2sc_umi_cv_sensitivity.csv"
FIGURE = OUT_ROOT / "figures/QC_Fig5_Comparator_UMI_DepthVariation"


def cv(values):
    return np.std(values, ddof=1) / np.mean(values)


def common_gene_ids(cohort):
    with h5py.File(INTEGRATION / f"three_model_20261022/data/{cohort}_scsemi.h5ad") as h5, np.load(
        INTEGRATION / f"scsemi_eval_20261022/stage_{cohort}/scsemi.npz",
    ) as export:
        symbols = column(h5, "var/gene")
        ids = pd.Series(export["gene_ids"], index=export["gene_symbols"])
        return ids[~ids.index.duplicated()].reindex(symbols).to_numpy()


def read_umi(cohort, method, gene_ids):
    dataset = {"covid": "imperial_eskd", "sepsis": "ye2026_sepsis"}[cohort]
    path = COMPARATORS / dataset / f"{method}_{dataset}_fig5ref_K4000.h5ad"
    with h5py.File(path) as h5:
        samples = column(h5, "obs/sample_id")
        mask = pd.Index(column(h5, "var/gene_id")).isin(gene_ids)
        assert mask.sum() == len(gene_ids)
        depths = matched_real_counts(h5, np.ones(len(samples), bool), {"umi": mask})["umi"]
    return pd.DataFrame({"sample_id": samples, "umi": depths})


def median_depth_check(cells, expected):
    medians = cells.groupby("sample_id").umi.median()
    np.testing.assert_array_equal(medians.index, expected.index)
    np.testing.assert_array_equal(medians, expected)
    return medians


def bulk2sc_sensitivity(cells, cohort, medians):
    labels = pd.read_csv(OUT_ROOT / f"annotated/cell_labels_bulk2sc_{cohort}.csv.gz",
                         usecols=["row_index", "sample_id", "celltype_broad"]).sort_values("row_index")
    np.testing.assert_array_equal(labels.row_index, np.arange(len(cells)))
    np.testing.assert_array_equal(labels.sample_id, cells.sample_id)
    sample = labels.sample_id.astype("category").cat
    cell_type = labels.celltype_broad.astype("category").cat
    n_samples, n_types = len(sample.categories), len(cell_type.categories)
    # Collapse the far tail above 6,000; the medians used below must stay below that bin.
    n_umi_bins = 6001
    umi = np.minimum(cells.umi.to_numpy(int), n_umi_bins - 1)
    group = sample.codes.to_numpy(dtype=np.int64) * n_types + cell_type.codes.to_numpy(dtype=np.int64)
    hist = np.bincount(group * n_umi_bins + umi, minlength=n_samples * n_types * n_umi_bins)
    hist = hist.reshape(n_samples, n_types, n_umi_bins)
    counts = hist.sum(axis=-1)
    fractions = counts / counts.sum(axis=1, keepdims=True)

    pooled = hist.sum(axis=0)[None, :, :] - hist
    pooled_cdf = pooled.cumsum(axis=-1) / np.maximum(1, pooled.sum(axis=-1, keepdims=True))
    composition_only = ((fractions[..., None] * pooled_cdf).sum(axis=1) >= 0.5).argmax(axis=1)
    sample_cdf = hist.cumsum(axis=-1) / np.maximum(1, counts[..., None])
    sample_cdf = np.where(counts[..., None] > 0, sample_cdf, pooled_cdf)
    cohort_weights = counts.sum(axis=0) / counts.sum()
    standardized = ((cohort_weights[None, :, None] * sample_cdf).sum(axis=1) >= 0.5).argmax(axis=1)
    assert max(composition_only.max(), standardized.max()) < n_umi_bins - 1

    mono = fractions[:, cell_type.categories.get_loc("Monocyte")]
    p05, p95 = np.percentile(mono, [5, 95])
    values = {
        "observed": cv(medians),
        "composition_only": cv(composition_only),
        "fixed_composition": cv(standardized),
        "trim_gt_50000": cv(cells.loc[cells.umi <= 50000].groupby("sample_id").umi.median()),
    }
    return [dict(cohort=cohort, scenario=key, cv=value, n_samples=n_samples,
                 monocyte_fraction_p05=p05, monocyte_fraction_p95=p95,
                 n_empty_sample_type_strata=int((counts == 0).sum())) for key, value in values.items()]


def plot_figure(depth, sensitivity):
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
        b.barh(levels, values, height=0.26, color=color, edgecolor="#4D4D4D", linewidth=0.65,
               label=COHORT_LABELS[cohort])
        for y, value in zip(levels, values):
            b.text(value + 0.3, y, f"{value:.2f}%", fontsize=11, va="center")
    b.set(xlabel="CV of sample-median panel UMI (%)", xlim=(0, 17.5), ylim=(2.5, -0.68))
    b.set_yticks(range(len(ylabels)), ylabels, fontsize=12)
    b.xaxis.set_major_locator(MultipleLocator(5))
    b.legend(loc="upper right", ncol=2, fontsize=11, borderaxespad=0.25)
    fig.tight_layout(pad=1.1, h_pad=1.45)
    finalize_figure(fig, FIGURE)


def main():
    samples = pd.read_csv(SAMPLES).set_index("sample_id").sort_index()
    depths, sensitivity = [], []
    for cohort in COHORT_LABELS:
        ids = common_gene_ids(cohort)
        print(f"{cohort}: summing bulk2scDiff counts on {len(ids):,} genes", flush=True)
        diff = read_umi(cohort, "bulk2scdiff_cal", ids)
        expected = samples[(samples.cohort == cohort) & (samples.source == "bulk2scDiff_cal")].median_umi
        diff_medians = median_depth_check(diff, expected)
        p01, median, p99 = np.percentile(diff.umi, [1, 50, 99])
        depths.append(dict(cohort=cohort, n_samples=len(diff_medians), n_cells=len(diff), n_genes=len(ids),
                           cell_p01=p01, cell_median=median, cell_p99=p99, median_min=diff_medians.min(),
                           median_of_sample_medians=diff_medians.median(), median_max=diff_medians.max(),
                           sample_median_cv=cv(diff_medians)))
        print(f"{cohort}: summing Bulk2SC counts on {len(ids):,} genes", flush=True)
        bulk = read_umi(cohort, "bulk2sc", ids)
        expected = samples[(samples.cohort == cohort) & (samples.source == "Bulk2SC")].median_umi
        sensitivity.extend(bulk2sc_sensitivity(bulk, cohort, median_depth_check(bulk, expected)))
    depth_df = pd.DataFrame(depths)
    sensitivity_df = pd.DataFrame(sensitivity)
    depth_df.to_csv(DEPTH_TABLE, index=False)
    sensitivity_df.to_csv(REWEIGHT_TABLE, index=False)
    plot_figure(depth_df, sensitivity_df)


if __name__ == "__main__":
    main()
