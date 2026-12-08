"""Compare Real and scSemiProfiler using identical samples and stored gene panels."""

from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from matplotlib.ticker import MultipleLocator, PercentFormatter, StrMethodFormatter

from style_5way import (
    FigureStyle, SRC_COL, apply_publication_style, finalize_figure, panel_label,
    panel_title, plt,
)


OUT_ROOT = Path(__file__).resolve().parents[1]
ROOT = OUT_ROOT.parent
ANALYSIS = ROOT / "bulkonly_lora5_20261006/analysis"
INTEGRATION = ANALYSIS / "integration_report_20261012"
SEPSIS_RAW = ANALYSIS / "original_scRNA/sepsis_GSE279452_full/sepsis_GSE279452_recap.h5ad"
COHORTS = {
    "covid": (
        ANALYSIS / "original_scRNA/covid_eskd/eskd_covid19_recap.h5ad",
        ROOT / "20261104 New reference dataset/imperial_eskd_newref_ceiling.h5ad",
    ),
    "sepsis": (SEPSIS_RAW, ROOT / "NewLora/ye2026_sepsis_draw1_K4000_ceiling.h5ad"),
}
SAMPLE_TABLE = OUT_ROOT / "tables/qc_matched_panel_umi_samples.csv"
SUMMARY_TABLE = OUT_ROOT / "tables/qc_matched_panel_umi_summary.csv"
COHORT_LABELS = {"covid": "COVID-19", "sepsis": "Sepsis"}
UMI_COLUMNS = {
    "Real": "real_same_panel_median_umi",
    "Real QC panel": "real_qc_panel_median_umi",
    "scSemiProfiler": "scsemi_median_umi",
}


def column(handle, key):
    node = handle[key]
    if isinstance(node, h5py.Group):
        codes = node["codes"][:]
        if (codes < 0).any():
            raise ValueError(f"Missing categorical values in {key}")
        categories = node["categories"]
        return (categories.asstr()[:] if categories.dtype.kind in "SO" else categories[:])[codes]
    return node.asstr()[:] if node.dtype.kind in "SO" else node[:]


def matched_real_counts(raw, keep, panel_masks):
    """Sum raw CSR counts over both panels without materializing the count matrix."""
    offsets = raw["X/indptr"][:]
    data = raw["X/data"]
    columns = raw["X/indices"]
    counts = {name: [] for name in panel_masks}
    for start in range(0, len(keep), 10000):
        end = min(start + 10000, len(keep))
        selected = keep[start:end]
        if not selected.any():
            continue
        row_edges = offsets[start:end + 1]
        lo, hi = row_edges[0], row_edges[-1]
        gene_index = columns[lo:hi]
        values = data[lo:hi]
        if np.any(values < 0) or (values.dtype.kind not in "iu" and not np.array_equal(values, np.floor(values))):
            raise ValueError("Expected nonnegative raw counts")
        for name, mask in panel_masks.items():
            cumsum = np.r_[0., np.cumsum(np.where(mask[gene_index], values, 0), dtype=np.float64)]
            counts[name].append(np.diff(cumsum[row_edges - lo])[selected])
    return {name: np.concatenate(parts) for name, parts in counts.items()}


def analyze_cohort(cohort):
    raw_path, pbisc_path = COHORTS[cohort]
    qc_npz = INTEGRATION / f"file_component_fig_20261018/_extract/real_{cohort}.npz"
    export_path = INTEGRATION / f"scsemi_eval_20261022/stage_{cohort}/scsemi.npz"
    scsemi_path = INTEGRATION / f"three_model_20261022/data/{cohort}_scsemi.h5ad"
    cache_path = ROOT / f"deliverables/manuscript_real_pbisc_scsemi_20261110/panels/{cohort}_Real_all_cell_panel_umi.npy"
    with h5py.File(scsemi_path) as sc, np.load(export_path) as export:
        sample_ids = column(sc, "obs/sample")
        stored_panel = column(sc, "var/gene")
        assert column(sc, "var/modeled").all() and pd.Index(stored_panel).is_unique
        np.testing.assert_array_equal(
            sample_ids, export["sample_ids"][export["bulk_index"][sc["obs/npz_row"][:]]],
        )
        generated = np.diff(np.r_[0., np.cumsum(sc["X/data"][:], dtype=np.float64)][sc["X/indptr"][:]])
        if cohort == "sepsis":
            export_ids = pd.Series(export["gene_ids"], index=export["gene_symbols"])
            stored_panel = export_ids[~export_ids.index.duplicated()].reindex(stored_panel).to_numpy()
            assert not pd.isna(stored_panel).any() and pd.Index(stored_panel).is_unique
    with np.load(OUT_ROOT / f"annotated/qc_umi_gpc_{cohort}.npz") as cache:
        np.testing.assert_array_equal(generated, cache["umi_scSemiProfiler"])

    with h5py.File(raw_path) as raw, h5py.File(pbisc_path) as pbisc, np.load(qc_npz, allow_pickle=True) as qc:
        pb_symbols = column(pbisc, "var/gene_symbol")
        pb_ids = column(pbisc, "var/gene_id")
        np.testing.assert_array_equal(pb_symbols, qc["gene_symbol"].astype(str))
        if cohort == "covid":
            sample = column(raw, "obs/sample_id")
            roster = pd.read_csv(INTEGRATION / "results/covid_roster187_local_ids.csv")["sample_id"]
            scope = pd.Index(sample).isin(roster)
            genes = pd.Index(column(raw, "var/_index"))
            with h5py.File(SEPSIS_RAW) as sepsis:
                bridge = dict(zip(column(sepsis, "var/gene_ids"), column(sepsis, "var/gene_symbol")))
            qc_panel = np.array([symbol if symbol in genes else bridge.get(gene, symbol)
                                 for symbol, gene in zip(pb_symbols, pb_ids)])
        else:
            sample = column(raw, "obs/sample")
            scope = (column(raw, "obs/age_group") == "adult") & column(raw, "obs/in_paper_scheme").astype(bool)
            genes = pd.Index(column(raw, "var/gene_ids"))
            qc_panel = pb_ids
        assert genes.is_unique and (genes.get_indexer(stored_panel) >= 0).all()
        masks = {
            "Real": genes.isin(stored_panel),
            "Real QC panel": genes.isin(qc_panel[qc["measured"].astype(bool)]),
        }
        keep = scope & pd.Index(sample).isin(sample_ids)
        sample_keys = np.unique(sample_ids)
        np.testing.assert_array_equal(np.unique(sample[keep]), sample_keys)
        assert scope.sum() == int(qc["n_scope"])
        print(f"{cohort}: {len(sample_keys)} matched samples, {keep.sum():,} Real cells", flush=True)
        observed = matched_real_counts(raw, keep, masks)
        full_qc = np.load(cache_path)
        np.testing.assert_array_equal(full_qc[np.searchsorted(np.flatnonzero(scope), qc["rows"])], qc["total_panel"])
        np.testing.assert_array_equal(observed["Real QC panel"], full_qc[keep[scope]])

    real_sample = sample[keep]
    data = {"Real": observed["Real"], "Real QC panel": observed["Real QC panel"], "scSemiProfiler": generated}
    panels = {name: int(mask.sum()) for name, mask in masks.items()}
    panels["scSemiProfiler"] = len(stored_panel)
    samples = pd.DataFrame(index=pd.Index(sample_keys, name="sample_id"))
    samples["cohort"] = cohort
    summary = []
    for name, values in data.items():
        keys = sample_ids if name == "scSemiProfiler" else real_sample
        grouped = pd.Series(values).groupby(keys)
        medians = grouped.median()
        samples[UMI_COLUMNS[name]] = medians
        if name != "Real QC panel":
            samples["scsemi_n_cells" if name == "scSemiProfiler" else "real_n_cells"] = grouped.size()
        mean, sd = medians.mean(), medians.std(ddof=1)
        summary.append({
            "cohort": cohort, "source": name, "n_samples": len(medians),
            "n_cells": len(values), "n_panel_genes": panels[name],
            "median_min": medians.min(), "median_max": medians.max(),
            "median_mean": mean, "median_sd": sd, "cv": sd / mean,
        })
    assert not samples.isna().any().any()
    return samples.reset_index(), pd.DataFrame(summary)


def plot_matched_depth(ax, cohort, samples, summary, title_size=13):
    group = samples[samples["cohort"] == cohort]
    stats = summary[summary["cohort"] == cohort].set_index("source")
    right = 1000 * np.ceil(samples[[UMI_COLUMNS["Real"], UMI_COLUMNS["scSemiProfiler"]]].max().max() / 1000)
    for source, line in [("Real", "-"), ("scSemiProfiler", "--")]:
        x, counts = np.unique(group[UMI_COLUMNS[source]], return_counts=True)
        fraction = np.cumsum(counts) / len(group)
        ax.step(np.r_[0, x, right], np.r_[0, fraction, 1], where="post",
                color=SRC_COL[source], linestyle=line, lw=2.4,
                label=f"{source} (CV {stats.loc[source, 'cv']:.2%})")
    ax.set(xlim=(0, right), ylim=(0, 1.04), ylabel="Samples (%)")
    ax.xaxis.set_major_locator(MultipleLocator(1000))
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ax.yaxis.set_major_locator(MultipleLocator(.5))
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0, symbol=""))
    panel_title(ax, f"{COHORT_LABELS[cohort]} | {len(group)} samples, {int(stats.loc['Real', 'n_panel_genes']):,} genes", size=title_size)
    ax.legend(loc="lower right", fontsize=title_size - 1, handlelength=1.7)


def plot_matched_figure(samples, summary):
    apply_publication_style(FigureStyle(font_size=14, axes_linewidth=1.9))
    fig, axes = plt.subplots(2, 1, figsize=(7.6, 6.3), sharex=True)
    for ax, cohort, letter in zip(axes, COHORTS, "ab"):
        plot_matched_depth(ax, cohort, samples, summary, title_size=15)
        panel_label(ax, letter, x=-0.13, y=1.03, size=17)
    axes[-1].set_xlabel("Median panel UMI per sample")
    fig.tight_layout(pad=1.25, h_pad=1.55)
    finalize_figure(fig, OUT_ROOT / "figures/QC_Fig3_MatchedSample_PanelUMI")


def write_matched_tables():
    cell_summaries, metrics = zip(*(analyze_cohort(cohort) for cohort in COHORTS))
    samples = pd.concat(cell_summaries, ignore_index=True)
    summary = pd.concat(metrics, ignore_index=True)
    samples.to_csv(SAMPLE_TABLE, index=False)
    summary.to_csv(SUMMARY_TABLE, index=False)
    return samples, summary


def main():
    samples, summary = write_matched_tables()
    print(summary.to_string(index=False), flush=True)
    plot_matched_figure(samples, summary)


if __name__ == "__main__":
    main()
