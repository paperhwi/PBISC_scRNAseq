"""Audit five-source sample overlap and compare depth on shared stored genes."""

from contextlib import ExitStack

import h5py
import numpy as np
import pandas as pd
from matplotlib.ticker import MultipleLocator, PercentFormatter, StrMethodFormatter

from matched_panel_umi import (
    COHORTS, COHORT_LABELS, INTEGRATION, OUT_ROOT, ROOT, SAMPLE_TABLE, SUMMARY_TABLE,
    UMI_COLUMNS, column, matched_real_counts,
)
from style_5way import FigureStyle, SRC_COL, apply_publication_style, finalize_figure, panel_title, plt


COMPARATORS = ROOT / "comparator_bulkonly_20261206"
COVID_MAPPING = ROOT / (
    "HSPC_CD56brightNK_COVID_analysis_summary_20261116/29_Verified_OfficialR_Deconv_True11_20261120/"
    "data/table_s2_sample_1to1_mapping_362.csv"
)
MODELS = {"PBISC": "PBiSC", "Bulk2SC": "Bulk2SC", "bulk2scDiff_cal": "bulk2scDiff (cal)"}
FIGURE = OUT_ROOT / "figures/QC_Fig4_SharedGenePanel_SampleUMI"
OVERLAP = OUT_ROOT / "tables/qc_common_panel_umi_overlap.csv"
SUMMARY = OUT_ROOT / "tables/qc_common_panel_umi_summary.csv"
SAMPLES = OUT_ROOT / "tables/qc_common_panel_umi_samples.csv"


def audit_sample_overlap(cohort, real_scsemi_ids, gen_samples, pbisc, raw):
    if cohort == "sepsis":
        real_ids = column(raw, "obs/sample")
        real_gsm = column(raw, "obs/gsm")
        from_id = set(real_ids) & set(gen_samples) & set(real_scsemi_ids)
        observed_gsm = set(real_gsm[pd.Index(real_ids).isin(real_scsemi_ids)])
        from_gsm = observed_gsm & set(column(pbisc, "obs/gsm"))
        assert not from_id and not from_gsm
        return 0, "identical sample ID or GSM accession", 0

    mapping = pd.read_csv(COVID_MAPPING, usecols=["real_sc_sample_id", "pbisc_sample_id", "patient_id"])
    observed = mapping[mapping.real_sc_sample_id.isin(real_scsemi_ids)]
    generated = mapping[mapping.pbisc_sample_id.isin(gen_samples)]
    assert set(observed.real_sc_sample_id) == set(real_scsemi_ids)
    assert set(generated.pbisc_sample_id) == set(gen_samples)
    mapped_overlap = observed.pbisc_sample_id.isin(gen_samples).sum()

    # Confirm the published pairing rule on the current raw metadata and K4000 H5AD.
    real_id = column(raw, "obs/sample_id")
    real = pd.DataFrame({
        "sample": real_id,
        "donor": column(raw, "obs/patient_id"),
        "condition": pd.Series(column(raw, "obs/case_control")).map({
            "POSITIVE": "covid_positive", "NEGATIVE": "covid_negative", "RECOVERY": "recovery",
        }),
        "swab_day": pd.to_numeric(column(raw, "obs/days_since_posswab"), errors="coerce"),
    })
    real = real[real["sample"].isin(real_scsemi_ids)].drop_duplicates()
    gen = pd.DataFrame({
        "sample": gen_samples,
        "donor": column(pbisc, "obs/donor_id"),
        "condition": column(pbisc, "obs/condition"),
        "swab_day": pd.to_numeric(column(pbisc, "obs/time_from_first_positive_swab"), errors="coerce"),
    }).drop_duplicates()
    join_keys = ["donor", "condition", "swab_day"]
    same_day = real.dropna(subset=join_keys).merge(gen.dropna(subset=join_keys), on=join_keys)
    assert mapped_overlap == 0 and same_day.empty
    return 0, "verified visit crosswalk and exact donor/condition/swab day", len(set(real.donor) & set(gen.donor))


def collect_k4000(cohort, real_scsemi, pair_summary):
    raw_path, pbisc_path = COHORTS[cohort]
    dataset = {"covid": "imperial_eskd", "sepsis": "ye2026_sepsis"}[cohort]
    paths = {
        "PBISC": pbisc_path,
        "Bulk2SC": COMPARATORS / dataset / f"bulk2sc_{dataset}_fig5ref_K4000.h5ad",
        "bulk2scDiff_cal": COMPARATORS / dataset / f"bulk2scdiff_cal_{dataset}_fig5ref_K4000.h5ad",
    }
    paired = real_scsemi[real_scsemi.cohort == cohort]
    paired_stats = pair_summary[(pair_summary.cohort == cohort) & (pair_summary.source != "Real QC panel")]
    scope = paired_stats.set_index("source")
    with ExitStack() as stack:
        raw = stack.enter_context(h5py.File(raw_path))
        semi = stack.enter_context(h5py.File(INTEGRATION / f"three_model_20261022/data/{cohort}_scsemi.h5ad"))
        export = stack.enter_context(np.load(INTEGRATION / f"scsemi_eval_20261022/stage_{cohort}/scsemi.npz"))
        datasets = {source: stack.enter_context(h5py.File(path)) for source, path in paths.items()}
        pbisc = datasets["PBISC"]
        gen_samples = column(pbisc, "obs/sample_id")
        real_scsemi_ids = column(semi, "obs/sample")
        np.testing.assert_array_equal(np.unique(real_scsemi_ids), np.sort(paired.sample_id.unique()))
        n_five, method, n_shared_donors = audit_sample_overlap(cohort, real_scsemi_ids, gen_samples, pbisc, raw)
        assert not n_five and len(np.unique(gen_samples)) * 4000 == len(gen_samples)

        symbols = column(semi, "var/gene")
        assert column(semi, "var/modeled").all()
        ids = pd.Series(export["gene_ids"], index=export["gene_symbols"])
        ids = ids[~ids.index.duplicated()].reindex(symbols).to_numpy()
        assert len(set(ids)) == len(symbols) and not pd.isna(ids).any()
        measured = pd.Index(column(raw, "var/_index" if cohort == "covid" else "var/gene_ids"))
        assert measured.is_unique
        common = set(ids[np.isin(symbols if cohort == "covid" else ids, measured)])
        for source, matrix in datasets.items():
            keys = column(matrix, "obs/sample_id")
            assert set(keys) == set(gen_samples), source
            genes = pd.Index(column(matrix, "var/gene_id"))
            assert genes.is_unique and matrix["X/data"].dtype.kind in "iu", source
            common &= set(genes)
            stored_symbols = pd.Series(column(matrix, "var/gene_symbol"), index=genes)
            np.testing.assert_array_equal(stored_symbols.reindex(ids), symbols)
        assert len(common) == len(ids) == int(scope.loc["Real", "n_panel_genes"])

        summaries, sample_rows = [], []
        for source, matrix in datasets.items():
            print(f"{cohort} {source}: summing {len(common):,} genes", flush=True)
            keys = column(matrix, "obs/sample_id")
            mask = pd.Index(column(matrix, "var/gene_id")).isin(common)
            counts = matched_real_counts(matrix, np.ones(len(keys), dtype=bool), {"umi": mask})["umi"]
            grouped = pd.Series(counts).groupby(keys)
            medians = grouped.median()
            sizes = grouped.size()
            assert (sizes == 4000).all()
            mean, sd = medians.mean(), medians.std(ddof=1)
            summaries.append({
                "cohort": cohort, "source": source, "sample_set": "K4000",
                "n_samples": len(medians), "n_cells": len(counts), "n_panel_genes": len(common),
                "median_min": medians.min(), "median_max": medians.max(),
                "median_mean": mean, "median_sd": sd, "cv": sd / mean,
            })
            sample_rows.append(pd.DataFrame({
                "cohort": cohort, "source": source, "sample_set": "K4000", "sample_id": medians.index,
                "n_cells": sizes.to_numpy(), "median_umi": medians.to_numpy(),
            }))
    for source, ncol in [("Real", "real_n_cells"), ("scSemiProfiler", "scsemi_n_cells")]:
        sample_rows.append(paired[["cohort", "sample_id", ncol, UMI_COLUMNS[source]]].rename(
            columns={ncol: "n_cells", UMI_COLUMNS[source]: "median_umi"},
        ).assign(source=source, sample_set="Real–scSemiProfiler"))
        summaries.append({**scope.loc[source].to_dict(), "source": source, "sample_set": "Real–scSemiProfiler"})
    overlap = {
        "cohort": cohort, "five_way_n_samples": n_five, "n_panel_genes": len(common),
        "real_scsemi_n_samples": len(paired), "k4000_n_samples": len(np.unique(gen_samples)),
        "overlapping_donors": n_shared_donors, "overlap_check": method,
    }
    return overlap, pd.DataFrame(summaries), pd.concat(sample_rows, ignore_index=True)


def plot_common_panel(overlap, summary, samples):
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
    fig.tight_layout(rect=(0, 0, 1, .94), pad=1.2, h_pad=1.6)
    finalize_figure(fig, FIGURE)


def main():
    real_scsemi = pd.read_csv(SAMPLE_TABLE)
    pair_summary = pd.read_csv(SUMMARY_TABLE)
    overlaps, summaries, samples = zip(*(collect_k4000(cohort, real_scsemi, pair_summary) for cohort in COHORTS))
    overlap = pd.DataFrame(overlaps)
    summary = pd.concat(summaries, ignore_index=True)
    sample = pd.concat(samples, ignore_index=True)
    overlap.to_csv(OVERLAP, index=False)
    summary.to_csv(SUMMARY, index=False)
    sample.to_csv(SAMPLES, index=False)
    plot_common_panel(overlap, summary, sample)
    print(f"Wrote common-panel QC for {len(overlap)} cohorts", flush=True)


if __name__ == "__main__":
    main()
