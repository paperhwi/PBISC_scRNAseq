"""Relate archived PBiSC ceiling counts to target bulk and cell-type composition."""

import gzip
import tarfile

import h5py
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.linear_model import LinearRegression, Ridge
from sklearn.metrics import r2_score
from sklearn.model_selection import PredefinedSplit, cross_val_predict
from sklearn.pipeline import make_pipeline
from matplotlib.ticker import MultipleLocator

from common_panel_umi import COMPARATORS, SAMPLES
from comparator_umi_variation import common_gene_ids, cv
from matched_panel_umi import ANALYSIS, COHORT_LABELS, COHORTS, OUT_ROOT, ROOT, column, matched_real_counts
from style_5way import FigureStyle, PALETTE, apply_publication_style, finalize_figure, panel_title, plt


BULK = ANALYSIS / "bulk_public"
SUMMARY = OUT_ROOT / "tables/qc_pbisc_umi_depth_summary.csv"
PER_SAMPLE = OUT_ROOT / "tables/qc_pbisc_umi_depth_samples.csv"
REFERENCES = OUT_ROOT / "tables/qc_pbisc_umi_depth_support.csv"
TARGET_ASSOCIATION = OUT_ROOT / "tables/qc_pbisc_umi_target_association.csv"
LEGACY_PAIR = OUT_ROOT / "tables/qc_pbisc_umi_same_covid_bulks.csv"
BULK_FIGURE = OUT_ROOT / "figures/QC_Fig6_PBiSC_BulkFeature_Depth"
COMPOSITION_FIGURE = OUT_ROOT / "figures/QC_Fig7_PBiSC_Composition_Depth"
N_REPEATS = 20


def bulk_data(cohort, samples, gsm_by_sample, panel):
    if cohort == "covid":
        file = BULK / "zenodo6497251_imperial_eskd/htseq_counts.csv"
        counts = pd.read_csv(file, usecols=["gencode_id", *samples]).set_index("gencode_id")
        counts.index = counts.index.str.replace(r"\.\d+(?=_PAR_Y$|$)", "", regex=True)
        counts = counts[counts.index.str.startswith("ENSG")]
        assert counts.index.is_unique
        profile = counts.reindex(panel, fill_value=0).T
        data = pd.DataFrame({"bulk_assigned_reads": counts.sum(axis=0), "bulk_panel_reads": profile.sum(axis=1)})
    else:
        rows, profiles = [], []
        with tarfile.open(BULK / "GSE279448/GSE279448_RAW.tar") as tar:
            for member in tar:
                gsm, _, suffix = member.name.partition("_")
                sample = suffix.removesuffix(".htseq.results.gz")
                if sample not in gsm_by_sample:
                    continue
                assert gsm == gsm_by_sample[sample]
                with gzip.open(tar.extractfile(member), mode="rt") as f:
                    counts = pd.read_csv(f, sep="\t", names=["gene", "count"]).set_index("gene").iloc[:, 0]
                counts = counts[counts.index.str.startswith("ENSG")]
                assert counts.index.is_unique
                panel_counts = counts.reindex(panel, fill_value=0)
                rows.append((sample, counts.sum(), panel_counts.sum()))
                profiles.append(panel_counts.to_numpy())
        data = pd.DataFrame(rows, columns=["sample_id", "bulk_assigned_reads", "bulk_panel_reads"]).set_index("sample_id")
        profile = pd.DataFrame(profiles, index=data.index, columns=panel)
    data.index.name = "sample_id"
    assert data.index.is_unique and set(data.index) == set(samples)
    assert (data > 0).all().all()
    return data, profile


def bulk_totals(cohort, samples, gsm_by_sample, panel):
    return bulk_data(cohort, samples, gsm_by_sample, panel)[0]


def panel_output(h5, gene_ids):
    mask = pd.Index(column(h5, "var/gene_id")).isin(gene_ids)
    assert mask.sum() == len(gene_ids)
    offsets = h5["X/indptr"][:]
    n_cells = len(offsets) - 1
    umi, detected = np.empty(n_cells), np.empty(n_cells, dtype=np.int32)
    for start in range(0, n_cells, 10000):
        end = min(start + 10000, n_cells)
        edges = offsets[start:end + 1]
        lo, hi = edges[0], edges[-1]
        sel = mask[h5["X/indices"][lo:hi]]
        counts = h5["X/data"][lo:hi]
        assert counts.dtype.kind in "iu" and (counts > 0).all()
        umi[start:end] = np.diff(np.r_[0, np.cumsum(np.where(sel, counts, 0), dtype=np.int64)][edges-lo])
        detected[start:end] = np.diff(np.r_[0, np.cumsum(sel, dtype=np.int64)][edges-lo])
    return umi, detected


def reweighted_medians(umi, samples, labels):
    types = pd.Categorical(labels)
    n_samples, n_types, n_bins = len(samples.categories), len(types.categories), 6001
    groups = samples.codes.astype(np.int64) * n_types + types.codes.astype(np.int64)
    histogram = np.bincount(groups*n_bins + np.minimum(umi.astype(int), n_bins-1), minlength=n_samples*n_types*n_bins)
    histogram = histogram.reshape(n_samples, n_types, n_bins)
    counts = histogram.sum(axis=-1)
    pooled = histogram.sum(axis=0)[None, :, :] - histogram
    pooled_cdf = pooled.cumsum(axis=-1) / np.maximum(1, pooled.sum(axis=-1, keepdims=True))
    within = histogram.cumsum(axis=-1) / np.maximum(1, counts[..., None])
    within = np.where(counts[..., None]>0, within, pooled_cdf)
    fractions = counts / counts.sum(axis=1, keepdims=True)
    weights = counts.sum(axis=0) / counts.sum()
    from_composition = ((fractions[..., None]*pooled_cdf).sum(axis=1) >= 0.5).argmax(axis=1)
    fixed_composition = ((weights[None, :, None]*within).sum(axis=1) >= 0.5).argmax(axis=1)
    assert max(from_composition.max(), fixed_composition.max()) < n_bins - 1
    return from_composition, fixed_composition, int((counts==0).sum())


def support_depths(cohort, gene_ids, symbols, reference_ids):
    with h5py.File(COHORTS[cohort][0]) as real:
        ix = "obs/sample_id" if cohort == "covid" else "obs/sample"
        samples = column(real, ix)
        keep = pd.Index(samples).isin(reference_ids)
        axis = column(real, "var/_index" if cohort == "covid" else "var/gene_ids")
        mask = pd.Index(axis).isin(symbols if cohort == "covid" else gene_ids)
        assert mask.sum() == len(gene_ids) and set(samples[keep]) == set(reference_ids)
        umi = matched_real_counts(real, keep, {"common": mask})["common"]
    observed = pd.DataFrame({"sample_id": samples[keep], "umi": umi})
    summary = observed.groupby("sample_id").umi.agg(n_cells="size", median_umi="median").reset_index()
    summary.insert(0, "cohort", cohort)
    return summary, np.median(umi)


def analyze(cohort, expected):
    gene_ids = common_gene_ids(cohort)
    dataset = {"covid":"imperial_eskd", "sepsis":"ye2026_sepsis"}[cohort]
    path = COHORTS[cohort][1]
    print(f"{cohort}: reading output counts", flush=True)
    with h5py.File(path) as h5, h5py.File(COMPARATORS/dataset/f"bulk2sc_{dataset}_fig5ref_K4000.h5ad") as delivery:
        columns = ["sample_id", "donor_id", "group", "generated_cell_id"]
        if cohort == "sepsis":
            columns.append("gsm")
        cell_obs = pd.DataFrame({key: column(h5, f"obs/{key}") for key in columns})
        reference_ids = column(delivery, "uns/reference_support/sample_ids")
        ids_by_symbol = pd.Series(column(h5, "var/gene_symbol"), index=column(h5, "var/gene_id"))
        umi, detected = panel_output(h5, gene_ids)
    labels = pd.read_csv(ROOT / f"deliverables/annotated_h5ad_20261112/tables/cell_labels_{cohort}.csv.gz",
                         usecols=["generated_cell_id", "celltype_broad"]).set_index("generated_cell_id")
    assert labels.index.is_unique and len(labels) == len(cell_obs)
    types = labels.reindex(cell_obs.generated_cell_id).celltype_broad
    assert types.notna().all()
    ids = pd.Categorical(cell_obs.sample_id)
    counts = cell_obs.assign(umi=umi, detected=detected, excess_umi=umi-detected)
    sample = counts.groupby("sample_id").agg(
        group=("group","first"), donor_id=("donor_id","first"), n_cells=("umi","size"),
        generated_umi_median=("umi","median"), detected_median=("detected","median"),
        excess_umi_median=("excess_umi","median"),
    )
    np.testing.assert_array_equal(sample.index, expected.index)
    np.testing.assert_array_equal(sample.generated_umi_median, expected)
    gsm_by_sample = counts.groupby("sample_id").gsm.first().to_dict() if cohort == "sepsis" else {}
    sample = sample.join(bulk_totals(cohort, sample.index, gsm_by_sample, gene_ids))
    from_composition, fixed_composition, empty = reweighted_medians(umi, ids, types)
    np.testing.assert_array_equal(sample.index, ids.categories)
    sample["composition_only_umi"] = from_composition
    sample["fixed_composition_umi"] = fixed_composition
    support, pooled_support = support_depths(cohort, gene_ids, ids_by_symbol.reindex(gene_ids), reference_ids)
    y = sample.generated_umi_median
    measures = {
        "n_samples":len(y), "n_genes":len(gene_ids), "cv_observed":cv(y),
        "cv_composition_only":cv(from_composition), "cv_fixed_composition":cv(fixed_composition),
        "composition_only_rho":spearmanr(y, from_composition).statistic, "empty_label_strata":empty,
        "bulk_assigned_reads_rho":spearmanr(y, sample.bulk_assigned_reads).statistic,
        "bulk_panel_reads_rho":spearmanr(y, sample.bulk_panel_reads).statistic,
        "detected_genes_rho":spearmanr(y, sample.detected_median).statistic,
        "excess_umi_rho":spearmanr(y, sample.excess_umi_median).statistic,
        "median_umi_min":y.min(), "median_umi_max":y.max(), "median_umi_mean":y.mean(),
        "support_n_cells":support.n_cells.sum(), "support_pooled_median":pooled_support,
        "support_sample_median_min":support.median_umi.min(), "support_sample_median_max":support.median_umi.max(),
    }
    return ({"cohort":cohort, **measures}, sample.assign(cohort=cohort).reset_index(), support)


def out_of_fold_association(medians):
    results = []
    for cohort in COHORT_LABELS:
        y = medians[medians.cohort == cohort].set_index("sample_id").median_umi
        with h5py.File(COHORTS[cohort][1]) as h5:
            samples = column(h5, "obs/sample_id")
            donors = pd.Series(column(h5, "obs/donor_id"), index=samples).groupby(level=0).first()
            gsm = dict(zip(samples, column(h5, "obs/gsm"))) if cohort == "sepsis" else {}
        bulk, profile = bulk_data(cohort, y.index, gsm, common_gene_ids(cohort))
        groups = donors.reindex(y.index)
        log_depth = np.log10(bulk.reindex(y.index)[["bulk_assigned_reads"]])
        profile = profile.reindex(y.index)
        log_cp10k = np.log1p(profile.div(profile.sum(axis=1), axis=0) * 1e4)
        model = make_pipeline(PCA(n_components=10, whiten=True, random_state=42), Ridge(alpha=10))
        # AUDIT FIX 2026-12-08: unshuffled GroupKFold assigns folds through an unstable sort of tied
        # donor sizes, so the COVID split (76 donors, many ties) depended on the sklearn version and
        # the stored R2 could not be reproduced. Use explicit seeded donor -> fold maps and summarise
        # the out-of-fold R2 over N_REPEATS donor-level 5-fold partitions.
        uniq_donors = np.array(sorted(groups.unique()))
        r2_depth, r2_profile = [], []
        for seed in range(N_REPEATS):
            perm = np.random.default_rng(seed).permutation(len(uniq_donors))
            donor_fold = pd.Series(np.arange(len(uniq_donors)) % 5, index=uniq_donors[perm])
            fold_id = donor_fold.reindex(groups.to_numpy()).to_numpy()
            folds = PredefinedSplit(fold_id)
            pred_depth = cross_val_predict(LinearRegression(), log_depth, y, cv=folds)
            pred_profile = cross_val_predict(model, log_cp10k, y, cv=folds)
            r2_depth.append(r2_score(y, pred_depth))
            r2_profile.append(r2_score(y, pred_profile))
        r2_depth, r2_profile = np.array(r2_depth), np.array(r2_profile)
        results.append(dict(cohort=cohort, n_samples=len(y), n_donors=groups.nunique(), n_repeats=N_REPEATS,
                            depth_only_oof_r2=float(np.median(r2_depth)),
                            depth_only_oof_r2_min=float(r2_depth.min()), depth_only_oof_r2_max=float(r2_depth.max()),
                            expression_pcs_oof_r2=float(np.median(r2_profile)),
                            expression_pcs_oof_r2_min=float(r2_profile.min()), expression_pcs_oof_r2_max=float(r2_profile.max()),
                            depth_only_oof_r2_seed0=float(r2_depth[0]), expression_pcs_oof_r2_seed0=float(r2_profile[0])))
    result = pd.DataFrame(results)
    result.to_csv(TARGET_ASSOCIATION, index=False)
    return result


def archived_covid_ceiling_pair(medians):
    path = ROOT / "NewLora/imperial_eskd_draw0_K4000_ceiling.h5ad"
    with h5py.File(path) as h5:
        samples = column(h5, "obs/sample_id")
        gene_mask = pd.Index(column(h5, "var/gene_id")).isin(common_gene_ids("covid"))
        depths = matched_real_counts(h5, np.ones(len(samples), bool), {"umi":gene_mask})["umi"]
    earlier = pd.Series(depths).groupby(samples).median().rename("earlier_ceiling_median")
    latest = medians.query('cohort == "covid"').set_index("sample_id").median_umi.rename("latest_ceiling_median")
    np.testing.assert_array_equal(earlier.index, latest.index)
    paired = pd.concat([earlier, latest], axis=1).rename_axis("sample_id")
    paired.to_csv(LEGACY_PAIR)
    return paired


def plot_figures(summary, association):
    apply_publication_style(FigureStyle(font_size=13.5, axes_linewidth=1.7))
    fig, ax = plt.subplots(figsize=(8.35, 3.35))
    y = np.arange(len(association))
    for key, label, shift, color in [
        ("depth_only_oof_r2", "Assigned reads only", -0.16, PALETTE["gray_1"]),
        ("expression_pcs_oof_r2", "Normalized bulk expression", 0.16, PALETTE["blue_main"]),
    ]:
        values = association[key]
        lo, hi = association[f"{key}_min"], association[f"{key}_max"]
        ax.barh(y + shift, values, height=0.27, color=color, label=label,
                xerr=np.vstack([values - lo, hi - values]), error_kw=dict(ecolor="#333333", elinewidth=1.0, capsize=2.5))
        for value, yy, l_, h_ in zip(values, y + shift, lo, hi):
            x = (h_ + 0.025) if value > 0 else (l_ - 0.025)
            ax.text(x, yy, f"{value:.2f}".replace("-", "−"), va="center", ha="left" if value > 0 else "right", fontsize=12.5)
    ax.axvline(0, color="#6D7781", lw=1)
    ax.set(xlim=(-0.26, 0.95), ylim=(1.48, -0.72), xlabel=f"Donor-held-out $R^2$ (median, range of {N_REPEATS} splits)")
    ax.set_yticks(y, [COHORT_LABELS[c] for c in association.cohort])
    ax.xaxis.set_major_locator(MultipleLocator(0.25))
    panel_title(ax, "PBiSC | Bulk features and generated depth", size=16)
    ax.legend(loc="upper right", ncol=2, fontsize=11.5, borderaxespad=0.1)
    fig.tight_layout(pad=1.05)
    finalize_figure(fig, BULK_FIGURE)

    fig, ax = plt.subplots(figsize=(8.35, 3.6))
    scenario_keys = ["cv_observed", "cv_composition_only", "cv_fixed_composition"]
    y = np.arange(len(scenario_keys))
    summary = summary.set_index("cohort")
    for cohort, offset, color in [("covid", -0.15, PALETTE["blue_secondary"]), ("sepsis", 0.15, PALETTE["blue_main"])]:
        values = summary.loc[cohort, scenario_keys].to_numpy(float)*100
        ax.barh(y + offset, values, height=0.25, color=color, label=COHORT_LABELS[cohort])
        for value, yy in zip(values, y + offset):
            ax.text(value+0.3, yy, f"{value:.2f}%", va="center", fontsize=12.5)
    ax.set(xlim=(0, 17.7), ylim=(2.46, -0.72), xlabel="CV of sample-median panel UMI (%)")
    ax.set_yticks(y, ["Observed", "Composition only", "Fixed composition"])
    ax.xaxis.set_major_locator(MultipleLocator(5))
    panel_title(ax, "PBiSC | Cell-type reweighting", size=16)
    ax.legend(loc="upper right", ncol=2, fontsize=11.5, borderaxespad=0.1)
    fig.tight_layout(pad=1.05)
    finalize_figure(fig, COMPOSITION_FIGURE)


def main():
    import sys
    medians = pd.read_csv(SAMPLES).query('source == "PBISC"').set_index("sample_id").sort_index()
    if "--association-only" in sys.argv:
        association = out_of_fold_association(medians.reset_index())
        print(association.to_string(index=False), flush=True)
        plot_figures(pd.read_csv(SUMMARY), association)
        return
    metrics, samples, references = zip(*(analyze(c, medians.query("cohort == @c").median_umi) for c in COHORT_LABELS))
    summary = pd.DataFrame(metrics)
    summary.to_csv(SUMMARY, index=False)
    pd.concat(samples, ignore_index=True).to_csv(PER_SAMPLE, index=False)
    pd.concat(references, ignore_index=True).to_csv(REFERENCES, index=False)
    print(summary.to_string(index=False), flush=True)
    association = out_of_fold_association(medians.reset_index())
    print(association.to_string(index=False), flush=True)
    archived_covid_ceiling_pair(medians.reset_index())
    plot_figures(summary, association)


if __name__ == "__main__":
    main()
