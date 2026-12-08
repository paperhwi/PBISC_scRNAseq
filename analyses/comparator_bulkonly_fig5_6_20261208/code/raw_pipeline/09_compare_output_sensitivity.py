"""Check whether sparse outliers or weak rare-state labels drive the comparison."""

import importlib.util
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("fig5_compute", HERE / "04_fig5_compute.py")
fig5 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fig5)


def outlier_deg(cohort):
    source = "Bulk2SC"
    folder = fig5.GEN_REL_PB
    panel_path, = folder.glob(f"panel_genes_{cohort}_*.txt")
    genes = panel_path.read_text(encoding="utf-8").splitlines()
    real = fig5.load_pb_dict(folder / f"real_{cohort}.npz", folder / f"real_{cohort}_obs.csv", "Real", cohort)
    labels = pd.read_csv(fig5.LBL_FILE[cohort, source]).set_index("row_index")
    with np.load(fig5.OUT_ROOT / "annotated" / f"qc_umi_gpc_{cohort}.npz") as z:
        umi = z[f"umi_{source}"]
    flagged = labels.loc[np.flatnonzero(umi > 50_000)]
    with h5py.File(fig5.COMP_H5[cohort, source]) as f:
        var = fig5.ad.io.read_elem(f["var"])
        positions = pd.Series(np.arange(len(var)), index=var["gene_symbol"])
        positions = positions.loc[~positions.index.duplicated()]
        X = f["X"]
        ptr = X["indptr"][:]
        flagged_counts = np.zeros((len(flagged), len(var)), dtype=np.int64)
        for i, row in enumerate(flagged.index):
            lo, hi = ptr[row:row+2]
            flagged_counts[i, X["indices"][lo:hi]] = X["data"][lo:hi]

    for mode, scope in (("pub60k", "in_published_60k"), ("full", "in_primary_scope")):
        path, obs = fig5.build_pseudobulk_from_h5(cohort, source, mode)
        pb = fig5.load_pb_dict(path, obs, source, cohort)
        trimmed = {**pb, "S": pb["S"].copy(), "n": pb["n"].copy()}
        group_index = {(s, ct): i for i, (s, ct) in enumerate(zip(pb["samp"], pb["six"], strict=True))}
        use_cols = positions.loc[pb["genes"]].to_numpy()
        in_scope = flagged[scope].to_numpy(bool)
        for (sample, ct), counts in zip(
            flagged.loc[in_scope, ["sample_id", "celltype_broad"]].itertuples(index=False, name=None),
            flagged_counts[in_scope],
            strict=True,
        ):
            idx = group_index[sample, ct]
            trimmed["S"][idx] -= counts[use_cols]
            trimmed["n"][idx] -= 1
        assert (trimmed["S"] >= 0).all() and (trimmed["n"] >= 0).all()
        for ct in fig5.CT4:
            rt = fig5.deg_table_pb(fig5.type_units_pb(real, ct, genes), genes)
            row = dict(cohort=cohort, mode=mode, celltype=ct,
                       n_trimmed_all_broad_types=int(in_scope.sum()),
                       n_trimmed_celltype=int((in_scope & (flagged["celltype_broad"] == ct)).sum()))
            for version, data in (("original", pb), ("trimmed", trimmed)):
                gt = fig5.deg_table_pb(fig5.type_units_pb(data, ct, genes), genes)
                correct = gt.deg & rt.deg & (np.sign(gt.logFC) == np.sign(rt.logFC))
                row[f"r_{version}"] = float(np.corrcoef(rt.logFC, gt.logFC)[0, 1])
                row[f"AUROC_{version}"] = fig5.auroc(np.abs(gt.logFC), rt.deg)
                row[f"recall_same_sign_{version}"] = float(correct.sum() / rt.deg.sum()) if rt.deg.any() else np.nan
            yield row


def rare_labels():
    states = ["CD14mono_dex", "T CD4 cycling", "HSPC", "B_ASC_IgG", "pDC"]
    markers = ["CD34", "SPINK2", "PRSS57", "SOX4"]
    for source in ("PBISC", "Bulk2SC", "bulk2scDiff"):
        labels = pd.read_csv(fig5.LBL_FILE["covid", source])
        if "row_index" not in labels:
            labels["row_index"] = np.arange(len(labels))
        primary = labels["in_primary_scope"] & ~labels["sample_id"].isin(fig5.COVID_EXCL)
        primary &= labels["group"].isin(("covid_positive", "covid_negative"))
        h5ad = (fig5.ANN_PBISC / "pbisc_covid_eskd_newref_draw1_K4000_ceiling_annotated.h5ad"
                if source == "PBISC" else fig5.COMP_H5["covid", source])
        for state in states:
            scope = labels.loc[primary & (labels["celltype_fine"] == state)]
            row = dict(cohort="covid", source=source, state=state, n_labelled=len(scope),
                       n_donors=scope["donor_id"].nunique(),
                       n_vote_ge_0p8=int(scope["transfer_confidence"].ge(0.8 - 1e-6).sum()))
            if state == "HSPC" and len(scope):
                with h5py.File(h5ad) as f:
                    symbols = fig5.ad.io.read_elem(f["var"])["gene_symbol"]
                    cols = set(np.flatnonzero(symbols.isin(markers)))
                    X = f["X"]
                    ptr = X["indptr"][:]
                    detected = []
                    for cell in scope["row_index"]:
                        lo, hi = ptr[cell:cell+2]
                        detected.append(len(cols.intersection(X["indices"][lo:hi])))
                row["pct_any_HSPC_marker"] = 100 * np.mean(np.array(detected) > 0)
                row["pct_ge2_HSPC_markers"] = 100 * np.mean(np.array(detected) >= 2)
            yield row


def main():
    pd.DataFrame(rare_labels()).to_csv(fig5.TAB_DIR / "audit_covid_rare_label_support.csv", index=False)
    pd.DataFrame(row for cohort in ("sepsis", "covid") for row in outlier_deg(cohort)).to_csv(
        fig5.TAB_DIR / "audit_bulk2sc_outlier_sensitivity.csv", index=False
    )


if __name__ == "__main__":
    main()
