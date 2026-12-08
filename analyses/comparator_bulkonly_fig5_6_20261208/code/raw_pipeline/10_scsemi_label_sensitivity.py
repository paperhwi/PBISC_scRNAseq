"""Sensitivity: scSemiProfiler Fig.5 DEG fidelity using Real-A-transferred broad labels (six_tr)
instead of scSemiProfiler-native six_type labels."""
import sys, importlib.util
sys.path.insert(0, r"F:\PBISC\.analysis_runtime")
import numpy as np, pandas as pd, anndata as ad
from pathlib import Path
spec = importlib.util.spec_from_file_location("f5", r"F:\PBISC\comparator_bulkonly_fig5_6_analysis_20261207\code\04_fig5_compute.py")
f5 = importlib.util.module_from_spec(spec); spec.loader.exec_module(f5)
ROOT = Path(r"F:\PBISC")
SEMI = f5.SEMI_DIR; ANN = f5.ANN_PBISC; GEN = f5.GEN_REL_PB
scr = f5.PB_DIR  # rebuilt scSemiProfiler pseudobulks (six_type / six_tr) are written here
rows = []
for coh in ["sepsis", "covid"]:
    sc = ad.read_h5ad(SEMI / f"{coh}_scsemi.h5ad")
    sa = pd.read_csv(ANN / f"support/scsemiprofiler_annotation_{coh}.csv.gz")
    assert len(sa) == sc.n_obs
    X = sc.X.tocsr().astype(np.float64)
    genes = np.array(sc.var_names, dtype=str)
    z0 = np.load(GEN / f"scsemi_{coh}.npz", allow_pickle=True)
    out = {}
    for col in ["six_type", "six_tr"]:
        keys = (sa["sample"].astype(str) + "||" + sa[col].astype(str)).to_numpy()
        uk, inv = np.unique(keys, return_inverse=True)
        import scipy.sparse as sp
        M = sp.csr_matrix((np.ones(len(inv)), (inv, np.arange(len(inv)))), shape=(len(uk), len(inv)))
        S = (M @ X).toarray()
        n = np.bincount(inv, minlength=len(uk))
        out[col] = dict(S=S, n=n, groups=uk, genes=genes)
    # sanity: six_type rebuild == archived npz (gene axis may differ)
    g0 = pd.Series(z0["n"], index=z0["groups"].astype(str))
    g1 = pd.Series(out["six_type"]["n"], index=out["six_type"]["groups"])
    print(coh, "six_type rebuild n match:", bool((g0.sort_index() == g1.sort_index()).all()), "genes npz", len(z0["genes"]), "h5ad", len(genes))
    fn = "panel_genes_sepsis_5664.txt" if coh == "sepsis" else "panel_genes_covid_5610.txt"
    panel = [ln.strip() for ln in (GEN / fn).read_text(encoding="utf-8").splitlines() if ln.strip()]
    R = f5.load_pb_dict(GEN / f"real_{coh}.npz", GEN / f"real_{coh}_obs.csv", "Real", coh)
    obs = pd.read_csv(GEN / f"scsemi_{coh}_obs.csv")
    for col in ["six_type", "six_tr"]:
        tmp = scr / f"scsemi_{coh}_{col}.npz"
        np.savez_compressed(tmp, **out[col])
        D = f5.load_pb_dict(tmp, GEN / f"scsemi_{coh}_obs.csv", "scSemiProfiler", coh)
        for ct in f5.CT4:
            rt = f5.deg_table_pb(f5.type_units_pb(R, ct, panel), panel)
            g = f5.type_units_pb(D, ct, panel)
            gt = f5.deg_table_pb(g, panel)
            x, y = rt.logFC.values, gt.logFC.values
            ok = np.isfinite(x) & np.isfinite(y)
            truth, call = rt.deg.values, gt.deg.values
            tp_same = int((call & truth & (np.sign(x) == np.sign(y))).sum())
            n_c, n_t = int((g._c == "case").sum()), int((g._c == "ctrl").sum())
            feas = (n_c >= 2) and (n_t >= 2) and (ok.sum() > 10)
            rows.append(dict(cohort=coh, label=col, celltype=ct, feasible=feas,
                             n_gen=f"{n_c}/{n_t}",
                             r=float(np.corrcoef(x[ok], y[ok])[0, 1]) if (feas and np.std(y[ok]) > 0) else np.nan,
                             AUROC=f5.auroc(np.abs(y), truth) if feas else np.nan,
                             recall_same_sign=(tp_same / truth.sum() if truth.sum() else np.nan) if feas else np.nan,
                             n_gen_DEG=int(call.sum()) if feas else np.nan))
df = pd.DataFrame(rows)
pd.set_option("display.width", 200)
print(df.round(3).to_string())
print(df.groupby(["cohort", "label"])[["r", "AUROC", "recall_same_sign"]].mean().round(4))
df.to_csv(f5.TAB_DIR / "fig5_deg_scsemi_label_sensitivity.csv", index=False)
