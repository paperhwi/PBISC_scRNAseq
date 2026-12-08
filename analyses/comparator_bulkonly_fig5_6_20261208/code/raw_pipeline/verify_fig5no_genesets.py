"""Verify exact Fig. 5n/o published disease program gene lists against fig5_published_disease_signals_42rows.csv
on Real B and PBISC donor-condition pseudobulks (>=10 cells/type, mean log2(CPM+1))."""
import json, sys, urllib.request
from pathlib import Path
import anndata as ad, h5py, numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats

ROOT = Path(r"F:\PBISC")
BASE = ROOT / "bulkonly_lora5_20261006/analysis/integration_report_20261012/ilisi_floor_20261021"
ANN = ROOT / "deliverables/annotated_h5ad_20261112"
OUT_DIR = ROOT / "comparator_bulkonly_fig5_6_analysis_20261207/tables"
OUT_DIR.mkdir(parents=True, exist_ok=True)
COVID_EXCL = {"C126_positive_5", "C126_positive_9", "C126_positive_11", "C141_negative", "C58_positive_2"}

# Download official MSigDB Reactome sets and save locally for reproducibility
msig = {}
for name in ["REACTOME_INTERFERON_ALPHA_BETA_SIGNALING", "REACTOME_CELL_CYCLE"]:
    url = f"https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName={name}&fileType=json"
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=20) as r:
        data = json.loads(r.read().decode("utf-8"))
    k = list(data.keys())[0]
    msig[name] = data[k]["geneSymbols"]
(OUT_DIR / "msigdb_reactome_genesets.json").write_text(json.dumps(msig, indent=2), encoding="utf-8")

# Load Real B & PBISC (full) donor-condition pseudobulks on shared panel genes
def build_dc_pb(coh, src):
    ref = ad.read_h5ad(BASE / f"data/big/{coh}_ref.h5ad", backed="r")
    panel_genes = np.array(ref.var_names, dtype=str)
    ref.file.close()
    if src == "Real B":
        a = ad.read_h5ad(BASE / f"data/big/{coh}_realU.h5ad")
        X = a.X.tocsr().astype(np.float64)
        obs = a.obs.copy()
        obs["ct"] = obs["six_type"].astype(str)
        obs["donor"] = obs["patient"].astype(str)
        obs["samp"] = obs["sample"].astype(str)
        if coh == "sepsis":
            obs["cond"] = obs["group"].astype(str).map({"adult_sepsis": "case", "adult_HC": "ctrl"})
        else:
            obs["cond"] = obs["group"].astype(str).map({"covid_positive": "case", "covid_negative": "ctrl"})
            obs.loc[obs["samp"].isin(COVID_EXCL), "cond"] = np.nan
    else:
        lbl = pd.read_csv(ANN / f"tables/cell_labels_{coh}.csv.gz")
        h5p = ANN / ("pbisc_sepsis_ye2026_draw1_K4000_ceiling_annotated.h5ad" if coh == "sepsis" else "pbisc_covid_eskd_newref_draw1_K4000_ceiling_annotated.h5ad")
        with h5py.File(h5p, "r") as f:
            syms = ad.io.read_elem(f["var"])["gene_symbol"].astype(str).to_numpy()
            pos = pd.Series(np.arange(len(syms)), index=syms)
            cols = pos[~pos.index.duplicated()].reindex(panel_genes).to_numpy(dtype=int)
            # Load full X CSR directly and slice cols
            g = f["X"]
            Xfull = sp.csr_matrix((g["data"][:].astype(np.float64), g["indices"][:], g["indptr"][:]), shape=tuple(g.attrs["shape"]))
            X = Xfull[:, cols].tocsr()
        obs = pd.DataFrame({
            "ct": lbl["celltype_broad"].astype(str).to_numpy(),
            "donor": lbl["donor_id"].astype(str).to_numpy(),
            "samp": lbl["sample_id"].astype(str).to_numpy(),
            "group": lbl["group"].astype(str).to_numpy(),
            "in_primary": lbl["in_primary_scope"].to_numpy(bool),
        })
        if coh == "sepsis":
            obs["cond"] = obs["group"].map({"adult_sepsis": "case", "adult_HC": "ctrl"})
        else:
            obs["cond"] = obs["group"].map({"covid_positive": "case", "covid_negative": "ctrl"})
            obs.loc[~obs["in_primary"], "cond"] = np.nan
            obs.loc[obs["samp"].isin(COVID_EXCL), "cond"] = np.nan

    obs = obs.reset_index(drop=True)
    ok = obs["cond"].notna().to_numpy()
    res = {}
    for ct in ["T cell", "B cell", "Monocyte", "NK cell"]:
        m = ok & (obs["ct"].to_numpy() == ct)
        sub_obs = obs.iloc[np.flatnonzero(m)]
        rows = []
        meta = []
        for (dn, cd), ix in sub_obs.groupby(["donor", "cond"]).groups.items():
            if len(ix) < 10:
                continue
            s = np.asarray(X[np.asarray(list(ix), dtype=int)].sum(axis=0)).ravel()
            tot = s.sum()
            if tot <= 0:
                continue
            rows.append(np.log2(s / tot * 1e6 + 1.0))
            meta.append((dn, cd, len(ix)))
        res[ct] = (np.vstack(rows), pd.DataFrame(meta, columns=["donor", "cond", "n_cells"]))
    return panel_genes, res

target = pd.read_csv(ROOT / "deliverables/nature_submission_fig4_7_reviewed_20261126/tables/fig5_published_disease_signals_42rows.csv")

def eval_set(genes, mat, meta, gset):
    gmap = {g: i for i, g in enumerate(genes)}
    idx = [gmap[g] for g in gset if g in gmap]
    sc = mat[:, idx].mean(axis=1)
    a = sc[meta["cond"] == "case"]
    b = sc[meta["cond"] == "ctrl"]
    diff = float(a.mean() - b.mean())
    p = float(stats.ttest_ind(a, b, equal_var=False).pvalue)
    return diff, p, len(idx)

# Test COVID sets first
c_genes, c_rb = build_dc_pb("covid", "Real B")
_, c_pb = build_dc_pb("covid", "PBISC")
print("=== COVID Reactome & Monocyte checks ===")
covid_sets = {
    "IFN": msig["REACTOME_INTERFERON_ALPHA_BETA_SIGNALING"],
    "CellCycle": msig["REACTOME_CELL_CYCLE"],
    "MHC2_6": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1"],
    "MHC2_8": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "HLA-DMA", "HLA-DMB"],
    "MHC2_9": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "HLA-DMA", "HLA-DMB", "CD74"],
    "S100_6": ["S100A8", "S100A9", "S100A12", "MCEMP1", "CD163", "PLAC8"],
    "S100_5": ["S100A8", "S100A9", "MCEMP1", "CD163", "PLAC8"],
}
for name, ct in [("IFN", "T cell"), ("IFN", "B cell"), ("CellCycle", "B cell"), ("IFN", "Monocyte"), ("IFN", "NK cell"),
                 ("MHC2_6", "Monocyte"), ("MHC2_8", "Monocyte"), ("MHC2_9", "Monocyte"), ("S100_6", "Monocyte"), ("S100_5", "Monocyte")]:
    d1, p1, k1 = eval_set(c_genes, *c_rb[ct], covid_sets[name])
    d2, p2, k2 = eval_set(c_genes, *c_pb[ct], covid_sets[name])
    print(f"  COVID {ct:8s} {name:10s} (k={k1:3d}): RealB={d1:+.3f} (p={p1:.2e}), PBISC={d2:+.3f} (p={p2:.2e})")

# Test Sepsis sets
s_genes, s_rb = build_dc_pb("sepsis", "Real B")
_, s_pb = build_dc_pb("sepsis", "PBISC")
print("\n=== Sepsis published program checks ===")
sepsis_sets = {
    "T_NR4A2_1": ["NR4A2", "FOS", "FOSB", "JUN", "JUNB", "JUND", "DUSP1", "NFKBIA"],
    "T_NR4A2_2": ["NR4A2", "NR4A1", "FOS", "FOSB", "JUN", "JUNB", "JUND", "DUSP1"],
    "T_NR4A2_3": ["NR4A2", "FOS", "JUN", "JUNB", "DUSP1", "CD69", "NFKBIA"],
    "T_NR4A2_4": ["NR4A2", "FOS", "FOSB", "JUN", "JUNB", "JUND"],
    "T_NR4A2_5": ["NR4A2", "FOS", "JUN", "JUNB", "FOSB", "EGR1", "ATF3", "DUSP1"],
    "T_CCL4": ["CCL4", "CCL3", "TNF", "IFNG"],
    "B_AP1_1": ["FOS", "FOSB", "JUN", "JUNB", "JUND"],
    "B_AP1_2": ["FOS", "FOSB", "JUN", "JUNB", "JUND", "ATF3", "EGR1"],
    "B_AP1_3": ["FOS", "JUN", "JUNB", "JUND", "DUSP1", "NFKBIA"],
    "B_PB_1": ["MZB1", "JCHAIN", "XBP1", "PRDM1", "DERL3", "TNFRSF17"],
    "B_PB_2": ["MZB1", "JCHAIN", "PRDM1", "DERL3", "TNFRSF17", "SDC1", "IGHA1", "IGHG1"],
    "B_PB_3": ["MZB1", "JCHAIN", "DERL3", "TNFRSF17", "PRDM1", "CD38", "XBP1", "IGHG1"],
    "B_PB_4": ["MZB1", "JCHAIN", "XBP1", "PRDM1", "SDC1", "CD38"],
    "M_MHC2_6": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1"],
    "M_MHC2_8": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "HLA-DMA", "HLA-DMB"],
    "M_MS1_1": ["S100A8", "S100A9", "S100A12", "RETN"],
    "M_MS1_2": ["S100A8", "S100A9", "S100A12", "RETN", "CLU", "ALOX5AP", "MCEMP1", "PLAC8"],
    "M_MS1_3": ["S100A8", "S100A9", "S100A12", "RETN", "IL1R2", "MCEMP1"],
    "NK_CCL4": ["CCL4", "CCL3", "TNF", "IFNG"],
}
for name, ct in [("T_NR4A2_1","T cell"),("T_NR4A2_2","T cell"),("T_NR4A2_3","T cell"),("T_NR4A2_4","T cell"),("T_NR4A2_5","T cell"),
                 ("T_CCL4","T cell"),("B_AP1_1","B cell"),("B_AP1_2","B cell"),("B_AP1_3","B cell"),
                 ("B_PB_1","B cell"),("B_PB_2","B cell"),("B_PB_3","B cell"),("B_PB_4","B cell"),
                 ("M_MHC2_6","Monocyte"),("M_MHC2_8","Monocyte"),("M_MS1_1","Monocyte"),("M_MS1_2","Monocyte"),("M_MS1_3","Monocyte"),
                 ("NK_CCL4","NK cell")]:
    d1, p1, k1 = eval_set(s_genes, *s_rb[ct], sepsis_sets[name])
    d2, p2, k2 = eval_set(s_genes, *s_pb[ct], sepsis_sets[name])
    print(f"  Sepsis {ct:8s} {name:10s} (k={k1:2d}): RealB={d1:+.3f} (p={p1:.2e}), PBISC={d2:+.3f} (p={p2:.2e})")
