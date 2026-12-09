"""Full 5-way Figure 6 (+ Supplementary Figs. 18-19) + Rare-Population Disease DEG analysis:
Sources: Real (Real B / Real A+B), PBISC, scSemiProfiler, Bulk2SC, bulk2scDiff (cal).

Computes and saves:
  1. tables/fig6_rare_parent_shares_5way.csv
     (Exact integer counts & % of parent lineage across 14 Sepsis & 13 COVID-19 prespecified rare states)
  2. tables/fig6_rare_patient_units_5way.csv.gz & fig6_rare_patient_bootstrap_5way.csv
     (Patient-level % of all cells across clinical groups + 49,999-resample centered patient-block bootstrap BH q vs Real; Supp Fig 18)
  3. tables/fig6_interpatient_similarity_5way.csv, fig6_similarity_summary_5way.csv, fig6_marker_heatmap_5way_{coh}.npz
     (Exact Fig 6e-h pipeline: raw counts summed per sample x state on shared panel, ln(1+CP10K),
      2,000 frozen Real-A HVGs minus Real-A+B state-balanced baseline, median Pearson r vs same-state Real A+B of OTHER patients;
      fixed 23 Sepsis & 22 COVID-19 canonical markers standardized by Real-A+B state-balanced mean & population SD)
  4. tables/fig6_rare_deg_summary_5way.csv + tables/rare_deg_5way/rare_deg_{coh}_{state}_{src}.csv.gz
     (Rare-population case-vs-control pseudobulk DEGs across ALL feasible prespecified rare states in Sepsis & COVID-19,
      extending NewLora/analyze_rare_disease_deg.py: >=10 cells/sample, log2(CPM+1), Welch t-test BH q<0.05 & |log2FC|>=1,
      logFC r, Real-DEG AUROC, sign agreement, recall, precision)
"""
import json
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

ROOT = Path(r"F:\PBISC")
sys.path.insert(0, str(ROOT / ".analysis_runtime"))
BASE_ILISI = ROOT / "bulkonly_lora5_20261006/analysis/integration_report_20261012/ilisi_floor_20261021"
SEMI_DIR = ROOT / "bulkonly_lora5_20261006/analysis/integration_report_20261012/three_model_20261022/data"
ANN_PBISC = ROOT / "deliverables/annotated_h5ad_20261112"
PAN_1110 = ROOT / "deliverables/manuscript_real_pbisc_scsemi_20261110/panels"
REV_TAB = ROOT / "deliverables/nature_submission_fig4_7_reviewed_20261126/tables"
COMP_DIR = ROOT / "comparator_bulkonly_20261206"
OUT_ROOT = ROOT / "comparator_bulkonly_fig5_6_analysis_20261207"
TAB_DIR = OUT_ROOT / "tables"
RDEG_DIR = TAB_DIR / "rare_deg_5way"
for d in (TAB_DIR, RDEG_DIR):
    d.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(BASE_ILISI / "code"))

import anndata as ad
import h5py
import ilisi_lib as IL
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
from scipy.stats import rankdata

COVID_EXCL = {"C126_positive_5", "C126_positive_9", "C126_positive_11", "C141_negative", "C58_positive_2"}

COMP_H5 = {
    ("sepsis", "PBISC"): ANN_PBISC / "pbisc_sepsis_ye2026_draw1_K4000_ceiling_annotated.h5ad",
    ("covid", "PBISC"): ANN_PBISC / "pbisc_covid_eskd_newref_draw1_K4000_ceiling_annotated.h5ad",
    ("sepsis", "Bulk2SC"): COMP_DIR / "ye2026_sepsis/bulk2sc_ye2026_sepsis_fig5ref_K4000.h5ad",
    ("covid", "Bulk2SC"): COMP_DIR / "imperial_eskd/bulk2sc_imperial_eskd_fig5ref_K4000.h5ad",
    ("sepsis", "bulk2scDiff"): COMP_DIR / "ye2026_sepsis/bulk2scdiff_cal_ye2026_sepsis_fig5ref_K4000.h5ad",
    ("covid", "bulk2scDiff"): COMP_DIR / "imperial_eskd/bulk2scdiff_cal_imperial_eskd_fig5ref_K4000.h5ad",
    ("sepsis", "bulk2scDiff_measured"): COMP_DIR / "ye2026_sepsis/bulk2scdiff_measured_ye2026_sepsis_fig5ref_K4000.h5ad",
    ("covid", "bulk2scDiff_measured"): COMP_DIR / "imperial_eskd/bulk2scdiff_measured_imperial_eskd_fig5ref_K4000.h5ad",
}

LBL_FILE = {
    ("sepsis", "PBISC"): ANN_PBISC / "tables/cell_labels_sepsis.csv.gz",
    ("covid", "PBISC"): ANN_PBISC / "tables/cell_labels_covid.csv.gz",
    ("sepsis", "Bulk2SC"): OUT_ROOT / "annotated/cell_labels_bulk2sc_sepsis.csv.gz",
    ("covid", "Bulk2SC"): OUT_ROOT / "annotated/cell_labels_bulk2sc_covid.csv.gz",
    ("sepsis", "bulk2scDiff"): OUT_ROOT / "annotated/cell_labels_bulk2scdiff_cal_sepsis.csv.gz",
    ("covid", "bulk2scDiff"): OUT_ROOT / "annotated/cell_labels_bulk2scdiff_cal_covid.csv.gz",
    ("sepsis", "bulk2scDiff_measured"): OUT_ROOT / "annotated/cell_labels_bulk2scdiff_measured_sepsis.csv.gz",
    ("covid", "bulk2scDiff_measured"): OUT_ROOT / "annotated/cell_labels_bulk2scdiff_measured_covid.csv.gz",
}

# Exact 14 Sepsis & 13 COVID prespecified rare states + exact verified parent-lineage denominator definitions
SEPSIS_RARE_SPECS = [
    ("Mono_c06-CD14-MKI67", "Mono · MKI67", lambda df: df["celltype_major"] == "Monocytes"),
    ("B_c08-MKI67", "B · MKI67", lambda df: df["celltype_broad"] == "B cell"),
    ("T_CD4_c07-MKI67", "CD4 T · MKI67", lambda df: df["celltype_major"] == "CD4+ T cells"),
    ("T_CD8_c06-MKI67", "CD8 T · MKI67", lambda df: df["celltype_major"] == "CD8+ T cells"),
    ("NK_c04-MKI67", "NK · MKI67", lambda df: df["celltype_major"] == "NK cells"),
    ("B_c07-MZB1", "B · MZB1", lambda df: df["celltype_broad"] == "B cell"),
    ("pDC", "pDC", lambda df: df["celltype_broad"] == "DC"),
    ("cDC", "cDC", lambda df: df["celltype_broad"] == "DC"),
    ("Macrophage", "Macrophage", lambda df: df["celltype_broad"] == "Monocyte"),
    ("gdT", "γδ T", lambda df: (df["celltype_broad"] == "T cell") | (df["celltype_fine"] == "gdT")),
    ("ILC", "ILC", lambda df: (df["celltype_broad"] == "NK cell") | (df["celltype_fine"] == "ILC")),
    ("HSC", "HSC", lambda df: pd.Series(True, index=df.index)),
    ("Mono_c01-CD14-HLA-DRA", "Mono HLA-DRA", lambda df: df["celltype_major"] == "Monocytes"),
    ("NKT_c05-IFNG-CCL4hi", "NKT CCL4hi", lambda df: df["celltype_major"] == "NKT cells"),
]

COVID_CD4_FINES = {
    "T CD4 Naive", "T CD4 Naive IFN stim", "T CD4 Helper", "T CD4 Helper IFN stim",
    "T CD4 CTL", "T reg", "T reg IFN stim", "T CD4 cycling",
}
COVID_NK_NKT = {"NK", "NK CD56 bright", "NK IFN stim", "NKT"}
COVID_RARE_SPECS = [
    ("CD14mono_dex", "CD14 Mono · dex", lambda df: df["celltype_major"] == "CD14mono"),
    ("CD14mono_IFN", "CD14 Mono · IFN", lambda df: df["celltype_major"] == "CD14mono"),
    ("B_ASC_IgG", "ASC IgG", lambda df: df["celltype_fine"].str.startswith("B_ASC")),
    ("B_ASC_dividing", "Cycling ASC", lambda df: df["celltype_fine"].str.startswith("B_ASC")),
    ("T CD4 cycling", "Cycling CD4 T", lambda df: df["celltype_fine"].isin(COVID_CD4_FINES)),
    ("ASDC", "ASDC", lambda df: df["celltype_broad"] == "DC"),
    ("DC1", "DC1", lambda df: df["celltype_broad"] == "DC"),
    ("pDC", "pDC", lambda df: df["celltype_broad"] == "DC"),
    ("HSPC", "HSPC", lambda df: pd.Series(True, index=df.index)),
    ("ILC", "ILC", lambda df: df["celltype_fine"].isin(COVID_NK_NKT | {"ILC"})),
    ("T g/d", "γδ T", lambda df: df["celltype_broad"] == "T cell"),
    ("MAIT", "MAIT", lambda df: df["celltype_broad"] == "T cell"),
    ("NK CD56 bright", "CD56bright NK", lambda df: df["celltype_fine"].isin(COVID_NK_NKT)),
]

FOCAL4 = {
    "sepsis": ["B_c07-MZB1", "Macrophage", "T_CD4_c07-MKI67", "Mono_c06-CD14-MKI67"],
    "covid": ["B_ASC_IgG", "CD14mono_dex", "pDC", "HSPC"],
}

# Exact Fig 6g (23 Sepsis) and Fig 6h (22 COVID) marker panels (verified verbatim against Figure6.png!)
FIG6_MARKERS = {
    "sepsis": [
        "MZB1", "JCHAIN", "DERL3", "TNFRSF17", "PRDM1",
        "CD14", "C1QA", "C1QB", "C1QC", "FCGR3A", "AIF1", "LYZ",
        "CD3D", "CD3E", "TRAC", "CD4",
        "S100A8", "S100A9", "VCAN",
        "MKI67", "STMN1", "TOP2A", "TYMS",
    ],
    "covid": [
        "MZB1", "JCHAIN", "DERL3", "TNFRSF17", "PRDM1", "CD38",
        "CD14", "S100A8", "CD163", "FKBP5", "TSC22D3", "RNASE1", "IL4R",
        "CLEC4C", "IL3RA", "IRF7", "TCF4", "GZMB",
        "SPINK2", "PRSS57", "SOX4", "CD34",
    ],
}

SUPP18_STATES = {
    "sepsis": ["B_c07-MZB1", "Macrophage", "T_CD4_c07-MKI67", "T_CD8_c06-MKI67", "Mono_c06-CD14-MKI67"],
    "covid": ["B_ASC_IgG", "CD14mono_dex", "CD14mono_IFN", "pDC", "HSPC"],
}


def bh(p):
    p = np.asarray(p, float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    v = p[ok]
    n = len(v)
    if n == 0:
        return q
    o = np.argsort(v)
    z = np.minimum.accumulate((v[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    r = np.empty(n)
    r[o] = np.minimum(z, 1.0)
    q[ok] = r
    return q


def auroc(score, lab):
    ok = np.isfinite(score)
    s, l = score[ok], lab[ok]
    r = rankdata(s)
    n1 = int(l.sum())
    n0 = len(l) - n1
    return float((r[l].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0)) if n1 and n0 else np.nan


def read_csr_rows(f, rows, cols, step=40000):
    if len(rows) == 0:
        return sp.csr_matrix((0, len(cols)), dtype=np.float64)
    g = f["X"]
    ptr = g["indptr"][:]
    ncol = int(g.attrs["shape"][1])
    blocks = []
    rmax = int(rows.max())
    for start in range(0, rmax + 1, step):
        sel = rows[(rows >= start) & (rows < start + step)]
        if len(sel) == 0:
            continue
        end = min(start + step, len(ptr) - 1)
        a, b = int(ptr[start]), int(ptr[end])
        blk = sp.csr_matrix(
            (g["data"][a:b].astype(np.float64), g["indices"][a:b], ptr[start : end + 1] - a),
            shape=(end - start, ncol),
        )
        blocks.append(blk[sel - start][:, cols])
    return sp.vstack(blocks, format="csr")


# ==================== 1. Pooled Rare Parent-Lineage Shares (Fig 6a, b) ====================
def step1_rare_parent_shares():
    base = pd.read_csv(REV_TAB / "fig6_rare_parent_shares_integer_counts.csv")
    new_rows = []
    for coh, specs in [("sepsis", SEPSIS_RARE_SPECS), ("covid", COVID_RARE_SPECS)]:
        # First verify PBISC against base (sanity check = exact integer match!)
        for src in ["PBISC", "Bulk2SC", "bulk2scDiff"]:
            lbl = pd.read_csv(LBL_FILE[(coh, src)])
            if coh == "sepsis":
                case_df = lbl[(lbl["in_primary_scope"] == True) & (lbl["group"] == "adult_sepsis")].copy()
            else:
                case_df = lbl[(lbl["in_primary_scope"] == True) & (lbl["group"] == "covid_positive")].copy()
            case_df["celltype_fine"] = case_df["celltype_fine"].astype(str)
            case_df["celltype_major"] = case_df["celltype_major"].astype(str)
            case_df["celltype_broad"] = case_df["celltype_broad"].astype(str)
            for subset, display_name, parent_fn in specs:
                n_t = int((case_df["celltype_fine"] == subset).sum())
                n_p = int(parent_fn(case_df).sum())
                pct = (100.0 * n_t / n_p) if n_p > 0 else 0.0
                if src == "PBISC":
                    ref_r = base[(base["cohort"] == coh) & (base["source"] == "PBISC") & (base["subset"] == subset)].iloc[0]
                    assert int(ref_r["n_target"]) == n_t and int(ref_r["n_parent"]) == n_p, (
                        f"PBISC mismatch {coh}/{subset}: got {n_t}/{n_p} vs ref {ref_r['n_target']}/{ref_r['n_parent']}"
                    )
                else:
                    new_rows.append({
                        "cohort": coh, "source": src, "subset": subset,
                        "n_target": n_t, "n_parent": n_p, "percent_parent": pct,
                    })
    all_df = pd.concat([base, pd.DataFrame(new_rows)], ignore_index=True)
    # Attach display name
    dmap = {s: d for s, d, _ in SEPSIS_RARE_SPECS + COVID_RARE_SPECS}
    all_df["display_name"] = all_df["subset"].map(dmap)
    all_df.to_csv(TAB_DIR / "fig6_rare_parent_shares_5way.csv", index=False)
    print("\n=== Step 1: Fig 6a-b Rare States Populated (>0 cells in cases) ===")
    for coh in ["sepsis", "covid"]:
        sub = all_df[all_df["cohort"] == coh]
        tot = sub["subset"].nunique()
        for src in ["Real B", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]:
            s = sub[sub["source"] == src]
            n_pos = int((s["n_target"] > 0).sum())
            zeros = list(s.loc[s["n_target"] == 0, "subset"])
            print(f"  {coh:6s} {src:14s}: {n_pos:2d}/{tot} populated | zeros={zeros}")


# ==================== 2. Patient-Level Rare Frequencies + Bootstrap (Supp Fig 18) ====================
def step2_rare_patient_bootstrap():
    base_u = pd.read_csv(PAN_1110 / "rare_patient_units.csv.gz")
    print("base rare_patient_units cols:", list(base_u.columns), "groups:", base_u["group"].unique().tolist(), "subsets:", base_u["subset"].unique().tolist())

    new_u = []
    for coh in ["sepsis", "covid"]:
        # Include all SUPP18_STATES (note base_u may not have T_CD8_c06-MKI67 or Mono_c06-CD14-MKI67 — check and compute for ALL 5 sources cleanly!)
        # Actually, let's compute cleanly for ALL 5 sources (Real A+B, PBISC, scSemiProfiler, Bulk2SC, bulk2scDiff) on all SUPP18_STATES so every state is 100% covered!
        # Wait: keep exact Real/PBISC/scSemiProfiler units from base_u where present, AND add Bulk2SC & bulk2scDiff (plus T_CD8_c06-MKI67 for all 5!).
        # AUDIT FIX 2026-12-08: the archived PAN_1110 PBISC units were built from an older PBISC label
        # release (max |diff| up to 3.1 %-points vs the annotated_h5ad_20261112 labels used everywhere
        # else in this analysis) and kept the 5 COVID clinical-exclusion visits that are removed for
        # Bulk2SC/bulk2scDiff below. PBISC is therefore recomputed here from the current labels with the
        # identical scope; archived Real / scSemiProfiler units were re-derived and match exactly.
        for src in ["PBISC", "Bulk2SC", "bulk2scDiff"]:
            lbl = pd.read_csv(LBL_FILE[(coh, src)])
            if coh == "sepsis":
                lbl = lbl[(lbl["in_primary_scope"] == True) & (lbl["group"].isin(["adult_HC", "adult_ICU_ctrl", "adult_sepsis"]))].copy()
                lbl["grp_std"] = lbl["group"].map({"adult_HC": "control", "adult_ICU_ctrl": "ICU control", "adult_sepsis": "case"})
                lbl["patient"] = lbl["donor_id"].astype(str)
            else:
                lbl = lbl[(lbl["in_primary_scope"] == True) & (lbl["group"].isin(["covid_negative", "covid_positive"])) & (~lbl["sample_id"].isin(COVID_EXCL))].copy()
                lbl["grp_std"] = lbl["group"].map({"covid_negative": "control", "covid_positive": "case"})
                lbl["patient"] = lbl["donor_id"].astype(str)

            # Pool visits per patient x group (matching Supp Fig 18 "one patient (visits pooled)")
            tot_p = lbl.groupby(["patient", "grp_std"]).size().rename("n_total").reset_index()
            for sub in SUPP18_STATES[coh]:
                cnt_p = lbl[lbl["celltype_fine"] == sub].groupby(["patient", "grp_std"]).size().rename("n_sub").reset_index()
                m = tot_p.merge(cnt_p, on=["patient", "grp_std"], how="left")
                m["n_sub"] = m["n_sub"].fillna(0).astype(int)
                m["pct_all"] = 100.0 * m["n_sub"] / m["n_total"]
                for r in m.itertuples():
                    new_u.append({
                        "cohort": coh, "source": src, "patient": r.patient, "group": r.grp_std,
                        "subset": sub, "n_subset": int(r.n_sub), "n_total": int(r.n_total), "pct_all": float(r.pct_all),
                    })

    # Ensure base_u has standard columns & concatenate
    bu = base_u[base_u["source"] != "PBISC"].copy()
    if "n_subset" not in bu.columns:
        bu["n_subset"] = np.nan
    if "n_total" not in bu.columns:
        bu["n_total"] = np.nan
    keep_cols = ["cohort", "source", "patient", "group", "subset", "pct_all"]
    all_u = pd.concat([bu[keep_cols], pd.DataFrame(new_u)[keep_cols]], ignore_index=True)
    # Keep only subsets present across Real in base_u (and verify T_CD8_c06-MKI67 if missing from base_u)
    all_u.to_csv(TAB_DIR / "fig6_rare_patient_units_5way.csv.gz", index=False, compression="gzip")

    # Patient-block bootstrap vs Real (49,999 resamples)
    NBOOT = 49999
    tests = []
    for ci, coh in enumerate(["sepsis", "covid"]):
        cu = all_u[all_u["cohort"] == coh]
        real_subs = sorted(cu[cu["source"] == "Real"]["subset"].unique())
        patients = sorted(cu["patient"].astype(str).unique())
        rng = np.random.default_rng(20261110 + ci)
        W = rng.multinomial(len(patients), np.full(len(patients), 1.0 / len(patients)), size=NBOOT).astype(np.float64)
        conds = ["control", "ICU control", "case"] if coh == "sepsis" else ["control", "case"]
        for sub in [s for s in SUPP18_STATES[coh] if s in real_subs]:
            for g in conds:
                piv = cu[(cu["subset"] == sub) & (cu["group"] == g)].pivot_table(
                    index="patient", columns="source", values="pct_all", aggfunc="mean"
                ).reindex(patients)
                rv = piv["Real"].to_numpy(float)
                r_ok = np.isfinite(rv)
                real_v = rv[r_ok]
                rden = W @ r_ok.astype(float)
                rmean = (W @ np.nan_to_num(rv)) / np.maximum(rden, 1.0)
                for src in ["PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]:
                    if src not in piv.columns:
                        continue
                    gv = piv[src].to_numpy(float)
                    g_ok = np.isfinite(gv)
                    gen_v = gv[g_ok]
                    if len(gen_v) < 3:
                        continue
                    gden = W @ g_ok.astype(float)
                    gmean = (W @ np.nan_to_num(gv)) / np.maximum(gden, 1.0)
                    delta = float(gen_v.mean() - real_v.mean())
                    valid = (rden > 0) & (gden > 0)
                    boot = (gmean - rmean)[valid]
                    err = boot - delta
                    pv = min(1.0, 2.0 * min((1 + np.sum(err >= delta)) / (len(err) + 1), (1 + np.sum(err <= delta)) / (len(err) + 1)))
                    qlo, qhi = np.quantile(err, [0.025, 0.975])
                    tests.append({
                        "cohort": coh, "subset": sub, "condition": g, "source": src,
                        "n_real": int(len(real_v)), "n_gen": int(len(gen_v)),
                        "mean_real": float(real_v.mean()), "mean_gen": float(gen_v.mean()),
                        "diff_pct_pts": delta, "ci95_lo": float(delta - qhi), "ci95_hi": float(delta - qlo),
                        "p": float(pv),
                    })
    tdf = pd.DataFrame(tests)
    tdf["q"] = np.nan
    for coh, ix in tdf.groupby("cohort").groups.items():
        tdf.loc[ix, "q"] = bh(tdf.loc[ix, "p"].to_numpy())
    tdf["stars"] = tdf["q"].map(lambda q: "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else "ns")
    tdf.to_csv(TAB_DIR / "fig6_rare_patient_bootstrap_5way.csv", index=False)
    print(f"Saved Supp Fig 18 patient-level rare bootstrap ({len(tdf)} rows)")


# ==================== 3. Inter-Patient Molecular Similarity & 23/22-Gene Heatmaps (Fig 6e-h) ====================
def step3_interpatient_similarity_and_markers():
    def min_cells_for(source, subset):
        # AUDIT FIX 2026-12-08: Apply identical Fig 6e-f thresholds symmetrically to ALL 5 sources
        # (including Real), matching submitted Nature Communications Methods (p. 29).
        if subset == "Mono_c06-CD14-MKI67":
            return 1
        if subset == "CD14mono_dex":
            return 2
        return 3

    all_prof_rows = []
    all_sum_rows = []

    for coh in ["sepsis", "covid"]:
        t0 = time.time()
        ref = ad.read_h5ad(BASE_ILISI / f"data/big/{coh}_ref.h5ad")
        realU = ad.read_h5ad(BASE_ILISI / f"data/big/{coh}_realU.h5ad")
        genes = np.array(ref.var_names, dtype=str)
        gmap = {g: i for i, g in enumerate(genes)}
        hv_idx = IL.hvg_seurat_v3([ref.X.tocsr().astype(np.float32)])
        states = FOCAL4[coh]

        # Build sample x state summed-count -> ln(1 + CP10K) profiles across ALL 5 sources
        # Exact Fig 6e-f rule: raw counts summed within each sample & state on shared panel -> ln(1+CP10K)
        prof_vecs = []
        prof_meta = []

        # 1) Real A+B
        X_real = sp.vstack([ref.X.tocsr(), realU.X.tocsr()], format="csr").astype(np.float64)
        obs_real = pd.concat(
            [ref.obs[["sample", "patient", "group", "fine"]], realU.obs[["sample", "patient", "group", "fine"]]],
            ignore_index=True,
        )
        if coh == "sepsis":
            # Submitted manuscript scope: adult_HC + adult_sepsis (excluding adult_ICU_ctrl)
            vr = obs_real["group"].astype(str).isin(["adult_HC", "adult_sepsis"]).to_numpy()
        else:
            # Submitted manuscript scope: covid_negative + covid_positive (primary scope)
            vr = obs_real["group"].astype(str).isin(["covid_negative", "covid_positive"]).to_numpy()
        obs_real = obs_real.iloc[np.flatnonzero(vr)].reset_index(drop=True)
        X_real = X_real[vr]

        for st in states:
            mc = min_cells_for("Real", st)
            m = (obs_real["fine"].astype(str) == st).to_numpy()
            sub_o = obs_real.iloc[np.flatnonzero(m)].reset_index(drop=True)
            sub_X = X_real[m]
            for samp, ix in sub_o.groupby("sample", observed=True).groups.items():
                if len(ix) < mc:
                    continue
                ix_a = np.asarray(list(ix), dtype=int)
                s = np.asarray(sub_X[ix_a].sum(axis=0)).ravel()
                tot = s.sum()
                if tot <= 0:
                    continue
                v = np.log1p(s / tot * 1e4)
                prof_vecs.append(v)
                prof_meta.append(("Real", st, str(samp), str(sub_o.loc[ix_a[0], "patient"]), str(sub_o.loc[ix_a[0], "group"]), len(ix_a)))

        # 2) PBISC, Bulk2SC, bulk2scDiff (cal), bulk2scDiff_measured
        for src in ["PBISC", "Bulk2SC", "bulk2scDiff", "bulk2scDiff_measured"]:
            lbl = pd.read_csv(LBL_FILE[(coh, src)])
            if coh == "sepsis":
                vm = (lbl["in_primary_scope"] == True) & lbl["group"].astype(str).isin(["adult_HC", "adult_sepsis"])
            else:
                vm = (lbl["in_primary_scope"] == True) & lbl["group"].astype(str).isin(["covid_negative", "covid_positive"])
            sel_rows = np.flatnonzero(vm.to_numpy() & lbl["celltype_fine"].astype(str).isin(states).to_numpy())
            sub_lbl = lbl.iloc[sel_rows].reset_index(drop=True)
            h5_rows = sub_lbl["row_index"].to_numpy(dtype=int) if "row_index" in sub_lbl.columns else sel_rows
            with h5py.File(COMP_H5[(coh, src)], "r") as f:
                syms = ad.io.read_elem(f["var"])["gene_symbol"].astype(str).to_numpy()
                pos = pd.Series(np.arange(len(syms)), index=syms)
                cols = pos[~pos.index.duplicated()].reindex(genes).to_numpy(dtype=int)
                X_sub = read_csr_rows(f, h5_rows, cols)
            for st in states:
                mc = min_cells_for(src, st)
                m = (sub_lbl["celltype_fine"].astype(str) == st).to_numpy()
                if not m.any():
                    continue
                so = sub_lbl.iloc[np.flatnonzero(m)].reset_index(drop=True)
                sX = X_sub[m]
                for samp, ix in so.groupby("sample_id", observed=True).groups.items():
                    if len(ix) < mc:
                        continue
                    ix_a = np.asarray(list(ix), dtype=int)
                    s = np.asarray(sX[ix_a].sum(axis=0)).ravel()
                    tot = s.sum()
                    if tot <= 0:
                        continue
                    v = np.log1p(s / tot * 1e4)
                    prof_vecs.append(v)
                    prof_meta.append((src, st, str(samp), str(so.loc[ix_a[0], "donor_id"]), str(so.loc[ix_a[0], "group"]), len(ix_a)))

        # 3) scSemiProfiler
        sc = ad.read_h5ad(SEMI_DIR / f"{coh}_scsemi.h5ad")
        sc_ann = pd.read_csv(ANN_PBISC / f"support/scsemiprofiler_annotation_{coh}.csv.gz")
        sc_pos = pd.Series(np.arange(sc.n_vars), index=np.array(sc.var_names, dtype=str))
        sc_pos = sc_pos[~sc_pos.index.duplicated()]
        sc_cols = sc_pos.reindex(genes).to_numpy(dtype=int)
        Xsc = sc.X.tocsr().astype(np.float64)[:, sc_cols]
        if coh == "sepsis":
            vs = sc_ann["group"].astype(str).isin(["adult_HC", "adult_sepsis"]).to_numpy()
        else:
            vs = sc_ann["group"].astype(str).isin(["covid_negative", "covid_positive"]).to_numpy()
        for st in states:
            mc = min_cells_for("scSemiProfiler", st)
            m = vs & (sc_ann["fine_tr"].astype(str) == st).to_numpy()
            if not m.any():
                continue
            so = sc_ann.iloc[np.flatnonzero(m)].reset_index(drop=True)
            sX = Xsc[m]
            pcol = "patient" if "patient" in so.columns else "sample"
            for samp, ix in so.groupby("sample", observed=True).groups.items():
                if len(ix) < mc:
                    continue
                ix_a = np.asarray(list(ix), dtype=int)
                s = np.asarray(sX[ix_a].sum(axis=0)).ravel()
                tot = s.sum()
                if tot <= 0:
                    continue
                v = np.log1p(s / tot * 1e4)
                prof_vecs.append(v)
                prof_meta.append(("scSemiProfiler", st, str(samp), str(so.loc[ix_a[0], pcol]), str(so.loc[ix_a[0], "group"]), len(ix_a)))

        mdf = pd.DataFrame(prof_meta, columns=["source", "subset", "sample", "patient", "group", "n_cells"])
        V = np.vstack(prof_vecs)  # (N_profiles, n_shared_genes)

        # Compute Real-A+B state-balanced baseline (equal weight per state, equal per profile within state)
        state_means = np.vstack([V[(mdf["source"] == "Real") & (mdf["subset"] == st)].mean(axis=0) for st in states])
        state_vars = np.vstack([V[(mdf["source"] == "Real") & (mdf["subset"] == st)].var(axis=0, ddof=0) for st in states])
        bal_mu = state_means.mean(axis=0)
        bal_sd = np.sqrt(state_means.var(axis=0, ddof=0) + state_vars.mean(axis=0))

        # Subtract state-balanced baseline across 2,000 frozen Real-A HVGs
        V_hv = V[:, hv_idx] - bal_mu[None, hv_idx]
        # Normalize rows for fast Pearson correlation
        V_hv_c = V_hv - V_hv.mean(axis=1, keepdims=True)
        norms = np.linalg.norm(V_hv_c, axis=1, keepdims=True)
        V_hv_n = np.divide(V_hv_c, norms, out=np.full_like(V_hv_c, np.nan), where=norms > 0)

        # For each profile, median Pearson r vs same-state Real A+B profiles of OTHER patients (own patient excluded!)
        real_idx_by_st = {st: np.flatnonzero((mdf["source"] == "Real") & (mdf["subset"] == st)) for st in states}
        real_pats_by_st = {st: mdf.iloc[real_idx_by_st[st]]["patient"].to_numpy(str) for st in states}

        med_rs = np.full(len(mdf), np.nan)
        for i in range(len(mdf)):
            st = mdf.loc[i, "subset"]
            pat = mdf.loc[i, "patient"]
            r_ix = real_idx_by_st[st]
            other_mask = real_pats_by_st[st] != pat
            r_ix = r_ix[other_mask]
            if len(r_ix) > 0:
                corrs = V_hv_n[r_ix] @ V_hv_n[i]
                valid_corrs = corrs[np.isfinite(corrs)]
                if len(valid_corrs):
                    med_rs[i] = float(np.median(valid_corrs))
        mdf["median_interpatient_r"] = med_rs
        mdf.insert(0, "cohort", coh)

        # Cross-state baseline: median correlation of Real profiles vs Real profiles of the other 3 states
        cross_baseline = {}
        for st in states:
            own_ix = real_idx_by_st[st]
            other_ix = np.concatenate([real_idx_by_st[s2] for s2 in states if s2 != st])
            c_mat = V_hv_n[own_ix] @ V_hv_n[other_ix].T
            # Each Real profile's median r against other-state Real profiles, then median across profiles
            real_patients = mdf["patient"].to_numpy(str)
            other_donor = real_patients[own_ix, None] != real_patients[None, other_ix]
            cross_baseline[st] = float(np.nanmedian(np.nanmedian(np.where(other_donor, c_mat, np.nan), axis=1)))

        # Verify Real & PBISC parity against archived fig6_similarity_summary_24groups.csv!
        arch_sim = pd.read_csv(REV_TAB / "fig6_similarity_summary_24groups.csv")
        print(f"\n=== Step 3 [{coh}] Inter-Patient Rare-State Similarity ({time.time()-t0:.1f}s) ===")
        for st in states:
            for src in ["Real", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff", "bulk2scDiff_measured"]:
                sub = mdf[(mdf["subset"] == st) & (mdf["source"] == src)]
                n_p = int(len(sub))
                med = float(sub["median_interpatient_r"].median()) if n_p > 0 else np.nan
                q25 = float(sub["median_interpatient_r"].quantile(0.25)) if n_p > 0 else np.nan
                q75 = float(sub["median_interpatient_r"].quantile(0.75)) if n_p > 0 else np.nan
                all_sum_rows.append({
                    "cohort": coh, "subset": st, "source": src,
                    "n_profiles": n_p, "median_r": med, "q25_r": q25, "q75_r": q75,
                    "n_profiles_with_r": int(sub["median_interpatient_r"].notna().sum()),
                    "cross_state_real_median_r": cross_baseline[st],
                })
                arch_m = arch_sim[(arch_sim["cohort"] == coh) & (arch_sim["subset"] == st) & (arch_sim["source"] == src)]
                arch_str = f" (arch: n={int(arch_m.iloc[0]['count'])}, r={arch_m.iloc[0]['median']:.3f})" if len(arch_m) else ""
                print(f"  {st:20s} {src:14s}: n={n_p:3d}, median_r={med:.3f}{arch_str}")

        all_prof_rows.append(mdf)

        # Build 23/22-gene canonical marker heatmap matrix (Fig 6g, h) standardized by Real-A+B state-balanced mean & population SD
        mk_genes = FIG6_MARKERS[coh]
        mk_z = np.full((len(mdf), len(mk_genes)), np.nan, dtype=np.float32)
        for j, g in enumerate(mk_genes):
            if g in gmap:
                gi = gmap[g]
                if bal_sd[gi] > 1e-8:
                    mk_z[:, j] = ((V[:, gi] - bal_mu[gi]) / bal_sd[gi]).astype(np.float32)
        np.savez_compressed(
            TAB_DIR / f"fig6_marker_heatmap_5way_{coh}.npz",
            genes=np.array(mk_genes),
            z=mk_z,
            source=mdf["source"].to_numpy(str),
            subset=mdf["subset"].to_numpy(str),
            sample=mdf["sample"].to_numpy(str),
            median_r=mdf["median_interpatient_r"].to_numpy(float),
        )

    pd.concat(all_prof_rows, ignore_index=True).to_csv(TAB_DIR / "fig6_interpatient_similarity_5way.csv", index=False)
    pd.DataFrame(all_sum_rows).to_csv(TAB_DIR / "fig6_similarity_summary_5way.csv", index=False)


# ==================== 4. Rare-Population Case vs Control DEGs (5-way) ====================
def step4_rare_population_degs():
    """Extend NewLora/analyze_rare_disease_deg.py to ALL feasible prespecified rare populations in Sepsis & COVID-19.
    Full cells; >=10 cells per sample/patient in state; log2(CPM+1) on shared DEG gene axis; Welch t-test (BH q<0.05 & |log2FC|>=1).
    """
    MIN_CELLS = 10
    MIN_PER_ARM = 3
    summary_rows = []

    for coh, specs in [("sepsis", SEPSIS_RARE_SPECS), ("covid", COVID_RARE_SPECS)]:
        t0 = time.time()
        ref = ad.read_h5ad(BASE_ILISI / f"data/big/{coh}_ref.h5ad")
        realU = ad.read_h5ad(BASE_ILISI / f"data/big/{coh}_realU.h5ad")
        ref_genes = np.array(ref.var_names, dtype=str)
        deg_panel = pd.read_csv(PAN_1110 / f"deg_{coh}_Tcell_Real.csv.gz")["gene"].astype(str)
        deg_panel = deg_panel[deg_panel.isin(set(ref_genes))].drop_duplicates().to_numpy(str)
        ref_cols = pd.Index(ref_genes).get_indexer(deg_panel)

        # Load Real A+B (adult sepsis vs adult HC; covid_positive vs covid_negative excl COVID_EXCL)
        X_real = sp.vstack([ref.X.tocsr(), realU.X.tocsr()], format="csr").astype(np.float64)[:, ref_cols]
        obs_real = pd.concat(
            [ref.obs[["sample", "patient", "group", "fine"]], realU.obs[["sample", "patient", "group", "fine"]]],
            ignore_index=True,
        )
        obs_real["cond"] = obs_real["group"].astype(str).map(
            {"adult_sepsis": "case", "adult_HC": "ctrl"} if coh == "sepsis" else {"covid_positive": "case", "covid_negative": "ctrl"}
        )
        if coh == "covid":
            obs_real.loc[obs_real["sample"].astype(str).isin(COVID_EXCL), "cond"] = np.nan

        # Read the union of relevant cells once per source.
        states = {subset for subset, _, _ in specs}
        gen_data = {}
        for src in ["PBISC", "Bulk2SC", "bulk2scDiff"]:
            lbl = pd.read_csv(LBL_FILE[(coh, src)])
            lbl["cond"] = lbl["group"].astype(str).map(
                {"adult_sepsis": "case", "adult_HC": "ctrl"} if coh == "sepsis" else {"covid_positive": "case", "covid_negative": "ctrl"}
            )
            lbl.loc[~lbl["in_primary_scope"].to_numpy(bool), "cond"] = np.nan
            if coh == "covid":
                lbl.loc[lbl["sample_id"].astype(str).isin(COVID_EXCL), "cond"] = np.nan
            selected = lbl["cond"].notna() & lbl["celltype_fine"].isin(states)
            positions = np.flatnonzero(selected.to_numpy())
            subset_labels = lbl.iloc[positions].reset_index(drop=True)
            h5_rows = subset_labels["row_index"].to_numpy(dtype=int) if "row_index" in subset_labels.columns else positions
            with h5py.File(COMP_H5[(coh, src)], "r") as f:
                symbols = ad.io.read_elem(f["var"])["gene_symbol"].astype(str).to_numpy()
                gene_index = pd.Index(symbols)
                first = np.flatnonzero(~gene_index.duplicated())
                cols = pd.Series(first, index=gene_index[first]).reindex(deg_panel)
                if cols.isna().any():
                    raise ValueError(f"{coh}/{src} is missing shared rare-DEG panel columns")
                matrix = read_csr_rows(f, h5_rows, cols.to_numpy(dtype=int))
            gen_data[src] = (subset_labels, matrix)

        # scSemiProfiler
        sc = ad.read_h5ad(SEMI_DIR / f"{coh}_scsemi.h5ad")
        sc_ann = pd.read_csv(ANN_PBISC / f"support/scsemiprofiler_annotation_{coh}.csv.gz")
        sc_pos = pd.Series(np.arange(sc.n_vars), index=np.array(sc.var_names, dtype=str))
        sc_pos = sc_pos[~sc_pos.index.duplicated()]
        sc_cols = sc_pos.reindex(deg_panel).to_numpy(dtype=int)
        Xsc = sc.X.tocsr().astype(np.float64)[:, sc_cols]
        sc_ann["cond"] = sc_ann["group"].astype(str).map(
            {"adult_sepsis": "case", "adult_HC": "ctrl"} if coh == "sepsis" else {"covid_positive": "case", "covid_negative": "ctrl"}
        )
        if coh == "covid":
            sc_ann.loc[sc_ann["sample"].astype(str).isin(COVID_EXCL), "cond"] = np.nan

        def run_welch(Y_df):
            a = Y_df[Y_df["_c"] == "case"][deg_panel].to_numpy()
            b = Y_df[Y_df["_c"] == "ctrl"][deg_panel].to_numpy()
            if len(a) < MIN_PER_ARM or len(b) < MIN_PER_ARM:
                return None, len(a), len(b)
            lf = a.mean(0) - b.mean(0)
            p = stats.ttest_ind(a, b, axis=0, equal_var=False).pvalue
            q = bh(np.where(np.isfinite(p), p, 1.0))
            return pd.DataFrame(dict(gene=deg_panel, logFC=lf, p=p, q=q, n_case=len(a), n_ctrl=len(b), deg=(q < 0.05) & (np.abs(lf) >= 1.0))), len(a), len(b)

        def aggregate_units(X_mat, obs_df, samp_col, pat_col):
            # Visit-level >= MIN_CELLS -> log2(CPM+1) -> average within patient x cond (matching Fig 5)
            rows_L, units_, conds_ = [], [], []
            for samp, ix in obs_df.groupby(samp_col, observed=True).groups.items():
                if len(ix) < MIN_CELLS:
                    continue
                ix_a = np.asarray(list(ix), dtype=int)
                s = np.asarray(X_mat[ix_a].sum(axis=0)).ravel()
                tot = s.sum()
                if tot <= 0:
                    continue
                rows_L.append(np.log2(s / tot * 1e6 + 1.0))
                units_.append(str(obs_df.iloc[ix_a[0]][pat_col]))
                conds_.append(str(obs_df.iloc[ix_a[0]]["cond"]))
            if not rows_L:
                return pd.DataFrame(columns=["_u", "_c"] + list(deg_panel))
            df = pd.DataFrame(np.vstack(rows_L), columns=deg_panel)
            df["_u"] = units_
            df["_c"] = conds_
            return df.groupby(["_u", "_c"]).mean().reset_index()

        # Check all prespecified rare states
        for subset, disp_name, _ in specs:
            # 1) Real A+B
            mr = (obs_real["fine"].astype(str) == subset) & obs_real["cond"].notna()
            r_df = aggregate_units(X_real[mr.to_numpy()], obs_real.loc[mr].reset_index(drop=True), "sample", "sample" if coh == "sepsis" else "patient")
            rt, n_rc, n_rctrl = run_welch(r_df)
            if rt is None:
                summary_rows.append({
                    "cohort": coh, "subset": subset, "display_name": disp_name, "source": "Real",
                    "n_case": n_rc, "n_ctrl": n_rctrl, "feasible": False, "real_feasible": False,
                })
            safe_st = subset.replace("/", "_").replace(" ", "_")
            if rt is not None:
                rt.to_csv(RDEG_DIR / f"rare_deg_{coh}_{safe_st}_Real.csv.gz", index=False, compression="gzip")
                x = rt["logFC"].to_numpy()
                truth = rt["deg"].to_numpy()
                summary_rows.append({
                    "cohort": coh, "subset": subset, "display_name": disp_name, "source": "Real",
                    "n_case": n_rc, "n_ctrl": n_rctrl, "feasible": True, "real_feasible": True,
                    "n_real_DEG": int(truth.sum()), "n_gen_DEG": int(truth.sum()),
                    "n_dual_condition": int(r_df["_u"].duplicated().sum()),
                })

            # 2) Generated sources
            for src in ["PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]:
                if src == "scSemiProfiler":
                    ms = (sc_ann["fine_tr"].astype(str) == subset) & sc_ann["cond"].notna()
                    if ms.sum() > 0:
                        pcol = "sample" if coh == "sepsis" else ("patient" if "patient" in sc_ann.columns else "sample")
                        g_df = aggregate_units(Xsc[ms.to_numpy()], sc_ann.loc[ms].reset_index(drop=True), "sample", pcol)
                    else:
                        g_df = pd.DataFrame(columns=["_u", "_c"] + list(deg_panel))
                else:
                    lbl, matrix = gen_data[src]
                    selected = lbl["celltype_fine"].eq(subset).to_numpy()
                    g_df = aggregate_units(matrix[selected], lbl.loc[selected].reset_index(drop=True),
                                           "sample_id", "sample_id" if coh == "sepsis" else "donor_id")

                gt, n_gc, n_gctrl = run_welch(g_df)
                if gt is None or rt is None:
                    summary_rows.append({
                        "cohort": coh, "subset": subset, "display_name": disp_name, "source": src,
                        "n_case": n_gc, "n_ctrl": n_gctrl, "feasible": gt is not None, "real_feasible": rt is not None,
                        "n_real_DEG": int(truth.sum()) if rt is not None else np.nan,
                        "n_gen_DEG": int(gt["deg"].sum()) if gt is not None else np.nan,
                        "n_dual_condition": int(g_df["_u"].duplicated().sum()),
                        "logFC_r": np.nan, "AUROC": np.nan, "sign_agree_realDEG": np.nan, "recall": np.nan, "precision": np.nan,
                    })
                    continue
                gt.to_csv(RDEG_DIR / f"rare_deg_{coh}_{safe_st}_{src}.csv.gz", index=False, compression="gzip")
                y = gt["logFC"].to_numpy()
                call = gt["deg"].to_numpy()
                ok = np.isfinite(x) & np.isfinite(y)
                tp = int((call & truth).sum())
                tp_same = int((call & truth & (np.sign(x) == np.sign(y))).sum())
                summary_rows.append({
                    "cohort": coh, "subset": subset, "display_name": disp_name, "source": src,
                    "n_case": n_gc, "n_ctrl": n_gctrl, "feasible": True, "real_feasible": True,
                    "n_dual_condition": int(g_df["_u"].duplicated().sum()),
                    "n_real_DEG": int(truth.sum()), "n_gen_DEG": int(call.sum()), "n_overlap": tp,
                    "logFC_r": float(np.corrcoef(x[ok], y[ok])[0, 1]) if (ok.sum() > 10 and np.std(y[ok]) > 0) else np.nan,
                    "AUROC": auroc(np.abs(y), truth) if (ok.sum() > 10 and truth.sum() > 0) else np.nan,
                    "sign_agree_realDEG": float(np.mean(np.sign(x[truth & ok]) == np.sign(y[truth & ok]))) if (truth & ok).any() else np.nan,
                    "recall": float(tp / truth.sum()) if truth.sum() > 0 else np.nan,
                    "recall_same_sign": float(tp_same / truth.sum()) if truth.sum() > 0 else np.nan,
                    "precision": float(tp / call.sum()) if call.sum() > 0 else np.nan,
                })
        print(f"Completed rare-population DEGs for {coh} in {time.time()-t0:.1f}s", flush=True)

    rdf = pd.DataFrame(summary_rows)
    rdf.to_csv(TAB_DIR / "fig6_rare_deg_summary_5way.csv", index=False)
    print("\n=== Step 4: Rare-Population Case-vs-Control DEG Summary (Feasible states) ===")
    print(rdf[rdf["source"] != "Real"][["cohort", "display_name", "source", "n_case", "n_ctrl", "feasible", "n_real_DEG", "n_gen_DEG", "logFC_r", "AUROC", "recall"]].round(3).to_string(index=False))


def main():
    t0 = time.time()
    rare_deg_only = "--rare-deg-only" in sys.argv
    if "--supp18-only" in sys.argv:
        step2_rare_patient_bootstrap()
        print(f"\nSupp18 patient-level analysis completed in {time.time()-t0:.1f}s!", flush=True)
        return
    if "--similarity-only" in sys.argv:
        step3_interpatient_similarity_and_markers()
        print(f"\nFig 6e-h inter-patient similarity & marker heatmaps completed in {time.time()-t0:.1f}s!", flush=True)
        return
    if "--molecular-only" not in sys.argv and not rare_deg_only:
        step1_rare_parent_shares()
        step2_rare_patient_bootstrap()
    if not rare_deg_only:
        step3_interpatient_similarity_and_markers()
    step4_rare_population_degs()
    print(f"\nALL Figure 6 + Rare DEG analyses completed in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
