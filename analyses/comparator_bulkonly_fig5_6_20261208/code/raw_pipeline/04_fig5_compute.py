"""Full 5-way Figure 5 (+ Supplementary Figs. 14-17) statistical analysis pipeline:
Sources: Real (Real B / Real full), PBISC, scSemiProfiler, Bulk2SC, bulk2scDiff (cal) [+ bulk2scDiff_measured 60k sensitivity].

Computes and saves:
  1. tables/fig5_pre_pca_ilisi_5way.csv (pre-PCA iLISI against Real A, 3 query seeds)
  2. tables/fig5_composition_5way_units.csv, fig5_composition_5way_summary.csv, fig5_composition_5way_bootstrap.csv
     (6-type donor-balanced composition + 49,999-resample centered patient-block bootstrap BH q vs Real B)
  3. tables/fig5_published_disease_signals_5way.csv
     (7 Ye et al. 2026 Sepsis + 7 Stephenson et al. 2025 COVID-19 published programs, donor-condition Welch t-test)
  4. tables/fig5_deg_fidelity_5way.csv + tables/deg_5way/deg_{coh}_{ct}_{src}.csv.gz + sensitivity tables
     (shared-panel Welch pseudobulk DEG, full-cell and single-condition-donor sensitivity)
  5. tables/fig5_supp15_12gene_heatmaps_{coh}.npz
     (12 fixed disease-program genes per T/B/Mono/NK lineage, Real-B-standardized z-scores across all 5 sources)
"""
import json
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

ROOT = Path(r"F:\PBISC")
sys.path.insert(0, str(ROOT / ".analysis_runtime"))

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
from scipy.stats import rankdata

BASE_ILISI = ROOT / "bulkonly_lora5_20261006/analysis/integration_report_20261012/ilisi_floor_20261021"
SEMI_DIR = ROOT / "bulkonly_lora5_20261006/analysis/integration_report_20261012/three_model_20261022/data"
ANN_PBISC = ROOT / "deliverables/annotated_h5ad_20261112"
PAN_1110 = ROOT / "deliverables/manuscript_real_pbisc_scsemi_20261110/panels"
GEN_REL_PB = ROOT / "deliverables/gen_reliability_and_supp12_agent_pack_20261125/01_fig5_gen_reliability/data_pb"
REV_TAB = ROOT / "deliverables/nature_submission_fig4_7_reviewed_20261126/tables"
COMP_DIR = ROOT / "comparator_bulkonly_20261206"
OUT_ROOT = ROOT / "comparator_bulkonly_fig5_6_analysis_20261207"
TAB_DIR = OUT_ROOT / "tables"
DEG_DIR = TAB_DIR / "deg_5way"
PB_DIR = OUT_ROOT / "annotated/pseudobulks"
for d in (TAB_DIR, DEG_DIR, PB_DIR):
    d.mkdir(parents=True, exist_ok=True)

CT6 = ["T cell", "B cell", "Monocyte", "NK cell", "DC", "Other"]
CT4 = ["T cell", "B cell", "NK cell", "Monocyte"]
CT4_FILE = {"T cell": "Tcell", "B cell": "Bcell", "NK cell": "NKcell", "Monocyte": "Monocyte"}
COVID_EXCL = {"C126_positive_5", "C126_positive_9", "C126_positive_11", "C141_negative", "C58_positive_2"}

COMP_H5 = {
    ("sepsis", "Bulk2SC"): COMP_DIR / "ye2026_sepsis/bulk2sc_ye2026_sepsis_fig5ref_K4000.h5ad",
    ("sepsis", "bulk2scDiff"): COMP_DIR / "ye2026_sepsis/bulk2scdiff_cal_ye2026_sepsis_fig5ref_K4000.h5ad",
    ("sepsis", "bulk2scDiff_measured"): COMP_DIR / "ye2026_sepsis/bulk2scdiff_measured_ye2026_sepsis_fig5ref_K4000.h5ad",
    ("covid", "Bulk2SC"): COMP_DIR / "imperial_eskd/bulk2sc_imperial_eskd_fig5ref_K4000.h5ad",
    ("covid", "bulk2scDiff"): COMP_DIR / "imperial_eskd/bulk2scdiff_cal_imperial_eskd_fig5ref_K4000.h5ad",
    ("covid", "bulk2scDiff_measured"): COMP_DIR / "imperial_eskd/bulk2scdiff_measured_imperial_eskd_fig5ref_K4000.h5ad",
}

LBL_FILE = {
    ("sepsis", "PBISC"): ANN_PBISC / "tables/cell_labels_sepsis.csv.gz",
    ("covid", "PBISC"): ANN_PBISC / "tables/cell_labels_covid.csv.gz",
    ("sepsis", "Bulk2SC"): OUT_ROOT / "annotated/cell_labels_bulk2sc_sepsis.csv.gz",
    ("covid", "Bulk2SC"): OUT_ROOT / "annotated/cell_labels_bulk2sc_covid.csv.gz",
    ("sepsis", "bulk2scDiff"): OUT_ROOT / "annotated/cell_labels_bulk2scdiff_cal_sepsis.csv.gz",
    ("covid", "bulk2scDiff"): OUT_ROOT / "annotated/cell_labels_bulk2scdiff_cal_covid.csv.gz",
    ("sepsis", "bulk2scDiff_measured"): OUT_ROOT / "annotated/cell_labels_bulk2scdiff_measured_sepsis_pub60k.csv.gz",
    ("covid", "bulk2scDiff_measured"): OUT_ROOT / "annotated/cell_labels_bulk2scdiff_measured_covid_pub60k.csv.gz",
}

# Exact 12 fixed disease-program genes per cell type (Supp Fig 15b-i & Fig 5p-q outlined genes)
FIXED12 = {
    ("sepsis", "T cell"): ["NFKBIA", "SOCS3", "NFKBIZ", "PIM1", "CISH", "STAT2", "GBP4", "IFIT1", "RASGRP1", "ITGAL", "SH2D1A", "CD3G"],
    ("sepsis", "B cell"): ["NFKBIA", "CDKN1A", "RHOB", "SOCS3", "SESN1", "FKBP5", "IFIT1", "MEF2C", "SYK", "TLR10", "PRKCB", "PLD4"],
    ("sepsis", "Monocyte"): ["C1QB", "IL1R2", "C1QA", "CXCL2", "HLA-DQB1", "HLA-DRA", "HLA-DQA1", "HLA-DPB1", "IFITM2", "STAT2", "GBP5", "STAT1"],
    ("sepsis", "NK cell"): ["CCL4", "NFKBIA", "CCL3", "TNF", "KIR2DL4", "TNFRSF18", "IL2RB", "IL18RAP", "RHOB", "ATF3", "CDKN1A", "FKBP5"],
    ("covid", "T cell"): ["IFI6", "ISG15", "IFI44L", "MX1", "XAF1", "IRF7", "IFIT3", "OAS1", "CISH", "LAG3", "PIM1", "NR4A2"],
    ("covid", "B cell"): ["IFI44L", "IFITM1", "IFI6", "ISG15", "XAF1", "MX1", "IFIT3", "STAT1", "CD38", "FCRL5", "GPR183", "NR4A2"],
    ("covid", "Monocyte"): ["IFI27", "IFITM1", "ISG15", "IFI6", "MX1", "IFIT3", "PLAC8", "S100A8", "S100A9", "CD163", "S100A12", "IL1B"],
    ("covid", "NK cell"): ["IFI6", "IFI44L", "MX1", "ISG15", "XAF1", "IFIT3", "OAS1", "IRF7", "LAG3", "FOS", "NR4A2", "NFKBIA"],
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


def ols_slope(x, y):
    vx = np.var(x, ddof=1)
    return float(np.cov(x, y)[0, 1] / vx) if vx > 0 else np.nan


# ==================== 1. Consolidate pre-PCA iLISI ====================
def step1_ilisi():
    base = pd.read_csv(TAB_DIR / "ilisi_baselines.csv")
    rows = base.to_dict("records")
    name_map = {
        "bulk2sc": "Bulk2SC",
        "bulk2scdiff_cal": "bulk2scDiff",
        "bulk2scdiff_measured": "bulk2scDiff_measured",
    }
    for coh in ["sepsis", "covid"]:
        for mkey, label in name_map.items():
            jp = OUT_ROOT / f"annotated/{mkey}_{coh}_chunks/ilisi_pub60k.json"
            if jp.exists():
                d = json.loads(jp.read_text(encoding="utf-8"))
                d["source"] = label
                rows.append(d)
    df = pd.DataFrame(rows)
    order = ["Real B", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff", "bulk2scDiff_measured"]
    df["order"] = df["source"].map({s: i for i, s in enumerate(order)})
    df = df.sort_values(["cohort", "order"]).drop(columns=["order"]).reset_index(drop=True)
    df.to_csv(TAB_DIR / "fig5_pre_pca_ilisi_5way.csv", index=False)
    print("\n=== Step 1: pre-PCA iLISI ===")
    print(df[["cohort", "source", "ilisi_mean_of_medians", "ilisi_sd_of_medians", "own_source_frac_mean"]].round(4).to_string(index=False))


# ==================== 2. Composition (Fig 5j, k, m & Supp 15a) ====================
def step2_composition():
    # Start with exact verified donor x condition units for Real B and PBISC; recompute
    # scSemiProfiler using Real-A post-Harmony 30-NN transferred broad labels (six_tr) so ALL
    # generated methods share one uniform label-transfer scheme across Figures 5 and 6.
    base_units = pd.read_csv(REV_TAB / "fig5_donor_condition_297units_composition.csv")
    base_units = base_units[base_units["source"] != "scSemiProfiler"].copy()
    new_units = []
    for coh in ["sepsis", "covid"]:
        # Recompute scSemiProfiler donor x condition composition using Real-A transferred six_tr labels
        sc_ann = pd.read_csv(ANN_PBISC / f"support/scsemiprofiler_annotation_{coh}.csv.gz")
        sc_ann["cond"] = sc_ann["group"].astype(str).map(
            {"adult_sepsis": "case", "adult_HC": "control"}
            if coh == "sepsis"
            else {"covid_positive": "case", "covid_negative": "control"}
        )
        sc_ann = sc_ann[sc_ann["cond"].notna()].copy()
        vc_sc = pd.crosstab(sc_ann["sample"], sc_ann["six_tr"]).reindex(columns=CT6, fill_value=0)
        pct_sc = vc_sc.div(vc_sc.sum(axis=1), axis=0) * 100.0
        pcol = "patient" if "patient" in sc_ann.columns else "sample"
        smeta_sc = sc_ann[["sample", pcol, "cond"]].drop_duplicates().set_index("sample")
        pct_sc = pct_sc.join(smeta_sc)
        dc_sc = pct_sc.groupby([pcol, "cond"], as_index=False)[CT6].mean()
        dc_sc.insert(0, "source", "scSemiProfiler")
        dc_sc.insert(0, "cohort", coh)
        dc_sc = dc_sc.rename(columns={pcol: "patient", "cond": "condition"})
        new_units.append(dc_sc)

        for src in ["Bulk2SC", "bulk2scDiff"]:
            lbl = pd.read_csv(LBL_FILE[(coh, src)])
            if coh == "sepsis":
                lbl = lbl[lbl["in_primary_scope"] == True].copy()
                lbl["cond"] = lbl["group"].astype(str).map({"adult_sepsis": "case", "adult_HC": "control"})
            else:
                lbl = lbl[lbl["in_primary_scope"] == True].copy()
                lbl["cond"] = lbl["group"].astype(str).map({"covid_positive": "case", "covid_negative": "control"})
            lbl = lbl[lbl["cond"].notna()].copy()
            # Per-visit 6-type fractions summing to 100%, then average within donor x condition
            vc = pd.crosstab(lbl["sample_id"], lbl["celltype_broad"]).reindex(columns=CT6, fill_value=0)
            pct = vc.div(vc.sum(axis=1), axis=0) * 100.0
            smeta = lbl[["sample_id", "donor_id", "cond"]].drop_duplicates().set_index("sample_id")
            pct = pct.join(smeta)
            dc = pct.groupby(["donor_id", "cond"], as_index=False)[CT6].mean()
            dc.insert(0, "source", src)
            dc.insert(0, "cohort", coh)
            dc = dc.rename(columns={"donor_id": "patient", "cond": "condition"})
            new_units.append(dc)

    # base_units is in long format: ['patient', 'condition', 'cell_type', 'pct', 'cohort', 'source', ...]
    bu = base_units.pivot_table(
        index=["cohort", "source", "patient", "condition"],
        columns="cell_type",
        values="pct",
        aggfunc="mean",
    ).reset_index()
    bu.columns.name = None
    keep_cols = ["cohort", "source", "patient", "condition"] + CT6
    all_units = pd.concat([bu[keep_cols]] + [u[keep_cols] for u in new_units], ignore_index=True)
    all_units.to_csv(TAB_DIR / "fig5_composition_5way_units.csv", index=False)

    # Summary by cohort x source x condition x cell_type
    sum_rows = []
    for (coh, src, cond), g in all_units.groupby(["cohort", "source", "condition"]):
        for ct in CT6:
            sum_rows.append({
                "cohort": coh, "source": src, "condition": cond, "cell_type": ct,
                "count": int(len(g)), "mean": float(g[ct].mean()), "std": float(g[ct].std(ddof=1)),
            })
    sum_df = pd.DataFrame(sum_rows)
    sum_df.to_csv(TAB_DIR / "fig5_composition_5way_summary.csv", index=False)

    # Two-sided centered patient-block bootstrap vs Real B (49,999 resamples)
    NBOOT = 49999
    boot_rows = []
    gen_srcs = ["PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]
    for ci, coh in enumerate(["sepsis", "covid"]):
        cu = all_units[all_units["cohort"] == coh]
        patients = sorted(cu["patient"].astype(str).unique())
        rng = np.random.default_rng(20261110 + ci)
        W = rng.multinomial(len(patients), np.full(len(patients), 1.0 / len(patients)), size=NBOOT).astype(np.float64)
        for cond in ["control", "case"]:
            sub = cu[cu["condition"] == cond]
            for ct in CT6:
                piv = sub.pivot_table(index="patient", columns="source", values=ct, aggfunc="mean").reindex(patients)
                rv = piv["Real B"].to_numpy(float)
                r_ok = np.isfinite(rv)
                real_vals = rv[r_ok]
                rden = W @ r_ok.astype(float)
                rmean = (W @ np.nan_to_num(rv)) / np.maximum(rden, 1.0)
                for src in gen_srcs:
                    gv = piv[src].to_numpy(float)
                    g_ok = np.isfinite(gv)
                    gen_vals = gv[g_ok]
                    gden = W @ g_ok.astype(float)
                    gmean = (W @ np.nan_to_num(gv)) / np.maximum(gden, 1.0)
                    delta = float(gen_vals.mean() - real_vals.mean())
                    valid = (rden > 0) & (gden > 0)
                    boot = (gmean - rmean)[valid]
                    err = boot - delta
                    pv = min(1.0, 2.0 * min((1 + np.sum(err >= delta)) / (len(err) + 1), (1 + np.sum(err <= delta)) / (len(err) + 1)))
                    qlo, qhi = np.quantile(err, [0.025, 0.975])
                    boot_rows.append({
                        "cohort": coh, "condition": cond, "cell_type": ct, "source": src,
                        "n_real": int(len(real_vals)), "n_gen": int(len(gen_vals)),
                        "n_shared_patients": int((r_ok & g_ok).sum()),
                        "mean_real": float(real_vals.mean()), "mean_gen": float(gen_vals.mean()),
                        "diff_pct_pts": delta, "ci95_lo": float(delta - qhi), "ci95_hi": float(delta - qlo),
                        "p": float(pv), "n_boot_valid": int(len(boot)),
                    })
    bdf = pd.DataFrame(boot_rows)
    bdf["q_48"] = np.nan
    for coh, ix in bdf.groupby("cohort").groups.items():
        bdf.loc[ix, "q_48"] = bh(bdf.loc[ix, "p"].to_numpy())
    # Also compute per-method q_12 (6 types x 2 conditions) for reference
    bdf["q_12_within_method"] = np.nan
    for (coh, src), ix in bdf.groupby(["cohort", "source"]).groups.items():
        bdf.loc[ix, "q_12_within_method"] = bh(bdf.loc[ix, "p"].to_numpy())
    bdf["stars_48"] = bdf["q_48"].map(lambda q: "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else "ns")
    bdf.to_csv(TAB_DIR / "fig5_composition_5way_bootstrap.csv", index=False)
    print("\n=== Step 2: Composition Summary (case T & B %) ===")
    print(sum_df[(sum_df["condition"] == "case") & (sum_df["cell_type"].isin(["T cell", "B cell"]))].round(2).to_string(index=False))
    # Also compute composition L1 vs Real B per cohort x condition x source
    l1_rows = []
    for (coh, cond), g in sum_df.groupby(["cohort", "condition"]):
        piv = g.pivot(index="source", columns="cell_type", values="mean")[CT6]
        rvec = piv.loc["Real B"].to_numpy() / 100.0
        for src in gen_srcs:
            gvec = piv.loc[src].to_numpy() / 100.0
            l1_rows.append({"cohort": coh, "condition": cond, "source": src, "composition_L1_vs_RealB": round(float(np.abs(gvec - rvec).sum()), 4)})
    l1_df = pd.DataFrame(l1_rows)
    l1_df.to_csv(TAB_DIR / "fig5_composition_L1_vs_RealB.csv", index=False)
    print("\nComposition L1 vs Real B:")
    print(l1_df.to_string(index=False))


# ==================== Helper: Build Pseudobulks for Comparators ====================
def build_pseudobulk_from_h5(coh, src, mode="pub60k"):
    """Build visit x broad-cell-type pseudobulk .npz + _obs.csv matching GEN_REL_PB format."""
    out_npz = PB_DIR / f"{src}_{coh}_{mode}.npz"
    out_obs = PB_DIR / f"{src}_{coh}_{mode}_obs.csv"
    if out_npz.exists() and out_obs.exists():
        return out_npz, out_obs

    lbl = pd.read_csv(LBL_FILE[(coh, src)])
    if mode == "pub60k":
        sub_mask = lbl["in_published_60k"].to_numpy(bool)
    else:
        sub_mask = lbl["in_primary_scope"].to_numpy(bool)
    sub = lbl.iloc[np.flatnonzero(sub_mask)].copy().reset_index(drop=True)
    # Determine original h5ad row indices
    if "row_index" in sub.columns:
        row_idx = sub["row_index"].to_numpy(dtype=int)
    else:
        row_idx = np.flatnonzero(sub_mask)

    h5p = COMP_H5[(coh, src)] if src != "PBISC" else (
        ANN_PBISC / ("pbisc_sepsis_ye2026_draw1_K4000_ceiling_annotated.h5ad" if coh == "sepsis" else "pbisc_covid_eskd_newref_draw1_K4000_ceiling_annotated.h5ad")
    )
    with h5py.File(h5p, "r") as f:
        syms = ad.io.read_elem(f["var"])["gene_symbol"].astype(str).to_numpy()
        g = f["X"]
        n_obs_h5, n_vars_h5 = int(g.attrs["shape"][0]), int(g.attrs["shape"][1])
        # Build group mapping (sample_id || celltype_broad)
        keys = (sub["sample_id"].astype(str) + "||" + sub["celltype_broad"].astype(str)).to_numpy()
        uniq_keys, inv = np.unique(keys, return_inverse=True)
        n_groups = len(uniq_keys)
        counts_per_grp = np.bincount(inv, minlength=n_groups).astype(np.int64)
        S = np.zeros((n_groups, n_vars_h5), dtype=np.float64)

        # Stream X in chunks of 40k h5ad rows to keep RAM minimal
        ptr = g["indptr"][:]
        # Map h5ad row -> group id (-1 if not selected)
        row_to_grp = np.full(n_obs_h5, -1, dtype=np.int32)
        row_to_grp[row_idx] = inv.astype(np.int32)
        step = 40000
        for start in range(0, n_obs_h5, step):
            end = min(start + step, n_obs_h5)
            sel_local = np.flatnonzero(row_to_grp[start:end] >= 0)
            if len(sel_local) == 0:
                continue
            a, b = int(ptr[start]), int(ptr[end])
            blk = sp.csr_matrix(
                (g["data"][a:b].astype(np.float64), g["indices"][a:b], ptr[start : end + 1] - a),
                shape=(end - start, n_vars_h5),
            )
            sub_blk = blk[sel_local]
            g_ids = row_to_grp[start + sel_local]
            # Matrix multiply one-hot indicator (n_groups_present x n_sel) @ sub_blk
            ug, uinv = np.unique(g_ids, return_inverse=True)
            M = sp.csr_matrix((np.ones(len(sel_local), dtype=np.float64), (uinv, np.arange(len(sel_local)))), shape=(len(ug), len(sel_local)))
            S[ug] += (M @ sub_blk).toarray()

    obs_meta = sub[["sample_id", "donor_id", "group"]].drop_duplicates("sample_id").rename(columns={"sample_id": "sample", "donor_id": "patient"})
    np.savez_compressed(out_npz, S=S, n=counts_per_grp, groups=uniq_keys, genes=syms)
    obs_meta.to_csv(out_obs, index=False)
    print(f"Built pseudobulk {out_npz.name}: {n_groups} groups, {len(sub):,} cells", flush=True)
    return out_npz, out_obs


# ==================== 3. Published Disease Programs (Fig 5n, o) + 12-Gene Heatmaps (Supp 15b-i) ====================
def step3_published_programs_and_heatmaps():
    msig = json.loads((TAB_DIR / "msigdb_reactome_genesets.json").read_text(encoding="utf-8"))
    # Exact documented gene sets (matching Ye et al. 2026 & Stephenson et al. 2025 + verified against Fig 5n/o)
    PROGRAMS = {
        "sepsis": [
            ("T cell", "NR4A2 stress / AP-1 ↑", "up", ["NR4A2", "NR4A1", "FOS", "FOSB", "JUN", "JUNB", "JUND", "DUSP1"]),
            ("T cell", "CCL4 / CCL3 / TNF / IFNG ↑", "up", ["CCL4", "CCL3", "TNF", "IFNG"]),
            ("B cell", "AP-1 network ↑", "up", ["FOS", "FOSB", "JUN", "JUNB", "JUND", "ATF3", "EGR1"]),
            ("B cell", "Plasma cell / plasmablast ↑", "up", ["MZB1", "JCHAIN", "PRDM1", "DERL3", "TNFRSF17", "CD38"]),
            ("Monocyte", "MHC class II ↓", "down", ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1"]),
            ("Monocyte", "S100A / RETN (MS1-like) ↑", "up", ["S100A8", "S100A9", "S100A12", "RETN"]),
            ("NK cell", "CCL4 / CCL3 / TNF / IFNG ↑", "up", ["CCL4", "CCL3", "TNF", "IFNG"]),
        ],
        "covid": [
            ("T cell", "Interferon α/β response ↑", "up", msig["REACTOME_INTERFERON_ALPHA_BETA_SIGNALING"]),
            ("B cell", "Interferon α/β response ↑", "up", msig["REACTOME_INTERFERON_ALPHA_BETA_SIGNALING"]),
            ("B cell", "Cell cycle ↑", "up", msig["REACTOME_CELL_CYCLE"]),
            ("Monocyte", "Interferon α/β response ↑", "up", msig["REACTOME_INTERFERON_ALPHA_BETA_SIGNALING"]),
            ("Monocyte", "MHC class II ↓", "down", ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1"]),
            ("Monocyte", "S100A / MCEMP1 / CD163 / PLAC8 ↑", "up", ["S100A8", "S100A9", "S100A12", "MCEMP1", "CD163", "PLAC8"]),
            ("NK cell", "Interferon α/β response ↑", "up", msig["REACTOME_INTERFERON_ALPHA_BETA_SIGNALING"]),
        ],
    }

    prog_rows = []
    for coh in ["sepsis", "covid"]:
        ref = ad.read_h5ad(BASE_ILISI / f"data/big/{coh}_ref.h5ad", backed="r")
        panel_genes = np.array(ref.var_names, dtype=str)
        ref.file.close()
        gmap = {g: i for i, g in enumerate(panel_genes)}

        # Ensure full pseudobulks exist for PBISC, Bulk2SC, bulk2scDiff
        for src in ["PBISC", "Bulk2SC", "bulk2scDiff"]:
            build_pseudobulk_from_h5(coh, src, mode="full")

        # Build donor-condition summed count pseudobulks on shared panel for all 5 sources (matching Fig 5j, k donor scope!)
        dc_data = {}
        # 1) Real B
        rb = ad.read_h5ad(BASE_ILISI / f"data/big/{coh}_realU.h5ad")
        Xrb = rb.X.tocsr().astype(np.float64)
        orb = rb.obs.copy().reset_index(drop=True)
        orb["ct"] = orb["six_type"].astype(str)
        orb["donor"] = orb["patient"].astype(str)
        orb["cond"] = orb["group"].astype(str).map(
            {"adult_sepsis": "case", "adult_HC": "control"} if coh == "sepsis" else {"covid_positive": "case", "covid_negative": "control"}
        )
        if coh == "covid":
            orb.loc[orb["sample"].isin(COVID_EXCL), "cond"] = np.nan
        dc_data["Real B"] = {}
        for ct in CT4:
            rows_, meta_ = [], []
            sub = orb[(orb["ct"] == ct) & (orb["cond"].notna())]
            for (dn, cd), ix in sub.groupby(["donor", "cond"]).groups.items():
                if len(ix) < 10:
                    continue
                s = np.asarray(Xrb[np.asarray(list(ix), dtype=int)].sum(axis=0)).ravel()
                if s.sum() <= 0:
                    continue
                rows_.append(np.log2(s / s.sum() * 1e6 + 1.0))
                meta_.append((dn, cd, len(ix)))
            dc_data["Real B"][ct] = (np.vstack(rows_), pd.DataFrame(meta_, columns=["donor", "cond", "n_cells"]))

        # 2) scSemiProfiler (from h5ad + annotation)
        sc = ad.read_h5ad(SEMI_DIR / f"{coh}_scsemi.h5ad")
        sc_ann = pd.read_csv(ANN_PBISC / f"support/scsemiprofiler_annotation_{coh}.csv.gz")
        sc_pos = pd.Series(np.arange(sc.n_vars), index=np.array(sc.var_names, dtype=str))
        sc_pos = sc_pos[~sc_pos.index.duplicated()]
        sc_cols = sc_pos.reindex(panel_genes).to_numpy(dtype=int)
        Xsc = sc.X.tocsr().astype(np.float64)[:, sc_cols]
        osc = sc_ann.copy().reset_index(drop=True)
        osc["ct"] = osc["six_tr"].astype(str)
        osc["donor"] = osc["patient"].astype(str) if "patient" in osc.columns else osc["sample"].astype(str)
        osc["cond"] = osc["group"].astype(str).map(
            {"adult_sepsis": "case", "adult_HC": "control"} if coh == "sepsis" else {"covid_positive": "case", "covid_negative": "control"}
        )
        if coh == "covid":
            osc.loc[osc["sample"].isin(COVID_EXCL), "cond"] = np.nan
        dc_data["scSemiProfiler"] = {}
        for ct in CT4:
            rows_, meta_ = [], []
            sub = osc[(osc["ct"] == ct) & (osc["cond"].notna())]
            for (dn, cd), ix in sub.groupby(["donor", "cond"]).groups.items():
                if len(ix) < 10:
                    continue
                s = np.asarray(Xsc[np.asarray(list(ix), dtype=int)].sum(axis=0)).ravel()
                if s.sum() <= 0:
                    continue
                rows_.append(np.log2(s / s.sum() * 1e6 + 1.0))
                meta_.append((dn, cd, len(ix)))
            dc_data["scSemiProfiler"][ct] = (
                (np.vstack(rows_), pd.DataFrame(meta_, columns=["donor", "cond", "n_cells"])) if rows_
                else (np.zeros((0, len(panel_genes))), pd.DataFrame(columns=["donor", "cond", "n_cells"]))
            )

        # 3) PBISC, Bulk2SC, bulk2scDiff from full pseudobulks (sum across visits within donor x condition!)
        for src in ["PBISC", "Bulk2SC", "bulk2scDiff"]:
            z = np.load(PB_DIR / f"{src}_{coh}_full.npz", allow_pickle=True)
            om = pd.read_csv(PB_DIR / f"{src}_{coh}_full_obs.csv")
            om["cond"] = om["group"].astype(str).map(
                {"adult_sepsis": "case", "adult_HC": "control"} if coh == "sepsis" else {"covid_positive": "case", "covid_negative": "control"}
            )
            if coh == "covid":
                om.loc[om["sample"].isin(COVID_EXCL), "cond"] = np.nan
            om = om.dropna(subset=["cond"]).set_index("sample")
            genes_z = z["genes"].astype(str)
            _, first = np.unique(genes_z, return_index=True)
            pos_z = pd.Series(first, index=genes_z[first])
            col_z = pos_z.reindex(panel_genes).to_numpy(dtype=int)
            S_all = z["S"][:, col_z]
            n_all = z["n"]
            grps = z["groups"].astype(str)
            samps = np.array([x.split("||")[0] for x in grps])
            cts = np.array([x.split("||")[1] for x in grps])

            dc_data[src] = {}
            for ct in CT4:
                sel = (cts == ct) & np.isin(samps, om.index.to_numpy())
                sel_ix = np.flatnonzero(sel)
                df_tmp = pd.DataFrame({
                    "ix": sel_ix,
                    "donor": om.loc[samps[sel_ix], "patient"].astype(str).to_numpy(),
                    "cond": om.loc[samps[sel_ix], "cond"].astype(str).to_numpy(),
                    "n": n_all[sel_ix],
                })
                rows_, meta_ = [], []
                for (dn, cd), gdf in df_tmp.groupby(["donor", "cond"]):
                    nc = int(gdf["n"].sum())
                    if nc < 10:
                        continue
                    s = S_all[gdf["ix"].to_numpy()].sum(axis=0)
                    if s.sum() <= 0:
                        continue
                    rows_.append(np.log2(s / s.sum() * 1e6 + 1.0))
                    meta_.append((dn, cd, nc))
                dc_data[src][ct] = (
                    (np.vstack(rows_), pd.DataFrame(meta_, columns=["donor", "cond", "n_cells"])) if rows_
                    else (np.zeros((0, len(panel_genes))), pd.DataFrame(columns=["donor", "cond", "n_cells"]))
                )

        # Evaluate all 7 published programs per cohort across all 5 sources
        for ct, plabel, pdir, gset in PROGRAMS[coh]:
            g_in = [g for g in gset if g in gmap]
            gidx = [gmap[g] for g in g_in]
            for src in ["Real B", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]:
                mat, meta = dc_data[src][ct]
                if len(meta) == 0:
                    prog_rows.append(dict(cohort=coh, cell_type=ct, program_label=plabel, published_direction=pdir,
                                          source=src, n_genes=len(gidx), n_case=0, n_ctrl=0,
                                          mean_diff=np.nan, ci95_lo=np.nan, ci95_hi=np.nan, p=np.nan, sig_published_side=False))
                    continue
                sc_vec = mat[:, gidx].mean(axis=1)
                a = sc_vec[meta["cond"].to_numpy() == "case"]
                b = sc_vec[meta["cond"].to_numpy() == "control"]
                dual = meta["donor"].duplicated(keep=False).to_numpy()
                a_ind = sc_vec[(meta["cond"].to_numpy() == "case") & ~dual]
                b_ind = sc_vec[(meta["cond"].to_numpy() == "control") & ~dual]
                if len(a) < 2 or len(b) < 2:
                    prog_rows.append(dict(cohort=coh, cell_type=ct, program_label=plabel, published_direction=pdir,
                                          source=src, n_genes=len(gidx), n_case=len(a), n_ctrl=len(b),
                                          mean_diff=np.nan, ci95_lo=np.nan, ci95_hi=np.nan, p=np.nan, sig_published_side=False))
                    continue
                diff = float(a.mean() - b.mean())
                t_res = stats.ttest_ind(a, b, equal_var=False)
                p_two = float(t_res.pvalue)
                # Welch-Satterthwaite 95% CI
                va, vb = np.var(a, ddof=1), np.var(b, ddof=1)
                na, nb = len(a), len(b)
                se = float(np.sqrt(va / na + vb / nb))
                if se > 0:
                    df_w = (va / na + vb / nb) ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
                    tcrit = float(stats.t.ppf(0.975, df_w))
                else:
                    tcrit = 0.0
                same_dir = (diff > 0) if pdir == "up" else (diff < 0)
                prog_rows.append({
                    "cohort": coh, "cell_type": ct, "program_label": plabel, "published_direction": pdir,
                    "source": src, "n_genes": len(gidx), "n_case": int(na), "n_ctrl": int(nb),
                    "mean_diff": diff, "ci95_lo": diff - tcrit * se, "ci95_hi": diff + tcrit * se,
                    "p": p_two, "sig_published_side": bool(same_dir and np.isfinite(p_two) and p_two < 0.05),
                    "n_dual_condition_donors": int(dual.sum() // 2),
                    "n_case_single_condition": len(a_ind), "n_ctrl_single_condition": len(b_ind),
                    "mean_diff_single_condition": float(a_ind.mean() - b_ind.mean()) if len(a_ind) and len(b_ind) else np.nan,
                    "p_single_condition": float(stats.ttest_ind(a_ind, b_ind, equal_var=False).pvalue) if len(a_ind) >= 2 and len(b_ind) >= 2 else np.nan,
                })

        # Save 12-gene disease-program heatmap data (Supp Fig 15b-i) standardized by Real B
        hm_pack = {}
        for ct in CT4:
            g12 = FIXED12[(coh, ct)]
            g12_idx = [gmap[g] for g in g12]
            rb_mat, rb_meta = dc_data["Real B"][ct]
            rb_sub = rb_mat[:, g12_idx]
            mu_rb = rb_sub.mean(axis=0)
            sd_rb = rb_sub.std(axis=0, ddof=0)  # population SD per caption!
            sd_rb = np.where(sd_rb > 1e-8, sd_rb, np.nan)
            hm_pack[f"{ct}__genes"] = np.array(g12)
            for src in ["Real B", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff"]:
                m_src, meta_src = dc_data[src][ct]
                if len(meta_src) > 0:
                    # Order: control then case, sorted by donor
                    ord_df = meta_src.copy()
                    ord_df["_ord"] = ord_df["cond"].map({"control": 0, "case": 1})
                    ord_ix = ord_df.sort_values(["_ord", "donor"]).index.to_numpy()
                    z_mat = (m_src[ord_ix][:, g12_idx] - mu_rb[None, :]) / sd_rb[None, :]
                    conds = ord_df.loc[ord_ix, "cond"].to_numpy(dtype=str)
                else:
                    z_mat = np.zeros((0, len(g12)))
                    conds = np.array([], dtype=str)
                hm_pack[f"{ct}__{src}__z"] = z_mat.astype(np.float32)
                hm_pack[f"{ct}__{src}__cond"] = conds
        np.savez_compressed(TAB_DIR / f"fig5_supp15_12gene_heatmaps_{coh}.npz", **hm_pack)

    pdf_df = pd.DataFrame(prog_rows)
    for p_col, q_col in (("p", "q_7"), ("p_single_condition", "q_7_single_condition")):
        pdf_df[q_col] = pdf_df.groupby(["cohort", "source"])[p_col].transform(lambda values: bh(values.to_numpy()))
    pdf_df.to_csv(TAB_DIR / "fig5_published_disease_signals_5way.csv", index=False)
    print("\n=== Step 3: Published Disease Programs (reproduced count / 7) ===")
    rep_cnt = pdf_df.groupby(["cohort", "source"])["sig_published_side"].sum().unstack()
    print(rep_cnt.to_string())


# ==================== 4. Unpaired Pseudobulk DEGs + Split-Half Reliability (Fig 5p-t & Supp 16-17) ====================
def load_pb_dict(npz_path, obs_path, source, coh):
    z = np.load(npz_path, allow_pickle=True)
    g = z["groups"].astype(str)
    samp = np.array([s.split("||")[0] for s in g])
    six = np.array([s.split("||")[1] for s in g])
    genes = z["genes"].astype(str)
    _, first = np.unique(genes, return_index=True)
    k = np.sort(first)
    obs = pd.read_csv(obs_path)
    return dict(S=z["S"].astype(float)[:, k], n=z["n"], samp=samp, six=six, genes=genes[k], obs=obs, source=source, coh=coh)


def design_pb(d):
    o = d["obs"].copy()
    coh = d["coh"]
    src = d["source"]
    if src == "Real":
        if coh == "sepsis":
            o = o[o.age_group == "adult"]
            o["cond"] = o.group.map({"sepsis": "case", "healthy control": "ctrl"})
            o["unit"] = o["sample"]
        else:
            o["cond"] = o.case_control.map({"POSITIVE": "case", "NEGATIVE": "ctrl"})
            o["unit"] = o["patient"]
    else:
        o["cond"] = o.group.map({"adult_sepsis": "case", "adult_HC": "ctrl", "covid_positive": "case", "covid_negative": "ctrl"})
        if coh == "covid":
            o.loc[o["sample"].isin(COVID_EXCL), "cond"] = np.nan
            o["unit"] = o["patient"].astype(str) if "patient" in o.columns else o["sample"].str.split("_").str[0]
        else:
            o["unit"] = o["sample"]
    if coh == "covid":
        o.loc[o["sample"].isin(COVID_EXCL), "cond"] = np.nan
    return o.dropna(subset=["cond"])[["sample", "unit", "cond"]]


def type_units_pb(d, ct, genes, minc=20):
    des = design_pb(d)
    col = pd.Index(d["genes"]).get_indexer(genes)
    sel = (d["six"] == ct) & (d["n"] >= minc) & np.isin(d["samp"], des["sample"])
    if not sel.any():
        return pd.DataFrame(columns=["_u", "_c"] + list(genes))
    if (col < 0).any():
        raise ValueError(f"{d['coh']}/{d['source']} is missing shared DEG panel columns")
    S = d["S"][sel][:, col]
    tot = S.sum(1, keepdims=True)
    valid = tot[:, 0] > 0
    L = np.log2(S[valid] / tot[valid] * 1e6 + 1.0)
    df = pd.DataFrame(L, index=d["samp"][sel][valid], columns=genes)
    mp = des.set_index("sample")
    df["_u"] = mp.loc[df.index, "unit"].values
    df["_c"] = mp.loc[df.index, "cond"].values
    return df.groupby(["_u", "_c"]).mean().reset_index()


def single_condition_units(g):
    return g.loc[~g["_u"].duplicated(keep=False)]


def effect_pb(g, genes, units=None):
    if units is not None:
        g = g[g._u.isin(units)]
    a = g[g._c == "case"][genes].to_numpy()
    b = g[g._c == "ctrl"][genes].to_numpy()
    if len(a) < 2 or len(b) < 2:
        return None
    return a.mean(0) - b.mean(0)


def deg_table_pb(g, genes):
    a = g[g._c == "case"][genes].to_numpy()
    b = g[g._c == "ctrl"][genes].to_numpy()
    if len(a) < 2 or len(b) < 2:
        return pd.DataFrame(dict(gene=genes, logFC=np.nan, p=np.nan, q=np.nan, n_case=len(a), n_ctrl=len(b), deg=False))
    lf = a.mean(0) - b.mean(0)
    p = stats.ttest_ind(a, b, equal_var=False).pvalue
    q = bh(np.where(np.isfinite(p), p, 1.0))
    return pd.DataFrame(dict(gene=genes, logFC=lf, p=p, q=q, n_case=len(a), n_ctrl=len(b), deg=(q < 0.05) & (np.abs(lf) >= 1.0)))


def split_cov_pb(g, genes, rng, ns=200):
    if len(g) < 4:
        return np.nan, 0
    st = g.groupby("_u")._c.agg(lambda s: "|".join(sorted(set(s))))
    M = g[genes].to_numpy(dtype=np.float64)
    u_arr = g["_u"].to_numpy()
    is_case = (g["_c"].to_numpy() == "case")
    is_ctrl = (g["_c"].to_numpy() == "ctrl")
    groups_st = [us.index.values.copy() for _, us in st.groupby(st)]
    w_a, w_b = [], []
    for _ in range(ns):
        A = []
        for us in groups_st:
            us_c = us.copy()
            rng.shuffle(us_c)
            A.extend(us_c[: len(us_c) // 2])
        in_A = np.isin(u_arr, A)
        m_ac, m_at = in_A & is_case, in_A & is_ctrl
        m_bc, m_bt = (~in_A) & is_case, (~in_A) & is_ctrl
        if m_ac.sum() < 2 or m_at.sum() < 2 or m_bc.sum() < 2 or m_bt.sum() < 2:
            continue
        w_a.append(m_ac / m_ac.sum() - m_at / m_at.sum())
        w_b.append(m_bc / m_bc.sum() - m_bt / m_bt.sum())
    if not w_a or M.shape[1] < 10:
        return np.nan, 0
    xa = np.asarray(w_a) @ M
    xb = np.asarray(w_b) @ M
    xa -= xa.mean(axis=1, keepdims=True)
    xb -= xb.mean(axis=1, keepdims=True)
    return float(np.einsum("ij,ij->", xa, xb) / (len(w_a) * (M.shape[1] - 1))), len(w_a)


def build_scsemi_pseudobulk(coh):
    """Build visit x broad-cell-type pseudobulk for scSemiProfiler using Real-A transferred six_tr labels."""
    out_npz = PB_DIR / f"scSemiProfiler_{coh}_sixtr_pub60k.npz"
    out_obs = PB_DIR / f"scSemiProfiler_{coh}_sixtr_pub60k_obs.csv"
    if out_npz.exists() and out_obs.exists():
        return out_npz, out_obs
    sc = ad.read_h5ad(SEMI_DIR / f"{coh}_scsemi.h5ad")
    sa = pd.read_csv(ANN_PBISC / f"support/scsemiprofiler_annotation_{coh}.csv.gz")
    assert len(sa) == sc.n_obs, f"scSemiProfiler {coh} row mismatch: {len(sa)} vs {sc.n_obs}"
    X = sc.X.tocsr().astype(np.float64)
    genes = np.array(sc.var_names, dtype=str)
    keys = (sa["sample"].astype(str) + "||" + sa["six_tr"].astype(str)).to_numpy()
    uniq_keys, inv = np.unique(keys, return_inverse=True)
    n_groups = len(uniq_keys)
    counts_per_grp = np.bincount(inv, minlength=n_groups).astype(np.int64)
    M = sp.csr_matrix(
        (np.ones(len(inv), dtype=np.float64), (inv, np.arange(len(inv)))),
        shape=(n_groups, len(inv)),
    )
    S = (M @ X).toarray()
    pcol = "patient" if "patient" in sa.columns else "sample"
    obs_meta = sa[["sample", "group", pcol]].drop_duplicates("sample").copy()
    if pcol != "patient":
        obs_meta = obs_meta.rename(columns={pcol: "patient"})
    np.savez_compressed(out_npz, S=S, n=counts_per_grp, groups=uniq_keys, genes=genes)
    obs_meta.to_csv(out_obs, index=False)
    print(f"Built unified-label pseudobulk {out_npz.name}: {n_groups} groups, {len(sa):,} cells", flush=True)
    return out_npz, out_obs


def step4_deg_and_reliability():
    # Build 60k pseudobulks for scSemiProfiler (unified six_tr labels), Bulk2SC, bulk2scDiff, bulk2scDiff_measured
    for coh in ["sepsis", "covid"]:
        build_scsemi_pseudobulk(coh)
        for src in ["Bulk2SC", "bulk2scDiff", "bulk2scDiff_measured"]:
            build_pseudobulk_from_h5(coh, src, mode="pub60k")

    def run_suite(mode="pub60k", independent=False):
        rng = np.random.default_rng(20261111)
        ns = 200
        rows, ref = [], []
        gen_sources = (
            ["PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff", "bulk2scDiff_measured"]
            if mode == "pub60k"
            else ["PBISC", "Bulk2SC", "bulk2scDiff"]
        )
        for coh in ["sepsis", "covid"]:
            fn = "panel_genes_sepsis_5664.txt" if coh == "sepsis" else "panel_genes_covid_5610.txt"
            genes = [ln.strip() for ln in (GEN_REL_PB / fn).read_text(encoding="utf-8").splitlines() if ln.strip()]
            R = load_pb_dict(GEN_REL_PB / f"real_{coh}.npz", GEN_REL_PB / f"real_{coh}_obs.csv", "Real", coh)
            gr = {ct: type_units_pb(R, ct, genes) for ct in CT4}
            if independent:
                gr = {ct: single_condition_units(g) for ct, g in gr.items()}

            pb_objs = {}
            for src in gen_sources:
                if mode == "pub60k" and src == "PBISC":
                    pb_objs[src] = load_pb_dict(GEN_REL_PB / f"pbisc_{coh}.npz", GEN_REL_PB / f"pbisc_{coh}_obs.csv", src, coh)
                elif mode == "pub60k" and src == "scSemiProfiler":
                    pb_objs[src] = load_pb_dict(
                        PB_DIR / f"scSemiProfiler_{coh}_sixtr_pub60k.npz",
                        PB_DIR / f"scSemiProfiler_{coh}_sixtr_pub60k_obs.csv",
                        src, coh,
                    )
                else:
                    pb_objs[src] = load_pb_dict(PB_DIR / f"{src}_{coh}_{mode}.npz", PB_DIR / f"{src}_{coh}_{mode}_obs.csv", src, coh)

            for ct in CT4:
                rt = deg_table_pb(gr[ct], genes)
                if mode == "pub60k" and not independent:
                    rt.to_csv(DEG_DIR / f"deg_{coh}_{CT4_FILE[ct]}_Real.csv.gz", index=False, compression="gzip")
                x = rt.logFC.values
                truth = rt.deg.values
                vx, _ = split_cov_pb(gr[ct], genes, rng, ns)

                st = gr[ct].groupby("_u")._c.agg(lambda s: "|".join(sorted(set(s))))
                Mr = gr[ct][genes].to_numpy(dtype=np.float64)
                ur = gr[ct]["_u"].to_numpy()
                rc_m = (gr[ct]["_c"].to_numpy() == "case")
                rt_m = (gr[ct]["_c"].to_numpy() == "ctrl")
                groups_st_r = [us.index.values.copy() for _, us in st.groupby(st)]
                au = []
                for _ in range(50):
                    A = []
                    for us in groups_st_r:
                        us_c = us.copy()
                        rng.shuffle(us_c)
                        A.extend(us_c[: len(us_c) // 2])
                    in_A = np.isin(ur, A)
                    ma_c, ma_t = in_A & rc_m, in_A & rt_m
                    mb_c, mb_t = (~in_A) & rc_m, (~in_A) & rt_m
                    if ma_c.sum() < 2 or ma_t.sum() < 2 or mb_c.sum() < 2 or mb_t.sum() < 2:
                        continue
                    lf_a = Mr[ma_c].mean(0) - Mr[ma_t].mean(0)
                    p_a = stats.ttest_ind(Mr[ma_c], Mr[ma_t], equal_var=False).pvalue
                    q_a = bh(np.where(np.isfinite(p_a), p_a, 1.0))
                    deg_a = (q_a < 0.05) & (np.abs(lf_a) >= 1.0)
                    xb = Mr[mb_c].mean(0) - Mr[mb_t].mean(0)
                    if deg_a.sum() > 0:
                        au.append(auroc(np.abs(xb), deg_a))
                ref.append(dict(cohort=coh, celltype=ct, real_splithalf_AUROC=float(np.nanmean(au)), n_splits=len(au)))

                for src in gen_sources:
                    g = type_units_pb(pb_objs[src], ct, genes)
                    if independent:
                        g = single_condition_units(g)
                    gt = deg_table_pb(g, genes)
                    if mode == "pub60k" and not independent:
                        gt.to_csv(DEG_DIR / f"deg_{coh}_{CT4_FILE[ct]}_{src}.csv.gz", index=False, compression="gzip")
                    y = gt.logFC.values
                    ok = np.isfinite(x) & np.isfinite(y)
                    vy, _ = split_cov_pb(g, genes, rng, ns)
                    n_gen_case = int((g._c == "case").sum()) if len(g) else 0
                    n_gen_ctrl = int((g._c == "ctrl").sum()) if len(g) else 0
                    gen_feasible = bool((n_gen_case >= 2) and (n_gen_ctrl >= 2) and (ok.sum() > 10))
                    call = gt.deg.values
                    tp = int((call & truth).sum()) if gen_feasible else np.nan
                    tp_same = int((call & truth & (np.sign(x) == np.sign(y))).sum()) if gen_feasible else np.nan
                    rec_f = float(tp / truth.sum()) if (gen_feasible and truth.sum()) else np.nan
                    prec_f = float(tp / call.sum()) if (gen_feasible and call.sum()) else np.nan
                    f1_f = (
                        (float(2 * prec_f * rec_f / (prec_f + rec_f)) if (np.isfinite(prec_f) and (prec_f + rec_f) > 0) else 0.0)
                        if gen_feasible else np.nan
                    )
                    var_y = float(np.var(y[ok], ddof=1)) if ok.sum() > 1 else np.nan
                    disattenuated = (
                        float(np.cov(x[ok], y[ok])[0, 1] / np.sqrt(vx * vy))
                        if ok.sum() > 10 and np.isfinite(vy) and vy > 0 and vx > 0 else np.nan
                    )
                    corrected_r_valid = bool(np.isfinite(disattenuated) and abs(disattenuated) <= 1)
                    rows.append(dict(
                        mode=mode, cohort=coh, celltype=ct, source=src,
                        feasible=gen_feasible,
                        n_real=f"{(gr[ct]._c == 'case').sum()}/{(gr[ct]._c == 'ctrl').sum()}",
                        n_gen=f"{n_gen_case}/{n_gen_ctrl}",
                        n_real_dual_condition=int(gr[ct]["_u"].duplicated().sum()),
                        n_gen_dual_condition=int(g["_u"].duplicated().sum()),
                        n_genes=int(ok.sum()), n_real_DEG=int(truth.sum()),
                        n_gen_DEG=int(call.sum()) if gen_feasible else np.nan,
                        n_overlap=tp, n_overlap_same_sign=tp_same,
                        AUROC=auroc(np.abs(y), truth) if gen_feasible else np.nan,
                        sign_agree_realDEG=float(np.mean(np.sign(x[truth & ok]) == np.sign(y[truth & ok]))) if (gen_feasible and (truth & ok).any()) else np.nan,
                        slope=ols_slope(x[ok], y[ok]) if gen_feasible else np.nan,
                        slope_corrected=float(np.cov(x[ok], y[ok])[0, 1] / vx) if (gen_feasible and vx > 0) else np.nan,
                        real_reliability=float(vx / np.var(x[ok], ddof=1)) if gen_feasible else np.nan,
                        gen_reliability=float(vy / var_y) if (gen_feasible and np.isfinite(vy) and np.isfinite(var_y) and var_y > 0) else np.nan,
                        r=float(np.corrcoef(x[ok], y[ok])[0, 1]) if (gen_feasible and np.std(y[ok]) > 0) else np.nan,
                        r_disattenuated=disattenuated if (gen_feasible and corrected_r_valid) else np.nan,
                        r_disattenuated_invalid=disattenuated if (gen_feasible and np.isfinite(disattenuated) and not corrected_r_valid) else np.nan,
                        recall_fixed=rec_f, precision_fixed=prec_f, f1_fixed=f1_f,
                        recall_same_sign=float(tp_same / truth.sum()) if (gen_feasible and truth.sum()) else np.nan,
                        precision_same_sign=float(tp_same / call.sum()) if (gen_feasible and call.sum()) else np.nan,
                    ))
        return pd.DataFrame(rows).merge(pd.DataFrame(ref), on=["cohort", "celltype"])

    df60 = run_suite("pub60k")
    df60.to_csv(TAB_DIR / "fig5_deg_fidelity_5way.csv", index=False)
    print("\n=== Step 4: Fig 5 DEG Fidelity (shared CPM panel, ~60k generated cells) ===")
    cols_p = ["cohort", "celltype", "source", "n_gen", "n_real_DEG", "n_gen_DEG", "r", "r_disattenuated", "recall_fixed", "precision_fixed", "AUROC"]
    print(df60[cols_p].round(3).to_string(index=False))

    dffull = run_suite("full")
    dffull.to_csv(TAB_DIR / "fig5_deg_fidelity_fullcell_sensitivity.csv", index=False)
    print("\n=== Step 4b: Full-cell DEG Sensitivity (488k/656k cells) ===")
    print(dffull[cols_p].round(3).to_string(index=False))
    independent = pd.concat([run_suite(mode, independent=True) for mode in ("pub60k", "full")], ignore_index=True)
    independent.to_csv(TAB_DIR / "fig5_deg_single_condition_donor_sensitivity.csv", index=False)


def main():
    t0 = time.time()
    step4_only = "--step4-only" in sys.argv
    programs_only = "--programs-only" in sys.argv
    comp_and_deg = "--comp-and-deg" in sys.argv
    if comp_and_deg:
        step2_composition()
        step4_deg_and_reliability()
        print(f"\nFigure 5 composition + DEG analyses completed in {time.time()-t0:.1f}s!", flush=True)
        return
    if not step4_only and not programs_only:
        step1_ilisi()
        step2_composition()
    if not step4_only:
        step3_published_programs_and_heatmaps()
    if not programs_only:
        step4_deg_and_reliability()
    print(f"\nALL Figure 5 analyses completed in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
