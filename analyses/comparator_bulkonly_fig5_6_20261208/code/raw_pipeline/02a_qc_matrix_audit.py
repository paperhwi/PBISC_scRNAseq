"""Part A of Detailed QC Audit (raw matrix, gene-level, outlier, sample-level, and panel-overlap QC)
for ALL 6 downloaded comparator files (Bulk2SC, bulk2scDiff cal, bulk2scDiff measured x Sepsis & COVID-19)
benchmarked against Real, PBISC (Fig. 5-6 ceiling), and scSemiProfiler.
"""
import json
import sys
import time
from pathlib import Path

ROOT = Path(r"F:\PBISC")
sys.path.insert(0, str(ROOT / ".analysis_runtime"))

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

BASE_ILISI = ROOT / "bulkonly_lora5_20261006/analysis/integration_report_20261012/ilisi_floor_20261021"
SEMI_DIR = ROOT / "bulkonly_lora5_20261006/analysis/integration_report_20261012/three_model_20261022/data"
ANN_PBISC = ROOT / "deliverables/annotated_h5ad_20261112"
PAN_1110 = ROOT / "deliverables/manuscript_real_pbisc_scsemi_20261110/panels"
COMP_DIR = ROOT / "comparator_bulkonly_20261206"
OUT_ROOT = ROOT / "comparator_bulkonly_fig5_6_analysis_20261207"
TAB_DIR = OUT_ROOT / "tables"
TAB_DIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(BASE_ILISI / "code"))
import ilisi_lib as IL

# Critical biological gene panels to check for zero-dropout in Bulk2SC / bulk2scDiff
RARE_MARKERS = {
    "sepsis": ["MZB1", "JCHAIN", "DERL3", "TNFRSF17", "PRDM1", "CD14", "C1QA", "C1QB", "C1QC", "FCGR3A",
               "AIF1", "LYZ", "CD3D", "CD3E", "TRAC", "CD4", "S100A8", "S100A9", "VCAN", "MKI67", "STMN1", "TOP2A", "TYMS"],
    "covid": ["MZB1", "JCHAIN", "DERL3", "TNFRSF17", "PRDM1", "CD38", "CD14", "S100A8", "CD163", "FKBP5",
              "TSC22D3", "RNASE1", "IL4R", "CLEC4C", "IL3RA", "IRF7", "TCF4", "GZMB", "SPINK2", "PRSS57", "SOX4", "CD34"],
}

DISEASE_12_GENES = {
    "sepsis": sorted(set([
        "NFKBIA","SOCS3","NFKBIZ","PIM1","CISH","STAT2","GBP4","IFIT1","RASGRP1","ITGAL","SH2D1A","CD3G",
        "CDKN1A","RHOB","SESN1","FKBP5","MEF2C","SYK","TLR10","PRKCB","PLD4",
        "C1QB","IL1R2","C1QA","CXCL2","HLA-DQB1","HLA-DRA","HLA-DQA1","HLA-DPB1","IFITM2","GBP5","STAT1",
        "CCL4","CCL3","TNF","KIR2DL4","TNFRSF18","IL2RB","IL18RAP","ATF3",
    ])),
    "covid": sorted(set([
        "IFI6","ISG15","IFI44L","MX1","XAF1","IRF7","IFIT3","OAS1","CISH","LAG3","PIM1","NR4A2",
        "IFITM1","STAT1","CD38","FCRL5","GPR183",
        "IFI27","PLAC8","S100A8","S100A9","CD163","S100A12","IL1B",
        "FOS","NFKBIA",
    ])),
}

COMP_FILES = {
    "sepsis": {
        "PBISC": ROOT / "NewLora/ye2026_sepsis_draw1_K4000_ceiling.h5ad",
        "Bulk2SC": COMP_DIR / "ye2026_sepsis/bulk2sc_ye2026_sepsis_fig5ref_K4000.h5ad",
        "bulk2scDiff_cal": COMP_DIR / "ye2026_sepsis/bulk2scdiff_cal_ye2026_sepsis_fig5ref_K4000.h5ad",
        "bulk2scDiff_measured": COMP_DIR / "ye2026_sepsis/bulk2scdiff_measured_ye2026_sepsis_fig5ref_K4000.h5ad",
    },
    "covid": {
        "PBISC": ROOT / "20261104 New reference dataset/imperial_eskd_newref_ceiling.h5ad",
        "Bulk2SC": COMP_DIR / "imperial_eskd/bulk2sc_imperial_eskd_fig5ref_K4000.h5ad",
        "bulk2scDiff_cal": COMP_DIR / "imperial_eskd/bulk2scdiff_cal_imperial_eskd_fig5ref_K4000.h5ad",
        "bulk2scDiff_measured": COMP_DIR / "imperial_eskd/bulk2scdiff_measured_imperial_eskd_fig5ref_K4000.h5ad",
    },
}


def h5_col(f, path):
    g = f[path]
    if isinstance(g, h5py.Group):
        cats = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g["categories"][:]], dtype=object)
        return cats[g["codes"][:]]
    a = g[:]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in a], dtype=object) if a.dtype.kind in "SO" else a


def audit_h5ad_matrix(path: Path, coh: str, source: str, ref_genes: np.ndarray, hvg_set: set, deg_set: set):
    t0 = time.time()
    with h5py.File(path, "r") as f:
        g = f["X"]
        n_obs, n_vars = int(g.attrs["shape"][0]), int(g.attrs["shape"][1])
        indptr = g["indptr"][:]
        indices = g["indices"][:]
        data = g["data"][:]
        syms = h5_col(f, "var/gene_symbol").astype(str)
        v_idx_key = f["var"].attrs.get("_index", "_index")
        if isinstance(v_idx_key, bytes):
            v_idx_key = v_idx_key.decode()
        ens = h5_col(f, f"var/{v_idx_key}").astype(str)
        samp = h5_col(f, "obs/sample_id").astype(str)
        grp = h5_col(f, "obs/group").astype(str)
        elig = h5_col(f, "obs/primary_analysis_eligible").astype(bool)
        ovlp = h5_col(f, "obs/support_donor_overlap").astype(bool)
        sflag = h5_col(f, "obs/sex_flag").astype(bool)

    nnz = int(len(data))
    cell_genes = np.diff(indptr).astype(np.int64)
    row_ids = np.repeat(np.arange(n_obs, dtype=np.int64), cell_genes)
    cell_umi = np.bincount(row_ids, weights=data.astype(np.float64), minlength=n_obs)

    gene_nnz = np.bincount(indices, minlength=n_vars)
    gene_sum = np.bincount(indices, weights=data.astype(np.float64), minlength=n_vars)
    gene_mean = gene_sum / float(n_obs)
    # gene max
    gene_max = np.zeros(n_vars, dtype=np.float64)
    np.maximum.at(gene_max, indices, data.astype(np.float64))

    # Extreme outlier cells & genes audit
    top_cell_idx = np.argsort(-cell_umi)[:10]
    top_gene_idx = np.argsort(-gene_max)[:15]
    top_genes_info = [
        {"ensembl": str(ens[i]), "gene_symbol": str(syms[i]), "max_count": float(gene_max[i]),
         "mean_umi": round(float(gene_mean[i]), 4), "pct_cells_gt0": round(100.0 * gene_nnz[i] / n_obs, 3)}
        for i in top_gene_idx
    ]
    top_cells_info = [
        {"row": int(i), "sample_id": str(samp[i]), "group": str(grp[i]),
         "umi": float(cell_umi[i]), "detected_genes": int(cell_genes[i]),
         "max_single_gene_count": float(data[indptr[i]:indptr[i+1]].max()) if indptr[i+1] > indptr[i] else 0.0,
         "top_gene": str(syms[indices[indptr[i] + np.argmax(data[indptr[i]:indptr[i+1]])]]) if indptr[i+1] > indptr[i] else ""}
        for i in top_cell_idx
    ]

    # Map first symbol occurrence to reference panel (5961 sepsis / 5745 covid)
    pos = pd.Series(np.arange(len(syms)), index=syms)
    pos = pos[~pos.index.duplicated()]
    ref_cols = pos.reindex(ref_genes).to_numpy(dtype=int)
    ref_gene_means = gene_mean[ref_cols]
    ref_gene_nnz = gene_nnz[ref_cols]

    # Overlap of all-zero genes with HVGs, DEG panel, rare markers, 12-gene disease panels
    nonzero_syms = set(syms[gene_nnz > 0])
    zero_hvgs = sorted(hvg_set - nonzero_syms)
    zero_deg = sorted(deg_set - nonzero_syms)
    zero_rare = [g_ for g_ in RARE_MARKERS[coh] if g_ in set(ref_genes) and g_ not in nonzero_syms]
    zero_dis12 = [g_ for g_ in DISEASE_12_GENES[coh] if g_ in set(ref_genes) and g_ not in nonzero_syms]

    # Per-sample summary stats
    df_c = pd.DataFrame({"sample_id": samp, "group": grp, "umi": cell_umi, "genes": cell_genes,
                         "elig": elig, "overlap": ovlp, "sex_flag": sflag})
    ps = df_c.groupby("sample_id", sort=False).agg(
        group=("group", "first"),
        n_cells=("umi", "size"),
        median_umi=("umi", "median"),
        mean_umi=("umi", "mean"),
        max_umi=("umi", "max"),
        n_gt10k=("umi", lambda x: int((x > 10000).sum())),
        n_gt50k=("umi", lambda x: int((x > 50000).sum())),
        median_genes=("genes", "median"),
        mean_genes=("genes", "mean"),
        primary_analysis_eligible=("elig", "first"),
        support_donor_overlap=("overlap", "first"),
        sex_flag=("sex_flag", "first"),
    ).reset_index()
    ps.insert(0, "source", source)
    ps.insert(0, "cohort", coh)

    # Check exact duplicate cell profiles within first 5 samples (detect mode collapse / cell copying)
    dup_rates = []
    uniq_samples = pd.unique(samp)[:10]
    for s_id in uniq_samples:
        r_ix = np.flatnonzero(samp == s_id)
        hashes = set()
        for r in r_ix:
            p0, p1 = int(indptr[r]), int(indptr[r+1])
            hashes.add((indices[p0:p1].tobytes(), data[p0:p1].tobytes()))
        dup_rates.append(1.0 - len(hashes) / len(r_ix))

    summary = {
        "cohort": coh,
        "source": source,
        "file_bytes": int(path.stat().st_size),
        "n_cells": n_obs,
        "n_samples": int(len(pd.unique(samp))),
        "n_features_stored": n_vars,
        "nnz": nnz,
        "density_pct": round(100.0 * nnz / (n_obs * n_vars), 4),
        "dtype": str(data.dtype),
        "n_neg": int((data < 0).sum()),
        "n_zero_stored": int((data == 0).sum()),
        "n_zero_umi_cells": int((cell_umi == 0).sum()),
        "umi_min": float(cell_umi.min()),
        "umi_p05": float(np.percentile(cell_umi, 5)),
        "umi_p25": float(np.percentile(cell_umi, 25)),
        "umi_median": float(np.median(cell_umi)),
        "umi_mean": round(float(cell_umi.mean()), 2),
        "umi_p75": float(np.percentile(cell_umi, 75)),
        "umi_p95": float(np.percentile(cell_umi, 95)),
        "umi_p99": float(np.percentile(cell_umi, 99)),
        "umi_p999": float(np.percentile(cell_umi, 99.9)),
        "umi_max": float(cell_umi.max()),
        "single_gene_max": float(data.max()),
        "cells_umi_lt200": int((cell_umi < 200).sum()),
        "cells_umi_gt10k": int((cell_umi > 10000).sum()),
        "cells_umi_gt20k": int((cell_umi > 20000).sum()),
        "cells_umi_gt50k": int((cell_umi > 50000).sum()),
        "cells_umi_gt100k": int((cell_umi > 100000).sum()),
        "pct_cells_umi_gt10k": round(100.0 * (cell_umi > 10000).mean(), 4),
        "pct_cells_umi_gt50k": round(100.0 * (cell_umi > 50000).mean(), 4),
        "genes_per_cell_min": int(cell_genes.min()),
        "genes_per_cell_p05": float(np.percentile(cell_genes, 5)),
        "genes_per_cell_median": float(np.median(cell_genes)),
        "genes_per_cell_mean": round(float(cell_genes.mean()), 2),
        "genes_per_cell_p95": float(np.percentile(cell_genes, 95)),
        "genes_per_cell_max": int(cell_genes.max()),
        "genes_gt0_of_6000": int((gene_nnz > 0).sum()),
        "genes_all_zero_of_6000": int((gene_nnz == 0).sum()),
        "genes_gt0_in_shared_ref": int((ref_gene_nnz > 0).sum()),
        "n_zero_in_2000_hvgs": len(zero_hvgs),
        "n_zero_in_deg_panel": len(zero_deg),
        "n_zero_in_rare_markers": len(zero_rare),
        "zero_rare_markers": ";".join(zero_rare),
        "n_zero_in_disease12": len(zero_dis12),
        "zero_disease12": ";".join(zero_dis12),
        "sample_median_umi_min": round(float(ps["median_umi"].min()), 1),
        "sample_median_umi_max": round(float(ps["median_umi"].max()), 1),
        "sample_median_umi_cv": round(float(ps["median_umi"].std() / ps["median_umi"].mean()), 4),
        "exact_dup_cell_rate_first10samp": round(float(np.mean(dup_rates)), 6),
        "primary_ineligible_samples": int((~ps["primary_analysis_eligible"]).sum()),
        "support_overlap_samples": int(ps["support_donor_overlap"].sum()),
        "sex_flag_samples": int(ps["sex_flag"].sum()),
    }
    print(f"[{time.time()-t0:.1f}s] Audited {coh}/{source}: medUMI={summary['umi_median']:.0f}, maxUMI={summary['umi_max']:.0f}, "
          f">10k={summary['cells_umi_gt10k']}, >50k={summary['cells_umi_gt50k']}, zeroHVGs={len(zero_hvgs)}, zeroRare={zero_rare}", flush=True)
    return summary, ps, ref_gene_means, cell_umi, cell_genes, {"top_genes": top_genes_info, "top_cells": top_cells_info, "zero_hvgs": zero_hvgs}


def main():
    all_summaries = []
    all_per_sample = []
    outlier_details = {}
    gene_means_tables = {}

    for coh in ["sepsis", "covid"]:
        ref = ad.read_h5ad(BASE_ILISI / f"data/big/{coh}_ref.h5ad")
        ref_genes = np.array(ref.var_names, dtype=str)
        hv_idx = IL.hvg_seurat_v3([ref.X.tocsr().astype(np.float32)])
        hvg_set = set(ref_genes[hv_idx])
        deg_set = set(pd.read_csv(PAN_1110 / f"deg_{coh}_Tcell_Real.csv.gz")["gene"].astype(str))

        # Archived Real + PBISC + scSemiProfiler gene means & UMI arrays
        gm_arch = pd.read_csv(PAN_1110 / f"{coh}_gene_counts_displayed.csv")
        gm_arch = gm_arch[gm_arch["gene"].isin(set(ref_genes))].drop_duplicates("gene").set_index("gene").reindex(ref_genes)
        gm_df = pd.DataFrame({"gene": ref_genes, "Real": gm_arch["Real"].to_numpy(float)})

        # Real all-cell UMI summary (from archived panel UMI npy)
        real_umi = np.load(PAN_1110 / f"{coh}_Real_all_cell_panel_umi.npy").astype(np.float64)
        all_summaries.append({
            "cohort": coh, "source": "Real",
            "n_cells": int(len(real_umi)), "n_samples": 108 if coh == "sepsis" else 187,
            "n_features_stored": 37474 if coh == "sepsis" else 33559,
            "n_zero_umi_cells": int((real_umi == 0).sum()),
            "umi_min": float(real_umi.min()), "umi_p05": float(np.percentile(real_umi, 5)),
            "umi_p25": float(np.percentile(real_umi, 25)), "umi_median": float(np.median(real_umi)),
            "umi_mean": round(float(real_umi.mean()), 2), "umi_p75": float(np.percentile(real_umi, 75)),
            "umi_p95": float(np.percentile(real_umi, 95)), "umi_p99": float(np.percentile(real_umi, 99)),
            "umi_p999": float(np.percentile(real_umi, 99.9)), "umi_max": float(real_umi.max()),
            "cells_umi_lt200": int((real_umi < 200).sum()),
            "cells_umi_gt10k": int((real_umi > 10000).sum()),
            "cells_umi_gt20k": int((real_umi > 20000).sum()),
            "cells_umi_gt50k": int((real_umi > 50000).sum()),
            "cells_umi_gt100k": int((real_umi > 100000).sum()),
            "pct_cells_umi_gt10k": round(100.0 * (real_umi > 10000).mean(), 4),
            "pct_cells_umi_gt50k": round(100.0 * (real_umi > 50000).mean(), 4),
            "genes_gt0_in_shared_ref": int(len(ref_genes)),
            "n_zero_in_2000_hvgs": 0, "n_zero_in_deg_panel": 0, "n_zero_in_rare_markers": 0,
        })

        # scSemiProfiler full matrix stats
        sc = ad.read_h5ad(SEMI_DIR / f"{coh}_scsemi.h5ad")
        Xsc = sc.X.tocsr()
        sc_umi = np.asarray(Xsc.sum(axis=1)).ravel().astype(np.float64)
        sc_gpc = np.diff(Xsc.indptr)
        sc_gnnz = np.bincount(Xsc.indices, minlength=sc.n_vars)
        sc_gmean = np.asarray(Xsc.mean(axis=0)).ravel().astype(np.float64)
        sc_pos = pd.Series(np.arange(sc.n_vars), index=np.array(sc.var_names, dtype=str))
        sc_pos = sc_pos[~sc_pos.index.duplicated()]
        sc_cols = sc_pos.reindex(ref_genes).to_numpy(dtype=int)
        gm_df["scSemiProfiler"] = sc_gmean[sc_cols]
        sc_nz = set(np.array(sc.var_names, dtype=str)[sc_gnnz > 0])
        sc_zero_rare = [g_ for g_ in RARE_MARKERS[coh] if g_ in set(ref_genes) and g_ not in sc_nz]
        sc_zero_dis12 = [g_ for g_ in DISEASE_12_GENES[coh] if g_ in set(ref_genes) and g_ not in sc_nz]
        all_summaries.append({
            "cohort": coh, "source": "scSemiProfiler",
            "n_cells": int(sc.n_obs), "n_samples": 34 if coh == "sepsis" else 102,
            "n_features_stored": int(sc.n_vars), "nnz": int(Xsc.nnz),
            "density_pct": round(100.0 * Xsc.nnz / (sc.n_obs * sc.n_vars), 4),
            "dtype": str(Xsc.data.dtype), "n_neg": int((Xsc.data < 0).sum()),
            "n_zero_umi_cells": int((sc_umi == 0).sum()),
            "umi_min": float(sc_umi.min()), "umi_p05": float(np.percentile(sc_umi, 5)),
            "umi_p25": float(np.percentile(sc_umi, 25)), "umi_median": float(np.median(sc_umi)),
            "umi_mean": round(float(sc_umi.mean()), 2), "umi_p75": float(np.percentile(sc_umi, 75)),
            "umi_p95": float(np.percentile(sc_umi, 95)), "umi_p99": float(np.percentile(sc_umi, 99)),
            "umi_p999": float(np.percentile(sc_umi, 99.9)), "umi_max": float(sc_umi.max()),
            "single_gene_max": float(Xsc.data.max()),
            "cells_umi_lt200": int((sc_umi < 200).sum()),
            "cells_umi_gt10k": int((sc_umi > 10000).sum()),
            "cells_umi_gt20k": int((sc_umi > 20000).sum()),
            "cells_umi_gt50k": int((sc_umi > 50000).sum()),
            "cells_umi_gt100k": int((sc_umi > 100000).sum()),
            "pct_cells_umi_gt10k": round(100.0 * (sc_umi > 10000).mean(), 4),
            "pct_cells_umi_gt50k": round(100.0 * (sc_umi > 50000).mean(), 4),
            "genes_per_cell_min": int(sc_gpc.min()), "genes_per_cell_p05": float(np.percentile(sc_gpc, 5)),
            "genes_per_cell_median": float(np.median(sc_gpc)), "genes_per_cell_mean": round(float(sc_gpc.mean()), 2),
            "genes_per_cell_p95": float(np.percentile(sc_gpc, 95)), "genes_per_cell_max": int(sc_gpc.max()),
            "genes_gt0_in_shared_ref": int((sc_gnnz[sc_cols] > 0).sum()),
            "n_zero_in_2000_hvgs": len(hvg_set - sc_nz),
            "n_zero_in_deg_panel": len(deg_set - sc_nz),
            "n_zero_in_rare_markers": len(sc_zero_rare), "zero_rare_markers": ";".join(sc_zero_rare),
            "n_zero_in_disease12": len(sc_zero_dis12), "zero_disease12": ";".join(sc_zero_dis12),
        })

        # PBISC + Bulk2SC + bulk2scDiff_cal + bulk2scDiff_measured
        umi_save = {"Real": real_umi, "scSemiProfiler": sc_umi}
        gpc_save = {"scSemiProfiler": sc_gpc}
        for src, fpath in COMP_FILES[coh].items():
            s_rec, ps_df, gmeans, cumi, cgpc, odet = audit_h5ad_matrix(fpath, coh, src, ref_genes, hvg_set, deg_set)
            # Compute log1p gene mean Pearson r vs Real (exact Fig 5f/h definition!)
            r_log1p = float(np.corrcoef(np.log1p(gm_df["Real"].to_numpy()), np.log1p(gmeans))[0, 1])
            s_rec["gene_mean_log1p_pearson_r_vs_Real"] = round(r_log1p, 4)
            all_summaries.append(s_rec)
            all_per_sample.append(ps_df)
            gm_df[src] = gmeans
            umi_save[src] = cumi
            gpc_save[src] = cgpc
            outlier_details[f"{coh}__{src}"] = odet

        # Also add scSemiProfiler gene mean log1p r
        r_sc = float(np.corrcoef(np.log1p(gm_df["Real"].to_numpy()), np.log1p(gm_df["scSemiProfiler"].to_numpy()))[0, 1])
        for rec in all_summaries:
            if rec["cohort"] == coh and rec["source"] == "scSemiProfiler":
                rec["gene_mean_log1p_pearson_r_vs_Real"] = round(r_sc, 4)
            elif rec["cohort"] == coh and rec["source"] == "Real":
                rec["gene_mean_log1p_pearson_r_vs_Real"] = 1.0

        # Save shared-gene means table & UMI arrays for Fig 5f-i and QC plots
        gm_df["rank_in_Real"] = (-gm_df["Real"]).rank(method="first").astype(int)
        gm_df = gm_df.sort_values("rank_in_Real").reset_index(drop=True)
        gm_df.to_csv(TAB_DIR / f"qc_gene_means_{coh}.csv", index=False)
        np.savez_compressed(OUT_ROOT / f"annotated/qc_umi_gpc_{coh}.npz",
                            **{f"umi_{k}": v for k, v in umi_save.items()},
                            **{f"gpc_{k}": v for k, v in gpc_save.items()})
        gene_means_tables[coh] = gm_df

    pd.DataFrame(all_summaries).to_csv(TAB_DIR / "qc_matrix_summary_all_sources.csv", index=False)
    pd.concat(all_per_sample, ignore_index=True).to_csv(TAB_DIR / "qc_per_sample_summary.csv", index=False)
    (TAB_DIR / "qc_outlier_and_zero_gene_details.json").write_text(json.dumps(outlier_details, indent=2), encoding="utf-8")
    print("\nSaved QC Part A tables to", TAB_DIR, flush=True)
    df_sum = pd.DataFrame(all_summaries)
    cols_show = ["cohort", "source", "n_cells", "umi_median", "umi_p95", "umi_max", "cells_umi_gt10k", "cells_umi_gt50k",
                 "genes_per_cell_median", "genes_gt0_in_shared_ref", "n_zero_in_2000_hvgs", "n_zero_in_rare_markers", "gene_mean_log1p_pearson_r_vs_Real"]
    print(df_sum[cols_show].to_string(index=False))


if __name__ == "__main__":
    main()
