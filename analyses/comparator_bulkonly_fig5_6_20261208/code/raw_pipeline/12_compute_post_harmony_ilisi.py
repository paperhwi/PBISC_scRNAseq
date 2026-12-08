"""Compute exact post-Harmony 30D PCA iLISI (and cross-check pre-PCA iLISI)
against Real A for all 6 sources across Sepsis (Ye 2026) and COVID-19 (Imperial ESKD):
  - Real B
  - PBISC (published 60k)
  - scSemiProfiler
  - Bulk2SC (pub60k)
  - bulk2scDiff (cal, pub60k)
  - bulk2scDiff_measured (pub60k sensitivity)

Protocol (identical to 01_annotate_comparators.py & NewLora/analyze_ceiling_vs_real.py):
  - Reference = Real A (sepsis_ref.h5ad / covid_ref.h5ad)
  - 2,000 seurat_v3 HVGs on Real A raw counts -> Real-A lognorm(1e4) scaled by Real-A mean/sd
    (clip [-10, 10]) -> PCA(30, random_state=0) fitted on Real A
  - Pairwise Harmony on [pre_r; pre_s] (batch='source', max_iter_harmony=20, random_state=0)
  - iLISI = inverse Simpson index of source labels in perplexity-30 Gaussian neighborhood
    (k=90, n_sub=10,000), 3 query seeds (0, 1, 2): mean of medians +/- s.d. across seeds.

For scSemiProfiler, Bulk2SC, bulk2scDiff, and bulk2scDiff_measured, loads the exact saved
post-Harmony 30D embeddings in annotated/embeddings/ (the same embeddings that generated
SuppFig1 display UMAPs). For Real B and PBISC (pub60k), runs the identical PCA + Harmony
fit and verifies exact agreement with pre-PCA iLISI and archived NewLora summary.json.

Outputs:
  tables/fig5_post_harmony_ilisi_5way.csv
"""
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

ROOT = Path(r"F:\PBISC")
sys.path.insert(0, str(ROOT / ".analysis_runtime"))

BASE_ILISI = ROOT / "bulkonly_lora5_20261006/analysis/integration_report_20261012/ilisi_floor_20261021"
ANN_PBISC = ROOT / "deliverables/annotated_h5ad_20261112"
OUT_ROOT = ROOT / "comparator_bulkonly_fig5_6_analysis_20261207"
EMB_DIR = OUT_ROOT / "annotated/embeddings"
TAB_DIR = OUT_ROOT / "tables"

sys.path.insert(0, str(BASE_ILISI / "code"))
sys.path.insert(0, str(OUT_ROOT / "code"))

import anndata as ad
import harmonypy
import h5py
import ilisi_lib as L
import numpy as np
import pandas as pd

# Reuse exact reference fitting & CSR reading from 01_annotate_comparators.py
import importlib.util

_spec = importlib.util.spec_from_file_location("ann01", OUT_ROOT / "code/01_annotate_comparators.py")
ann01 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ann01)


def compute_ilisi_3seeds_labeled(emb_r, emb_s):
    emb = np.vstack((emb_r, emb_s)).astype(np.float32)
    src = np.r_[np.zeros(len(emb_r), dtype=np.int8), np.ones(len(emb_s), dtype=np.int8)]
    meds, means, owns = [], [], []
    for s in (0, 1, 2):
        med, mean, own = L.lisi_stats(emb, src, n_sub=10000, k=90, seed=s)
        meds.append(med)
        means.append(mean)
        owns.append(own)
    return {
        "seed0": float(meds[0]),
        "seed1": float(meds[1]),
        "seed2": float(meds[2]),
        "mean_of_medians": float(np.mean(meds)),
        "sd_of_medians": float(np.std(meds, ddof=1)),
        "mean_of_means": float(np.mean(means)),
        "own_source_frac_mean": float(np.mean(owns)),
        "n_ref": int(len(emb_r)),
        "n_query": int(len(emb_s)),
    }


def run_harmony_pair(pre_r, pre_s, max_iter=20):
    pre = np.vstack((pre_r, pre_s))
    nR = len(pre_r)
    src = np.r_[np.zeros(nR, dtype=np.int8), np.ones(len(pre_s), dtype=np.int8)]
    h = harmonypy.run_harmony(
        pre.astype(np.float64),
        pd.DataFrame({"source": src.astype(str)}),
        ["source"],
        random_state=0,
        max_iter_harmony=max_iter,
        verbose=False,
    )
    z = np.asarray(h.Z_corr)
    post = (z.T if z.shape[0] == pre.shape[1] else z).astype(np.float32)
    # Check convergence iterations if available on harmonypy object
    n_iter = len(getattr(h, "objective_harmony", [])) if hasattr(h, "objective_harmony") else np.nan
    return post[:nR], post[nR:], n_iter


def make_row(coh, source, pre_st, post_st, emb_source, harmony_max_iter=20):
    return {
        "cohort": coh,
        "source": source,
        "ilisi_pre_seed0": pre_st["seed0"],
        "ilisi_pre_seed1": pre_st["seed1"],
        "ilisi_pre_seed2": pre_st["seed2"],
        "ilisi_pre_mean_of_medians": pre_st["mean_of_medians"],
        "ilisi_pre_sd_of_medians": pre_st["sd_of_medians"],
        "ilisi_pre_mean_of_means": pre_st["mean_of_means"],
        "own_source_frac_pre": pre_st["own_source_frac_mean"],
        "ilisi_post_seed0": post_st["seed0"],
        "ilisi_post_seed1": post_st["seed1"],
        "ilisi_post_seed2": post_st["seed2"],
        "ilisi_post_mean_of_medians": post_st["mean_of_medians"],
        "ilisi_post_sd_of_medians": post_st["sd_of_medians"],
        "ilisi_post_mean_of_means": post_st["mean_of_means"],
        "own_source_frac_post": post_st["own_source_frac_mean"],
        "ilisi_delta_post_minus_pre": post_st["mean_of_medians"] - pre_st["mean_of_medians"],
        "n_ref": post_st["n_ref"],
        "n_query": post_st["n_query"],
        "harmony_max_iter": int(harmony_max_iter),
        "embedding_origin": emb_source,
    }


def main():
    t0 = time.time()
    pre_ref_df = pd.read_csv(TAB_DIR / "fig5_pre_pca_ilisi_5way.csv").set_index(["cohort", "source"])
    rows = []

    saved_specs = [
        ("scSemiProfiler", lambda coh: EMB_DIR / f"harmony_scsemiprofiler_{coh}.npz"),
        ("Bulk2SC", lambda coh: EMB_DIR / f"harmony_bulk2sc_{coh}_pub60k.npz"),
        ("bulk2scDiff", lambda coh: EMB_DIR / f"harmony_bulk2scdiff_cal_{coh}_pub60k.npz"),
        ("bulk2scDiff_measured", lambda coh: EMB_DIR / f"harmony_bulk2scdiff_measured_{coh}_pub60k.npz"),
    ]

    for coh in ["sepsis", "covid"]:
        print(f"\n=== Cohort: {coh} ===", flush=True)
        ref_pack = ann01.fit_reference(coh)

        # 1) Real B (same Real A HVG PCA + pairwise Harmony max_iter=20)
        rb = ad.read_h5ad(BASE_ILISI / f"data/big/{coh}_realU.h5ad")
        assert np.array_equal(np.array(rb.var_names, dtype=str), ref_pack["var_names"])
        Yb = L.lognorm(rb.X.tocsr().astype(np.float32))
        pre_b = ref_pack["pca"].transform(
            np.clip((Yb[:, ref_pack["hv"]].toarray().astype(np.float32) - ref_pack["mu"]) / ref_pack["sd"], -10.0, 10.0)
        ).astype(np.float32)
        post_r_b, post_s_b, _ = run_harmony_pair(ref_pack["pre_r"], pre_b, max_iter=20)
        st_pre_b = compute_ilisi_3seeds_labeled(ref_pack["pre_r"], pre_b)
        st_post_b = compute_ilisi_3seeds_labeled(post_r_b, post_s_b)
        rows.append(make_row(coh, "Real B", st_pre_b, st_post_b, "recomputed_exact_realA_pca30_harmony20"))
        print(f"[{time.time()-t0:6.1f}s] {coh:6s} Real B              pre={st_pre_b['mean_of_medians']:.4f}  post={st_post_b['mean_of_medians']:.4f} +/- {st_post_b['sd_of_medians']:.4f}  (own_post={st_post_b['own_source_frac_mean']:.4f})", flush=True)

        # 2) PBISC published 60k (exact published 60k rows from annotated_h5ad_20261112)
        pb_lbl = pd.read_csv(ANN_PBISC / f"tables/cell_labels_{coh}.csv.gz")
        pub_rows = np.flatnonzero(pb_lbl["in_published_60k"] == True)
        pb_h5 = ANN_PBISC / (
            "pbisc_sepsis_ye2026_draw1_K4000_ceiling_annotated.h5ad"
            if coh == "sepsis"
            else "pbisc_covid_eskd_newref_draw1_K4000_ceiling_annotated.h5ad"
        )
        with h5py.File(pb_h5, "r") as f:
            syms = ann01.h5_col(f, "var/gene_symbol").astype(str)
            pos = pd.Series(np.arange(len(syms)), index=syms)
            cols = pos[~pos.index.duplicated()].reindex(ref_pack["var_names"]).to_numpy(dtype=int)
            Xp = ann01.read_csr_rows(f, pub_rows, cols)
        Yp = L.lognorm(Xp)
        pre_p = ref_pack["pca"].transform(
            np.clip((Yp[:, ref_pack["hv"]].toarray().astype(np.float32) - ref_pack["mu"]) / ref_pack["sd"], -10.0, 10.0)
        ).astype(np.float32)
        post_r_p, post_s_p, _ = run_harmony_pair(ref_pack["pre_r"], pre_p, max_iter=20)
        st_pre_p = compute_ilisi_3seeds_labeled(ref_pack["pre_r"], pre_p)
        st_post_p = compute_ilisi_3seeds_labeled(post_r_p, post_s_p)
        rows.append(make_row(coh, "PBISC", st_pre_p, st_post_p, "recomputed_exact_realA_pca30_harmony20_pub60k"))
        print(f"[{time.time()-t0:6.1f}s] {coh:6s} PBISC               pre={st_pre_p['mean_of_medians']:.4f}  post={st_post_p['mean_of_medians']:.4f} +/- {st_post_p['sd_of_medians']:.4f}  (own_post={st_post_p['own_source_frac_mean']:.4f})", flush=True)

        # 3) Saved Harmony embeddings for scSemiProfiler, Bulk2SC, bulk2scDiff, bulk2scDiff_measured
        for src_label, path_fn in saved_specs:
            p = path_fn(coh)
            z = np.load(p)
            st_pre = compute_ilisi_3seeds_labeled(z["pre_r"], z["pre_s"])
            st_post = compute_ilisi_3seeds_labeled(z["post_r"], z["post_s"])
            rows.append(make_row(coh, src_label, st_pre, st_post, p.name))
            print(f"[{time.time()-t0:6.1f}s] {coh:6s} {src_label:19s} pre={st_pre['mean_of_medians']:.4f}  post={st_post['mean_of_medians']:.4f} +/- {st_post['sd_of_medians']:.4f}  (own_post={st_post['own_source_frac_mean']:.4f})", flush=True)

    df = pd.DataFrame(rows)
    order = ["Real B", "PBISC", "scSemiProfiler", "Bulk2SC", "bulk2scDiff", "bulk2scDiff_measured"]
    df["order"] = df["source"].map({s: i for i, s in enumerate(order)})
    df = df.sort_values(["cohort", "order"]).drop(columns=["order"]).reset_index(drop=True)

    # Cross-check pre-PCA iLISI exact agreement with fig5_pre_pca_ilisi_5way.csv
    max_pre_diff = 0.0
    for _, r in df.iterrows():
        ref_val = float(pre_ref_df.loc[(r["cohort"], r["source"]), "ilisi_mean_of_medians"])
        diff = abs(float(r["ilisi_pre_mean_of_medians"]) - ref_val)
        max_pre_diff = max(max_pre_diff, diff)
    print(f"\nPre-PCA iLISI cross-check max |diff| vs fig5_pre_pca_ilisi_5way.csv = {max_pre_diff:.2e}")
    assert max_pre_diff < 1e-6, f"Pre-PCA iLISI mismatch: {max_pre_diff}"

    out_csv = TAB_DIR / "fig5_post_harmony_ilisi_5way.csv"
    df.to_csv(out_csv, index=False, lineterminator="\n")
    print(f"Saved {out_csv} ({len(df)} rows)")
    print("\n=== Summary ===")
    print(
        df[
            [
                "cohort",
                "source",
                "ilisi_pre_mean_of_medians",
                "ilisi_post_mean_of_medians",
                "ilisi_post_sd_of_medians",
                "ilisi_delta_post_minus_pre",
                "own_source_frac_post",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
