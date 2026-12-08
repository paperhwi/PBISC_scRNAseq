"""Exact Fig. 5-6 annotation pipeline (Real A 30-NN Harmony label transfer) + pre-PCA iLISI
for Bulk2SC and bulk2scDiff bulk-only comparator datasets.

Reproduces F:/PBISC/deliverables/annotated_h5ad_20261112/code/annotate_full.py identically:
  1. Reference = Real A (sepsis_ref.h5ad / covid_ref.h5ad), genes matched by first gene_symbol.
  2. 2,000 seurat_v3 HVGs on Real A raw counts -> Real-A lognorm (1e4) scaled by Real-A mean/sd (clip [-10, 10]) -> PCA-30 fitted on Real A.
  3. Sample-balanced 60,000-cell subset (seed 20261024; primary-scope eligible samples) + remaining cells split into <=60k chunks (seed 20261112).
  4. On pub60k: compute pre-PCA iLISI against Real A (3 query seeds: 0, 1, 2; n_sub=10000, k=90) and save pre/post Harmony embeddings.
  5. On every chunk: pairwise Harmony (batch=source, max_iter_harmony=20, random_state=0) + 30-NN majority vote from Real A for fine/major/six_type + confidence.
  6. Assemble full cell_labels_{method}_{cohort}.csv.gz matching PBISC annotated_h5ad_20261112 schema.

Usage:
  python 01_annotate_comparators.py <cohort: sepsis|covid> <method: bulk2sc|bulk2scdiff_cal|bulk2scdiff_measured> [--pub60k-only]
  python 01_annotate_comparators.py ilisi_baselines
"""
import argparse
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "4")

ROOT = Path(r"F:\PBISC")
sys.path.insert(0, str(ROOT / ".analysis_runtime"))
BASE_ILISI = ROOT / "bulkonly_lora5_20261006/analysis/integration_report_20261012/ilisi_floor_20261021"
SEMI_DIR = ROOT / "bulkonly_lora5_20261006/analysis/integration_report_20261012/three_model_20261022/data"
ANN_PBISC = ROOT / "deliverables/annotated_h5ad_20261112"
COMP_DIR = ROOT / "comparator_bulkonly_20261206"
OUT_ROOT = ROOT / "comparator_bulkonly_fig5_6_analysis_20261207"
sys.path.insert(0, str(BASE_ILISI / "code"))

import anndata as ad
import harmonypy
import h5py
import ilisi_lib as L
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors

CHUNK_SEED = 20261112
CHUNK_MAX = 60000

INPUT_FILES = {
    ("sepsis", "bulk2sc"): COMP_DIR / "ye2026_sepsis/bulk2sc_ye2026_sepsis_fig5ref_K4000.h5ad",
    ("sepsis", "bulk2scdiff_cal"): COMP_DIR / "ye2026_sepsis/bulk2scdiff_cal_ye2026_sepsis_fig5ref_K4000.h5ad",
    ("sepsis", "bulk2scdiff_measured"): COMP_DIR / "ye2026_sepsis/bulk2scdiff_measured_ye2026_sepsis_fig5ref_K4000.h5ad",
    ("covid", "bulk2sc"): COMP_DIR / "imperial_eskd/bulk2sc_imperial_eskd_fig5ref_K4000.h5ad",
    ("covid", "bulk2scdiff_cal"): COMP_DIR / "imperial_eskd/bulk2scdiff_cal_imperial_eskd_fig5ref_K4000.h5ad",
    ("covid", "bulk2scdiff_measured"): COMP_DIR / "imperial_eskd/bulk2scdiff_measured_imperial_eskd_fig5ref_K4000.h5ad",
}


def h5_col(f, path):
    g = f[path]
    if isinstance(g, h5py.Group):
        cats = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g["categories"][:]], dtype=object)
        return cats[g["codes"][:]]
    a = g[:]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in a], dtype=object) if a.dtype.kind in "SO" else a


def read_csr_rows(f, rows, cols, step=40000):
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
            (g["data"][a:b].astype(np.float32), g["indices"][a:b], ptr[start : end + 1] - a),
            shape=(end - start, ncol),
        )
        blocks.append(blk[sel - start][:, cols])
    return sp.vstack(blocks, format="csr")


def fit_reference(coh):
    ref = ad.read_h5ad(BASE_ILISI / f"data/big/{coh}_ref.h5ad")
    XR = ref.X.tocsr().astype(np.float32)
    YR = L.lognorm(XR)
    hv = L.hvg_seurat_v3([XR])
    ref_sc = YR[:, hv].toarray().astype(np.float32)
    mu = ref_sc.mean(0)
    sd = ref_sc.std(0) + 1e-6
    ref_sc = np.clip((ref_sc - mu) / sd, -10.0, 10.0)
    pca = PCA(30, random_state=0).fit(ref_sc)
    pre_r = pca.transform(ref_sc).astype(np.float32)
    del ref_sc
    fine = ref.obs.fine.astype(str).to_numpy()
    six = ref.obs.six_type.astype(str).to_numpy()
    major = ref.obs.major.astype(str).to_numpy()
    f2six = pd.crosstab(fine, six).idxmax(axis=1).to_dict()
    f2major = pd.crosstab(fine, major).idxmax(axis=1).to_dict()
    cats, codes = np.unique(fine, return_inverse=True)
    return {
        "var_names": np.array(ref.var_names, dtype=str),
        "nR": int(ref.n_obs),
        "hv": hv,
        "mu": mu,
        "sd": sd,
        "pca": pca,
        "pre_r": pre_r,
        "fine": fine,
        "six": six,
        "major": major,
        "f2six": f2six,
        "f2major": f2major,
        "cats": cats,
        "codes": codes,
    }


def compute_ilisi_3seeds(pre_r, pre_s):
    pre = np.vstack((pre_r, pre_s))
    src = np.r_[np.zeros(len(pre_r), dtype=np.int8), np.ones(len(pre_s), dtype=np.int8)]
    meds, means, owns = [], [], []
    for s in (0, 1, 2):
        med, mean, own = L.lisi_stats(pre, src, n_sub=10000, k=90, seed=s)
        meds.append(med)
        means.append(mean)
        owns.append(own)
    return {
        "ilisi_seed0": meds[0],
        "ilisi_seed1": meds[1],
        "ilisi_seed2": meds[2],
        "ilisi_mean_of_medians": float(np.mean(meds)),
        "ilisi_sd_of_medians": float(np.std(meds, ddof=1)),
        "ilisi_mean_of_means": float(np.mean(means)),
        "own_source_frac_mean": float(np.mean(owns)),
        "n_ref": int(len(pre_r)),
        "n_query": int(len(pre_s)),
    }


def run_baselines():
    """Compute exact pre-PCA iLISI for Real B, PBISC (60k), and scSemiProfiler in the exact same reference PCA."""
    rows = []
    for coh in ["sepsis", "covid"]:
        t0 = time.time()
        ref_pack = fit_reference(coh)
        # 1) Real B
        rb = ad.read_h5ad(BASE_ILISI / f"data/big/{coh}_realU.h5ad")
        assert np.array_equal(np.array(rb.var_names, dtype=str), ref_pack["var_names"])
        Yb = L.lognorm(rb.X.tocsr().astype(np.float32))
        pre_b = ref_pack["pca"].transform(np.clip((Yb[:, ref_pack["hv"]].toarray().astype(np.float32) - ref_pack["mu"]) / ref_pack["sd"], -10.0, 10.0)).astype(np.float32)
        st = compute_ilisi_3seeds(ref_pack["pre_r"], pre_b)
        st.update({"cohort": coh, "source": "Real B"})
        rows.append(st)
        print(f"[{time.time()-t0:.1f}s] {coh} Real B iLISI={st['ilisi_mean_of_medians']:.4f}", flush=True)

        # 2) PBISC published 60k
        pb_lbl = pd.read_csv(ANN_PBISC / f"tables/cell_labels_{coh}.csv.gz")
        pub_rows = np.flatnonzero(pb_lbl["in_published_60k"] == True)
        pb_h5 = ANN_PBISC / (
            "pbisc_sepsis_ye2026_draw1_K4000_ceiling_annotated.h5ad"
            if coh == "sepsis"
            else "pbisc_covid_eskd_newref_draw1_K4000_ceiling_annotated.h5ad"
        )
        with h5py.File(pb_h5, "r") as f:
            syms = h5_col(f, "var/gene_symbol").astype(str)
            pos = pd.Series(np.arange(len(syms)), index=syms)
            cols = pos[~pos.index.duplicated()].reindex(ref_pack["var_names"]).to_numpy(dtype=int)
            Xp = read_csr_rows(f, pub_rows, cols)
        Yp = L.lognorm(Xp)
        pre_p = ref_pack["pca"].transform(np.clip((Yp[:, ref_pack["hv"]].toarray().astype(np.float32) - ref_pack["mu"]) / ref_pack["sd"], -10.0, 10.0)).astype(np.float32)
        st = compute_ilisi_3seeds(ref_pack["pre_r"], pre_p)
        st.update({"cohort": coh, "source": "PBISC"})
        rows.append(st)
        print(f"[{time.time()-t0:.1f}s] {coh} PBISC iLISI={st['ilisi_mean_of_medians']:.4f}", flush=True)

        # 3) scSemiProfiler
        sc = ad.read_h5ad(SEMI_DIR / f"{coh}_scsemi.h5ad")
        sc_pos = pd.Series(np.arange(sc.n_vars), index=np.array(sc.var_names, dtype=str))
        sc_pos = sc_pos[~sc_pos.index.duplicated()]
        sc_cols = sc_pos.reindex(ref_pack["var_names"]).to_numpy(dtype=int)
        Ys = L.lognorm(sc.X.tocsr().astype(np.float32)[:, sc_cols])
        pre_s = ref_pack["pca"].transform(np.clip((Ys[:, ref_pack["hv"]].toarray().astype(np.float32) - ref_pack["mu"]) / ref_pack["sd"], -10.0, 10.0)).astype(np.float32)
        st = compute_ilisi_3seeds(ref_pack["pre_r"], pre_s)
        st.update({"cohort": coh, "source": "scSemiProfiler"})
        rows.append(st)
        print(f"[{time.time()-t0:.1f}s] {coh} scSemiProfiler iLISI={st['ilisi_mean_of_medians']:.4f}", flush=True)

        # Save scSemiProfiler Harmony embedding for UMAP display
        emb_dir = OUT_ROOT / "annotated/embeddings"
        emb_dir.mkdir(parents=True, exist_ok=True)
        pre = np.vstack((ref_pack["pre_r"], pre_s))
        src = np.r_[np.zeros(ref_pack["nR"], dtype=np.int8), np.ones(len(pre_s), dtype=np.int8)]
        h = harmonypy.run_harmony(pre.astype(np.float64), pd.DataFrame({"source": src.astype(str)}), ["source"],
                                  random_state=0, max_iter_harmony=20, verbose=False)
        z = np.asarray(h.Z_corr)
        post = (z.T if z.shape[0] == pre.shape[1] else z).astype(np.float32)
        np.savez_compressed(emb_dir / f"harmony_scsemiprofiler_{coh}.npz",
                            pre_r=ref_pack["pre_r"], pre_s=pre_s,
                            post_r=post[:ref_pack["nR"]], post_s=post[ref_pack["nR"]:])
        print(f"[{time.time()-t0:.1f}s] Saved scSemiProfiler Harmony embedding for {coh}", flush=True)

    out_p = OUT_ROOT / "tables/ilisi_baselines.csv"
    out_p.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out_p, index=False)
    print("Saved", out_p, flush=True)


def run_annotation(coh, method, pub60k_only=False):
    t0 = time.time()
    inp = INPUT_FILES[(coh, method)]
    work_dir = OUT_ROOT / "annotated" / f"{method}_{coh}_chunks"
    work_dir.mkdir(parents=True, exist_ok=True)
    emb_dir = OUT_ROOT / "annotated/embeddings"
    emb_dir.mkdir(parents=True, exist_ok=True)

    def log(*m):
        print(f"[{time.time()-t0:7.1f}s] {coh}/{method}", *m, flush=True)

    log("Fitting Real A reference PCA...")
    ref_pack = fit_reference(coh)
    log(f"Ref ready: nR={ref_pack['nR']}, n_genes={len(ref_pack['var_names'])}")

    with h5py.File(inp, "r") as f:
        obs_names = h5_col(f, "obs/_index").astype(str)
        sample = h5_col(f, "obs/sample_id").astype(str)
        donor = h5_col(f, "obs/donor_id").astype(str)
        group = h5_col(f, "obs/group").astype(str)
        condition = h5_col(f, "obs/condition").astype(str)
        elig_flag = h5_col(f, "obs/primary_analysis_eligible").astype(bool)
        overlap_flag = h5_col(f, "obs/support_donor_overlap").astype(bool)
        symbols = h5_col(f, "var/gene_symbol").astype(str)
        n_input = len(sample)

        in_primary = (~np.char.startswith(group, "ped")) if coh == "sepsis" else elig_flag
        eligible = np.where(in_primary)[0]

        # Exact published-60k stratified subset (seed 20261024)
        rng = np.random.default_rng(20261024)
        per_sample = int(np.ceil(60000 / len(np.unique(sample[eligible]))))
        picked = np.concatenate([
            rng.choice(eligible[np.asarray(ix)], size=min(per_sample, len(ix)), replace=False)
            for _, ix in pd.Series(eligible).groupby(sample[eligible]).groups.items()
        ])
        pub_rows = np.sort(rng.choice(picked, size=min(60000, len(picked)), replace=False))

        # Exact remaining chunks (seed 20261112)
        rest = np.setdiff1d(np.arange(n_input), pub_rows)
        n_chunks = int(np.ceil(len(rest) / CHUNK_MAX))
        perm = np.random.default_rng(CHUNK_SEED).permutation(rest)
        chunks = [np.sort(c) for c in np.array_split(perm, n_chunks)]

        positions = pd.Series(np.arange(len(symbols)), index=symbols)
        positions = positions[~positions.index.duplicated()]
        cols = positions.reindex(ref_pack["var_names"])
        assert cols.notna().all(), "Missing reference genes"
        cols_idx = cols.to_numpy(dtype=int)

        tasks = [("pub60k", pub_rows)]
        if not pub60k_only:
            for ci, c_rows in enumerate(chunks):
                tasks.append((f"chunk{ci:02d}", c_rows))

        log(f"Plan: n_input={n_input}, pub60k={len(pub_rows)}, n_chunks={len(chunks)}, pub60k_only={pub60k_only}")

        ilisi_info = None
        for tag, rows in tasks:
            out_chunk = work_dir / f"{tag}.csv.gz"
            emb_path = emb_dir / f"harmony_{method}_{coh}_pub60k.npz"
            ilisi_path = work_dir / "ilisi_pub60k.json"
            if out_chunk.exists() and (tag != "pub60k" or (emb_path.exists() and ilisi_path.exists())):
                log(f"SKIP {tag} (already exists)")
                if tag == "pub60k":
                    ilisi_info = json.loads(ilisi_path.read_text(encoding="utf-8"))
                continue

            tc = time.time()
            XS = read_csr_rows(f, rows, cols_idx)
            YS = L.lognorm(XS)
            pre_s = ref_pack["pca"].transform(
                np.clip((YS[:, ref_pack["hv"]].toarray().astype(np.float32) - ref_pack["mu"]) / ref_pack["sd"], -10.0, 10.0)
            ).astype(np.float32)

            if tag == "pub60k":
                ilisi_info = compute_ilisi_3seeds(ref_pack["pre_r"], pre_s)
                ilisi_info.update({"cohort": coh, "source": method})
                ilisi_path.write_text(json.dumps(ilisi_info, indent=2), encoding="utf-8")
                log(f"{tag} pre-PCA iLISI={ilisi_info['ilisi_mean_of_medians']:.4f} (own={ilisi_info['own_source_frac_mean']:.4f})")

            pre = np.vstack((ref_pack["pre_r"], pre_s))
            nR, nS = ref_pack["nR"], len(rows)
            src = np.r_[np.zeros(nR, dtype=np.int8), np.ones(nS, dtype=np.int8)]
            h = harmonypy.run_harmony(
                pre.astype(np.float64),
                pd.DataFrame({"source": src.astype(str)}),
                ["source"],
                random_state=0,
                max_iter_harmony=20,
                verbose=False,
            )
            z = np.asarray(h.Z_corr)
            post = (z.T if z.shape[0] == pre.shape[1] else z).astype(np.float32)

            if tag == "pub60k":
                np.savez_compressed(
                    emb_path,
                    rows=rows,
                    pre_r=ref_pack["pre_r"],
                    pre_s=pre_s,
                    post_r=post[:nR],
                    post_s=post[nR:],
                )

            _, nearest = NearestNeighbors(n_neighbors=30, n_jobs=4).fit(post[:nR]).kneighbors(post[nR:])
            cats, codes = ref_pack["cats"], ref_pack["codes"]
            vote = np.zeros((nS, len(cats)), dtype=np.uint8)
            for j in range(30):
                np.add.at(vote, (np.arange(nS), codes[nearest[:, j]]), 1)
            tf = cats[vote.argmax(1)]
            res = pd.DataFrame({
                "row": rows,
                "fine_tr": tf,
                "major_tr": [ref_pack["f2major"][t] for t in tf],
                "six_tr": [ref_pack["f2six"][t] for t in tf],
                "confidence": vote.max(1) / 30.0,
                "label_source": "published_60k" if tag == "pub60k" else "extended_chunkNN",
            })
            res.to_csv(out_chunk, index=False, compression="gzip")
            log(f"DONE {tag} ({nS} cells, {time.time()-tc:.1f}s, median conf={res['confidence'].median():.3f})")

        # Assemble full or pub60k label table
        parts = [pd.read_csv(work_dir / f"{tag}.csv.gz") for tag, _ in tasks]
        all_res = pd.concat(parts, ignore_index=True).sort_values("row").reset_index(drop=True)
        if not pub60k_only:
            assert len(all_res) == n_input and np.array_equal(all_res["row"].to_numpy(), np.arange(n_input))
        ridx = all_res["row"].to_numpy(dtype=int)
        out_df = pd.DataFrame({
            "generated_cell_id": obs_names[ridx],
            "row_index": ridx,
            "sample_id": sample[ridx],
            "donor_id": donor[ridx],
            "group": group[ridx],
            "condition": condition[ridx],
            "primary_analysis_eligible": elig_flag[ridx],
            "support_donor_overlap": overlap_flag[ridx],
            "celltype_broad": all_res["six_tr"].to_numpy(),
            "celltype_major": all_res["major_tr"].to_numpy(),
            "celltype_fine": all_res["fine_tr"].to_numpy(),
            "transfer_confidence": all_res["confidence"].to_numpy(),
            "label_source": all_res["label_source"].to_numpy(),
            "in_published_60k": (all_res["label_source"] == "published_60k").to_numpy(),
            "in_primary_scope": in_primary[ridx],
        })
        suffix = "_pub60k" if pub60k_only else ""
        out_csv = OUT_ROOT / "annotated" / f"cell_labels_{method}_{coh}{suffix}.csv.gz"
        out_df.to_csv(out_csv, index=False, compression="gzip")
        log(f"ASSEMBLED {out_csv} ({len(out_df):,} cells, broad={out_df['celltype_broad'].value_counts().to_dict()})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", help="sepsis, covid, or ilisi_baselines")
    ap.add_argument("method", nargs="?", default=None)
    ap.add_argument("--pub60k-only", action="store_true")
    args = ap.parse_args()
    if args.mode == "ilisi_baselines":
        run_baselines()
    else:
        assert args.mode in ("sepsis", "covid") and args.method in ("bulk2sc", "bulk2scdiff_cal", "bulk2scdiff_measured")
        run_annotation(args.mode, args.method, pub60k_only=args.pub60k_only)


if __name__ == "__main__":
    main()
