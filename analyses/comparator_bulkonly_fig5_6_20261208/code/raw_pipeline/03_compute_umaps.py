"""Compute post-Harmony display UMAPs (n_neighbors=30, min_dist=0.3, random_state=20261024)
matching deliverables/manuscript_figures4papers_20261111/compute_umap.py for:
  - Real A + scSemiProfiler
  - Real A + Bulk2SC (pub60k)
  - Real A + bulk2scDiff_cal (pub60k)
(Real A + PBISC pub60k UMAP is reused directly from deliverables/annotated_h5ad_20261112/support/umap_{coh}_post_harmony.csv.gz)
"""
import concurrent.futures
import os
import sys
import time
from pathlib import Path

ROOT = Path(r"F:\PBISC")
sys.path.insert(0, str(ROOT / ".analysis_runtime"))
BASE_ILISI = ROOT / "bulkonly_lora5_20261006/analysis/integration_report_20261012/ilisi_floor_20261021"
ANN_PBISC = ROOT / "deliverables/annotated_h5ad_20261112"
OUT_ROOT = ROOT / "comparator_bulkonly_fig5_6_analysis_20261207"
EMB_DIR = OUT_ROOT / "annotated/embeddings"
UMAP_DIR = OUT_ROOT / "annotated/umaps"
UMAP_DIR.mkdir(parents=True, exist_ok=True)

import anndata as ad
import numpy as np
import pandas as pd
import umap


def run_one(job):
    coh, method = job
    t0 = time.time()
    out_p = UMAP_DIR / f"umap_{method}_{coh}_post_harmony.csv.gz"
    if out_p.exists():
        print(f"SKIP {out_p.name}", flush=True)
        return
    ref = ad.read_h5ad(BASE_ILISI / f"data/big/{coh}_ref.h5ad", backed="r")
    ref_obs = ref.obs[["six_type", "fine"]].copy()
    ref.file.close()

    if method == "scSemiProfiler":
        z = np.load(EMB_DIR / f"harmony_scsemiprofiler_{coh}.npz")
        post = np.vstack([z["post_r"], z["post_s"]])
        q_ann = pd.read_csv(ANN_PBISC / f"support/scsemiprofiler_annotation_{coh}.csv.gz")
        q_six = q_ann["six_tr"].astype(str).to_numpy()
        q_fine = q_ann["fine_tr"].astype(str).to_numpy()
    else:
        z = np.load(EMB_DIR / f"harmony_{method}_{coh}_pub60k.npz")
        post = np.vstack([z["post_r"], z["post_s"]])
        rows = z["rows"]
        lbl = pd.read_csv(OUT_ROOT / f"annotated/cell_labels_{method}_{coh}.csv.gz")
        sub = lbl.iloc[rows]
        q_six = sub["celltype_broad"].astype(str).to_numpy()
        q_fine = sub["celltype_fine"].astype(str).to_numpy()

    nR = len(ref_obs)
    nQ = len(q_six)
    assert post.shape[0] == nR + nQ
    print(f"START UMAP {coh}/{method} shape={post.shape}...", flush=True)
    emb = umap.UMAP(n_neighbors=30, min_dist=0.3, random_state=20261024, n_jobs=4).fit_transform(post)
    df = pd.DataFrame({
        "source": np.r_[np.repeat("Real A", nR), np.repeat(method, nQ)],
        "six_type": np.r_[ref_obs["six_type"].astype(str).to_numpy(), q_six],
        "fine": np.r_[ref_obs["fine"].astype(str).to_numpy(), q_fine],
        "umap1": emb[:, 0].astype(np.float32),
        "umap2": emb[:, 1].astype(np.float32),
    })
    df.to_csv(out_p, index=False, compression="gzip")
    print(f"DONE  UMAP {coh}/{method} in {time.time()-t0:.1f}s -> {out_p.name}", flush=True)


def main():
    jobs = [
        ("sepsis", "scSemiProfiler"),
        ("sepsis", "bulk2sc"),
        ("sepsis", "bulk2scdiff_cal"),
        ("covid", "scSemiProfiler"),
        ("covid", "bulk2sc"),
        ("covid", "bulk2scdiff_cal"),
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(run_one, j) for j in jobs]
        for fut in concurrent.futures.as_completed(futs):
            fut.result()


if __name__ == "__main__":
    main()
