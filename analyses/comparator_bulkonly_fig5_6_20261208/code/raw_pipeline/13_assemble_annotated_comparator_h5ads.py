"""Assemble self-contained annotated .h5ad matrices (plus pseudobulk & Harmony embedding
tarballs) for Bulk2SC and bulk2scDiff (calibrated primary + measured sensitivity) across
Ye 2026 Sepsis and Imperial ESKD COVID-19.

Follows deliverables/annotated_h5ad_20261112/code/assemble_h5ad.py faithfully:
  - Copies X, var, layers, obsp, varm, varp natively via h5py (bit-for-bit untouched).
  - Merges verified Real-A post-Harmony 30-NN labels from annotated/cell_labels_*.csv.gz
    into obs (celltype_broad, celltype_major, celltype_fine, transfer_confidence,
    label_source, in_published_60k, in_primary_scope).
  - For bulk2sc & bulk2scdiff_cal, embeds obsm['X_umap_post_harmony_pub60k'] (NaN outside
    pub60k) verified 1:1 against annotated/umaps/ and annotated/embeddings/.
  - Verifies raw input SHA-256 against provenance/comparator_bulkonly_20261206_SHA256SUMS
    and records full provenance + pre/post-Harmony iLISI inside uns['annotation'].
  - Performs a full round-trip anndata readback audit on every written .h5ad.
  - Bundles Bulk2SC & bulk2scDiff pseudobulks and pub60k Harmony 30D embeddings into
    reproducible .tar.gz archives and writes SHA256SUMS + release manifest CSV.
"""
import hashlib
import json
import sys
import tarfile
import time
from pathlib import Path

ROOT = Path(r"F:\PBISC")
sys.path.insert(0, str(ROOT / ".analysis_runtime"))

import anndata as ad
from anndata.io import write_elem
import h5py
import numpy as np
import pandas as pd

COMP_DIR = ROOT / "comparator_bulkonly_20261206"
OUT_ROOT = ROOT / "comparator_bulkonly_fig5_6_analysis_20261207"
ANN_DIR = OUT_ROOT / "annotated"
H5_OUT_DIR = ANN_DIR / "h5ad"
REL_DIR = ANN_DIR / "release_bundle"
H5_OUT_DIR.mkdir(parents=True, exist_ok=True)
REL_DIR.mkdir(parents=True, exist_ok=True)

PROV_SHA_FILE = ROOT / "PBISC_scRNAseq/analyses/comparator_bulkonly_fig5_6_20261208/provenance/comparator_bulkonly_20261206_SHA256SUMS"
ILISI_CSV = OUT_ROOT / "tables/fig5_post_harmony_ilisi_5way.csv"

GZ = {"compression": "gzip", "compression_opts": 4}

SPECS = [
    {
        "cohort": "sepsis",
        "method": "bulk2sc",
        "ilisi_source": "Bulk2SC",
        "raw_rel": "ye2026_sepsis/bulk2sc_ye2026_sepsis_fig5ref_K4000.h5ad",
        "lbl_file": "cell_labels_bulk2sc_sepsis.csv.gz",
        "out_name": "bulk2sc_ye2026_sepsis_fig5ref_K4000_annotated.h5ad",
        "full_annotated": True,
        "has_umap": True,
    },
    {
        "cohort": "covid",
        "method": "bulk2sc",
        "ilisi_source": "Bulk2SC",
        "raw_rel": "imperial_eskd/bulk2sc_imperial_eskd_fig5ref_K4000.h5ad",
        "lbl_file": "cell_labels_bulk2sc_covid.csv.gz",
        "out_name": "bulk2sc_imperial_eskd_fig5ref_K4000_annotated.h5ad",
        "full_annotated": True,
        "has_umap": True,
    },
    {
        "cohort": "sepsis",
        "method": "bulk2scdiff_cal",
        "ilisi_source": "bulk2scDiff",
        "raw_rel": "ye2026_sepsis/bulk2scdiff_cal_ye2026_sepsis_fig5ref_K4000.h5ad",
        "lbl_file": "cell_labels_bulk2scdiff_cal_sepsis.csv.gz",
        "out_name": "bulk2scdiff_cal_ye2026_sepsis_fig5ref_K4000_annotated.h5ad",
        "full_annotated": True,
        "has_umap": True,
    },
    {
        "cohort": "covid",
        "method": "bulk2scdiff_cal",
        "ilisi_source": "bulk2scDiff",
        "raw_rel": "imperial_eskd/bulk2scdiff_cal_imperial_eskd_fig5ref_K4000.h5ad",
        "lbl_file": "cell_labels_bulk2scdiff_cal_covid.csv.gz",
        "out_name": "bulk2scdiff_cal_imperial_eskd_fig5ref_K4000_annotated.h5ad",
        "full_annotated": True,
        "has_umap": True,
    },
    {
        "cohort": "sepsis",
        "method": "bulk2scdiff_measured",
        "ilisi_source": "bulk2scDiff_measured",
        "raw_rel": "ye2026_sepsis/bulk2scdiff_measured_ye2026_sepsis_fig5ref_K4000.h5ad",
        "lbl_file": "cell_labels_bulk2scdiff_measured_sepsis.csv.gz",
        "out_name": "bulk2scdiff_measured_ye2026_sepsis_fig5ref_K4000_annotated.h5ad",
        "full_annotated": True,
        "has_umap": False,
    },
    {
        "cohort": "covid",
        "method": "bulk2scdiff_measured",
        "ilisi_source": "bulk2scDiff_measured",
        "raw_rel": "imperial_eskd/bulk2scdiff_measured_imperial_eskd_fig5ref_K4000.h5ad",
        "lbl_file": "cell_labels_bulk2scdiff_measured_covid.csv.gz",
        "out_name": "bulk2scdiff_measured_imperial_eskd_fig5ref_K4000_annotated.h5ad",
        "full_annotated": True,
        "has_umap": False,
    },
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def load_expected_sha() -> dict:
    out = {}
    for line in PROV_SHA_FILE.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        digest, rel = line.split(None, 1)
        out[rel.strip()] = digest.strip()
    return out


def assemble_one(spec: dict, exp_sha: dict, ilisi_df: pd.DataFrame) -> dict:
    t0 = time.time()
    coh = spec["cohort"]
    meth = spec["method"]
    raw_path = COMP_DIR / spec["raw_rel"]
    lbl_path = ANN_DIR / spec["lbl_file"]
    out_path = H5_OUT_DIR / spec["out_name"]

    raw_sha = sha256_file(raw_path)
    assert raw_sha == exp_sha[spec["raw_rel"]], f"Raw SHA mismatch for {spec['raw_rel']}"

    a_raw = ad.read_h5ad(raw_path, backed="r")
    obs0 = a_raw.obs.copy()
    n_obs, n_vars = int(a_raw.n_obs), int(a_raw.n_vars)
    uns_orig = {k: v for k, v in a_raw.uns.items()}
    a_raw.file.close()

    lbl = pd.read_csv(lbl_path, keep_default_na=False)
    ridx = lbl["row_index"].to_numpy(dtype=int)
    obs_idx_str = obs0.index.astype(str).to_numpy()
    assert np.array_equal(obs_idx_str[ridx], lbl["generated_cell_id"].astype(str).to_numpy()), "obs_names mismatch"
    assert np.array_equal(obs0["sample_id"].astype(str).to_numpy()[ridx], lbl["sample_id"].astype(str).to_numpy()), "sample_id mismatch"
    assert np.array_equal(obs0["donor_id"].astype(str).to_numpy()[ridx], lbl["donor_id"].astype(str).to_numpy()), "donor_id mismatch"
    assert np.array_equal(obs0["group"].astype(str).to_numpy()[ridx], lbl["group"].astype(str).to_numpy()), "group mismatch"

    group_all = obs0["group"].astype(str).to_numpy()
    if coh == "sepsis":
        in_primary_all = ~np.char.startswith(group_all.astype("U"), "ped")
    else:
        in_primary_all = obs0["primary_analysis_eligible"].astype(bool).to_numpy()
    assert np.array_equal(in_primary_all[ridx], lbl["in_primary_scope"].astype(bool).to_numpy()), "in_primary_scope mismatch"

    if spec["full_annotated"]:
        assert len(lbl) == n_obs and np.array_equal(ridx, np.arange(n_obs)), "Expected full-cell labels"
        broad_arr = lbl["celltype_broad"].astype(str).to_numpy()
        major_arr = lbl["celltype_major"].astype(str).to_numpy()
        fine_arr = lbl["celltype_fine"].astype(str).to_numpy()
        conf_arr = lbl["transfer_confidence"].to_numpy(dtype=np.float32)
        src_arr = lbl["label_source"].astype(str).to_numpy()
        pub60k_arr = lbl["in_published_60k"].astype(bool).to_numpy()
    else:
        broad_arr = np.full(n_obs, "unannotated", dtype=object)
        major_arr = np.full(n_obs, "unannotated", dtype=object)
        fine_arr = np.full(n_obs, "unannotated", dtype=object)
        conf_arr = np.full(n_obs, np.nan, dtype=np.float32)
        src_arr = np.full(n_obs, "unannotated_non_pub60k", dtype=object)
        pub60k_arr = np.zeros(n_obs, dtype=bool)
        broad_arr[ridx] = lbl["celltype_broad"].astype(str).to_numpy()
        major_arr[ridx] = lbl["celltype_major"].astype(str).to_numpy()
        fine_arr[ridx] = lbl["celltype_fine"].astype(str).to_numpy()
        conf_arr[ridx] = lbl["transfer_confidence"].to_numpy(dtype=np.float32)
        src_arr[ridx] = lbl["label_source"].astype(str).to_numpy()
        pub60k_arr[ridx] = lbl["in_published_60k"].astype(bool).to_numpy()

    obs = obs0.copy()
    obs["celltype_broad"] = pd.Categorical(broad_arr)
    obs["celltype_major"] = pd.Categorical(major_arr)
    obs["celltype_fine"] = pd.Categorical(fine_arr)
    obs["transfer_confidence"] = conf_arr
    obs["label_source"] = pd.Categorical(src_arr)
    obs["in_published_60k"] = pub60k_arr
    obs["in_primary_scope"] = in_primary_all
    obs.index.name = obs0.index.name

    obsm = {}
    if spec["has_umap"]:
        emb_npz = np.load(ANN_DIR / f"embeddings/harmony_{meth}_{coh}_pub60k.npz")
        u_rows = emb_npz["rows"].astype(int)
        u_df = pd.read_csv(ANN_DIR / f"umaps/umap_{meth}_{coh}_post_harmony.csv.gz")
        u_q = u_df[u_df["source"] == meth].reset_index(drop=True)
        assert len(u_q) == len(u_rows), f"UMAP row count mismatch {len(u_q)} vs {len(u_rows)}"
        assert np.array_equal(broad_arr[u_rows], u_q["six_type"].astype(str).to_numpy()), "UMAP broad mismatch"
        assert np.array_equal(fine_arr[u_rows], u_q["fine"].astype(str).to_numpy()), "UMAP fine mismatch"
        umap_mat = np.full((n_obs, 2), np.nan, dtype=np.float32)
        umap_mat[u_rows, 0] = u_q["umap1"].to_numpy(dtype=np.float32)
        umap_mat[u_rows, 1] = u_q["umap2"].to_numpy(dtype=np.float32)
        obsm["X_umap_post_harmony_pub60k"] = umap_mat

    il_row = ilisi_df[(ilisi_df["cohort"] == coh) & (ilisi_df["source"] == spec["ilisi_source"])].iloc[0]
    uns = dict(uns_orig)
    uns["annotation_not_performed"] = False
    uns["raw_input_filename"] = raw_path.name
    uns["raw_input_sha256"] = raw_sha
    uns["annotation_note"] = (
        "Cell-type labels transferred from Real A (30-NN majority vote in pairwise Harmony 30D PCA space; "
        "identical pipeline to PBISC annotated_h5ad_20261112). X and var are copied bit-for-bit untouched."
        if spec["full_annotated"]
        else "Sensitivity dataset: Real-A 30-NN labels transferred on the sample-balanced 60,000-cell pub60k subset "
             "(in_published_60k == True); remaining rows retain raw counts untouched with label_source='unannotated_non_pub60k'."
    )
    uns["annotation"] = {
        "method": "30-NN majority vote from Real A in pairwise Harmony 30D PCA space (01_annotate_comparators.py)",
        "reference": f"{coh}_ref.h5ad (Real A: {int(il_row['n_ref'])} cells)",
        "hvg": "2000 seurat_v3 on Real A raw counts",
        "pca": "30 PCs fitted on Real A lognorm(1e4) scaled by Real A mean/sd (clip [-10, 10]), random_state=0",
        "harmony": "harmonypy batch=source, max_iter_harmony=20, random_state=0",
        "knn": "30 nearest Real A cells; fine majority vote + reference majority mapping to major/broad; transfer_confidence=votes/30",
        "annotation_scope": "all_cells" if spec["full_annotated"] else "published_60k_subset_only",
        "n_cells_total": n_obs,
        "n_cells_annotated": int(len(lbl)),
        "n_cells_pub60k": int(pub60k_arr.sum()),
        "n_cells_primary_scope": int(in_primary_all.sum()),
        "ilisi_pre_pca_30d_pub60k": float(il_row["ilisi_pre_mean_of_medians"]),
        "ilisi_post_harmony_30d_pub60k": float(il_row["ilisi_post_mean_of_medians"]),
        "label_csv": spec["lbl_file"],
        "umap_key": "obsm['X_umap_post_harmony_pub60k']" if spec["has_umap"] else "none",
        "date": "2026-12-09",
    }

    if out_path.exists():
        out_path.unlink()
    with h5py.File(raw_path, "r") as s, h5py.File(out_path, "w") as f:
        for k, v in s.attrs.items():
            f.attrs[k] = v
        for k in s.keys():
            if k not in ("obs", "uns", "obsm"):
                s.copy(k, f)
        write_elem(f, "obs", obs, dataset_kwargs=GZ)
        write_elem(f, "uns", uns, dataset_kwargs=GZ)
        write_elem(f, "obsm", obsm, dataset_kwargs=GZ)

    # Full round-trip verification against raw X and label CSV
    a_new = ad.read_h5ad(out_path, backed="r")
    a_chk = ad.read_h5ad(raw_path, backed="r")
    assert a_new.shape == a_chk.shape == (n_obs, n_vars)
    assert np.array_equal(a_new.obs_names.astype(str).to_numpy(), a_chk.obs_names.astype(str).to_numpy())
    assert np.array_equal(a_new.var_names.astype(str).to_numpy(), a_chk.var_names.astype(str).to_numpy())
    rng = np.random.default_rng(20261209)
    sample_rows = np.sort(rng.choice(n_obs, size=500, replace=False))
    x_new = a_new.X[sample_rows].toarray()
    x_raw = a_chk.X[sample_rows].toarray()
    assert np.array_equal(x_new, x_raw), "Sampled X mismatch after h5py copy!"
    obs_new = a_new.obs
    assert np.array_equal(obs_new["celltype_broad"].astype(str).to_numpy()[ridx], lbl["celltype_broad"].astype(str).to_numpy())
    assert np.array_equal(obs_new["celltype_major"].astype(str).to_numpy()[ridx], lbl["celltype_major"].astype(str).to_numpy())
    assert np.array_equal(obs_new["celltype_fine"].astype(str).to_numpy()[ridx], lbl["celltype_fine"].astype(str).to_numpy())
    assert np.allclose(obs_new["transfer_confidence"].to_numpy(dtype=np.float32)[ridx], lbl["transfer_confidence"].to_numpy(dtype=np.float32), atol=1e-6)
    assert np.array_equal(obs_new["in_published_60k"].astype(bool).to_numpy()[ridx], lbl["in_published_60k"].astype(bool).to_numpy())
    assert np.array_equal(obs_new["in_primary_scope"].astype(bool).to_numpy()[ridx], lbl["in_primary_scope"].astype(bool).to_numpy())
    vc = obs_new["celltype_broad"].value_counts().to_dict()
    a_new.file.close()
    a_chk.file.close()

    out_sha = sha256_file(out_path)
    sz = out_path.stat().st_size
    print(f"[PASS] {out_path.name} ({sz/1e6:.2f} MB, {time.time()-t0:.1f}s) sha256={out_sha[:16]}... broad={vc}", flush=True)
    return {
        "asset_name": out_path.name,
        "local_path": str(out_path),
        "category": "annotated_h5ad",
        "cohort": coh,
        "method": meth,
        "n_cells_total": n_obs,
        "n_cells_annotated": int(len(lbl)),
        "n_genes": n_vars,
        "bytes": sz,
        "sha256": out_sha,
        "raw_input_sha256": raw_sha,
        "notes": (
            "All cells labeled + pub60k post-Harmony UMAP"
            if (spec["full_annotated"] and spec["has_umap"])
            else ("All cells labeled" if spec["full_annotated"] else "Full raw counts + pub60k sensitivity labels")
        ),
    }


def build_tar_gz(tar_path: Path, files: list[Path], arc_prefix: str) -> dict:
    t0 = time.time()
    if tar_path.exists():
        tar_path.unlink()
    with tarfile.open(tar_path, "w:gz", compresslevel=6) as tf:
        for p in sorted(files, key=lambda x: x.name):
            tf.add(p, arcname=f"{arc_prefix}/{p.name}")
    sha = sha256_file(tar_path)
    sz = tar_path.stat().st_size
    print(f"[PASS] {tar_path.name} ({len(files)} files, {sz/1e6:.2f} MB, {time.time()-t0:.1f}s) sha256={sha[:16]}...", flush=True)
    return {"asset_name": tar_path.name, "local_path": str(tar_path), "bytes": sz, "sha256": sha, "n_files": len(files)}


def main():
    skip_existing = "--skip-existing" in sys.argv
    exp_sha = load_expected_sha()
    ilisi_df = pd.read_csv(ILISI_CSV)
    manifest = []

    for spec in SPECS:
        out_path = H5_OUT_DIR / spec["out_name"]
        if skip_existing and out_path.exists():
            a_ex = ad.read_h5ad(out_path, backed="r")
            n_obs, n_vars = int(a_ex.n_obs), int(a_ex.n_vars)
            raw_sha = str(a_ex.uns.get("raw_input_sha256", exp_sha[spec["raw_rel"]]))
            a_ex.file.close()
            out_sha = sha256_file(out_path)
            sz = out_path.stat().st_size
            print(f"[SKIP] {out_path.name} ({sz/1e6:.2f} MB) sha256={out_sha[:16]}...", flush=True)
            manifest.append({
                "asset_name": out_path.name,
                "local_path": str(out_path),
                "category": "annotated_h5ad",
                "cohort": spec["cohort"],
                "method": spec["method"],
                "n_cells_total": n_obs,
                "n_cells_annotated": n_obs if spec["full_annotated"] else 60000,
                "n_genes": n_vars,
                "bytes": sz,
                "sha256": out_sha,
                "raw_input_sha256": raw_sha,
                "notes": (
                    "All cells labeled + pub60k post-Harmony UMAP"
                    if (spec["full_annotated"] and spec["has_umap"])
                    else ("All cells labeled" if spec["full_annotated"] else "Full raw counts + pub60k sensitivity labels")
                ),
            })
        else:
            manifest.append(assemble_one(spec, exp_sha, ilisi_df))

    # Bundle Bulk2SC & bulk2scDiff pseudobulk matrices
    pb_dir = ANN_DIR / "pseudobulks"
    pb_files = [
        p for p in pb_dir.iterdir()
        if p.is_file() and (p.name.startswith("Bulk2SC_") or p.name.startswith("bulk2scDiff_"))
    ]
    assert len(pb_files) == 20 or len(pb_files) == 18, f"Unexpected pseudobulk file count: {[p.name for p in pb_files]}"
    pb_tar = REL_DIR / "bulk2sc_bulk2scdiff_pseudobulks.tar.gz"
    if skip_existing and pb_tar.exists():
        pb_info = {"asset_name": pb_tar.name, "local_path": str(pb_tar), "bytes": pb_tar.stat().st_size, "sha256": sha256_file(pb_tar), "n_files": len(pb_files)}
        print(f"[SKIP] {pb_tar.name} ({pb_info['bytes']/1e6:.2f} MB) sha256={pb_info['sha256'][:16]}...", flush=True)
    else:
        pb_info = build_tar_gz(pb_tar, pb_files, "pseudobulks")
    manifest.append({
        "asset_name": pb_info["asset_name"],
        "local_path": pb_info["local_path"],
        "category": "pseudobulk_matrices_archive",
        "cohort": "sepsis+covid",
        "method": "bulk2sc+bulk2scdiff",
        "n_cells_total": np.nan,
        "n_cells_annotated": np.nan,
        "n_genes": 6000,
        "bytes": pb_info["bytes"],
        "sha256": pb_info["sha256"],
        "raw_input_sha256": "",
        "notes": f"{pb_info['n_files']} files: sample x broad-type summed count matrices (.npz) and metadata (_obs.csv) for Bulk2SC & bulk2scDiff (cal/measured; full & pub60k)",
    })

    # Bundle Bulk2SC & bulk2scDiff pre/post-Harmony 30D PCA embeddings (pub60k)
    emb_dir = ANN_DIR / "embeddings"
    emb_files = [
        p for p in emb_dir.iterdir()
        if p.is_file() and (p.name.startswith("harmony_bulk2sc_") or p.name.startswith("harmony_bulk2scdiff_"))
    ]
    assert len(emb_files) == 6, f"Unexpected embedding count: {[p.name for p in emb_files]}"
    emb_tar = REL_DIR / "bulk2sc_bulk2scdiff_harmony_embeddings_pub60k.tar.gz"
    if skip_existing and emb_tar.exists():
        emb_info = {"asset_name": emb_tar.name, "local_path": str(emb_tar), "bytes": emb_tar.stat().st_size, "sha256": sha256_file(emb_tar), "n_files": len(emb_files)}
        print(f"[SKIP] {emb_tar.name} ({emb_info['bytes']/1e6:.2f} MB) sha256={emb_info['sha256'][:16]}...", flush=True)
    else:
        emb_info = build_tar_gz(emb_tar, emb_files, "harmony_embeddings_pub60k")
    manifest.append({
        "asset_name": emb_info["asset_name"],
        "local_path": emb_info["local_path"],
        "category": "harmony_30d_embeddings_archive",
        "cohort": "sepsis+covid",
        "method": "bulk2sc+bulk2scdiff",
        "n_cells_total": np.nan,
        "n_cells_annotated": np.nan,
        "n_genes": 30,
        "bytes": emb_info["bytes"],
        "sha256": emb_info["sha256"],
        "raw_input_sha256": "",
        "notes": f"{emb_info['n_files']} files: pre-PCA and post-Harmony 30D coordinates vs Real A for Bulk2SC & bulk2scDiff (cal/measured, pub60k)",
    })

    mdf = pd.DataFrame(manifest)
    man_csv = REL_DIR / "release_bulk2sc_bulk2scdiff_manifest.csv"
    mdf.drop(columns=["local_path"]).to_csv(man_csv, index=False, lineterminator="\n")

    sha_txt = REL_DIR / "SHA256SUMS_release_bulk2sc_bulk2scdiff.txt"
    lines = [f"{r['sha256']}  {r['asset_name']}" for _, r in mdf.iterrows()]
    sha_txt.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"\nSaved manifest: {man_csv} ({len(mdf)} assets, total={mdf['bytes'].sum()/1e9:.2f} GB)")
    print(f"Saved checksums: {sha_txt}")


if __name__ == "__main__":
    main()
