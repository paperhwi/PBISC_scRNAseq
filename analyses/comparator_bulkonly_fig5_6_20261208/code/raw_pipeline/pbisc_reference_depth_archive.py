"""Verify which archived COVID-19 runs can isolate reference depth."""

import hashlib
import json

import h5py
import numpy as np
import pandas as pd

from comparator_umi_variation import common_gene_ids, cv
from matched_panel_umi import ANALYSIS, OUT_ROOT, ROOT, column, matched_real_counts


FLOOR = ROOT / "new_inference_depth256_K4000_floor1e-4_20261021/covid"
ARCHIVES = {
    "earlier_ceiling_d0": ROOT / "NewLora/imperial_eskd_draw0_K4000_ceiling.h5ad",
    "latest_ceiling_d1": ROOT / "20261104 New reference dataset/imperial_eskd_newref_ceiling.h5ad",
    "legacy_k4000_poisson_d0": ROOT / "bulkonly_lora5_k4000_20261006/imperial_eskd/lora5k4_bulkonly_imperial_eskd_draw0.h5ad",
    "legacy_target_bulk_x256_floor_d0": FLOOR / "PBISC_imperial_eskd_draw0_depth256_K4000_floor0p0001.h5ad",
}
TABLES = OUT_ROOT / "tables"
R10 = ROOT / (
    "HSPC_CD56brightNK_COVID_analysis_summary_20261116/26_MultiDraw_Replication_20261119/"
    "generation_audit/R10_GENERATION_REQUEST_MANIFEST.json"
)


def summarize_archive(path, gene_ids):
    with path.open("rb") as source:
        sha = hashlib.file_digest(source, "sha256").hexdigest()
    with h5py.File(path, "r") as h5:
        samples = column(h5, "obs/sample_id")
        donors = column(h5, "obs/donor_id")
        genes = pd.Index(column(h5, "var/gene_id"))
        panel = genes.isin(gene_ids)
        assert genes.is_unique and len(genes) == 6000 and panel.sum() == len(gene_ids)
        assert h5["X/data"].dtype.kind in "iu"
        umi = matched_real_counts(h5, np.ones(len(samples), bool), {"common": panel})["common"]
        cells = pd.DataFrame({"sample": samples, "donor": donors, "umi": umi})
        groups = cells.groupby("sample")
        assert len(groups) == 164 and groups.size().eq(4000).all() and groups.donor.nunique().eq(1).all()
        result = groups.agg(donor=("donor", "first"), median_umi=("umi", "median"))
        info = {"path": path.relative_to(ROOT).as_posix(), "sha256": sha, "checkpoint_sha256": None}
        if "generation_protocol" in h5["uns"]:
            protocol = {key: str(value[()].decode() if value.dtype.kind in "SO" else value[()])
                        for key, value in h5["uns/generation_protocol"].items()}
            info.update(protocol)
            for key in ("primary_analysis_eligible", "support_donor_overlap"):
                flag = pd.Series(column(h5, "obs/" + key), index=samples)
                assert flag.groupby(level=0).nunique().eq(1).all()
                result[key] = flag.groupby(level=0).first().reindex(result.index).astype(bool)
        elif "provenance" in h5["uns"]:
            info["checkpoint_sha256"] = json.loads(h5["uns/provenance"][()])["checkpoint_sha256"]
        return result, genes, info


def main():
    gene_ids = common_gene_ids("covid")
    assert len(np.unique(gene_ids)) == 5745
    for name, path in ARCHIVES.items():
        print(f"Reading {name}: {path.name}", flush=True)
    records = {name: summarize_archive(path, gene_ids) for name, path in ARCHIVES.items()}
    earlier, earlier_genes, earlier_info = records["earlier_ceiling_d0"]
    latest, latest_genes, latest_info = records["latest_ceiling_d1"]
    pd.testing.assert_index_equal(earlier_genes, latest_genes)
    settings = ("K_cond", "cells_per_bulk", "steps", "eta", "generation_seed", "train_seed",
                "inference_factor", "training_factor", "readout")
    assert all(earlier_info[key] == latest_info[key] for key in settings)
    r10 = json.loads(R10.read_text(encoding="utf-8"))
    assert latest_info["sha256"] == r10["baseline"]["sha256"]
    bulk = ANALYSIS / "bulk_public/zenodo6497251_imperial_eskd/htseq_counts.csv"
    assert set(latest.index) <= set(pd.read_csv(bulk, nrows=0).columns)
    with bulk.open("rb") as source:
        assert hashlib.file_digest(source, "sha256").hexdigest() == r10["input_freeze"]["bulk_counts_sha256"]

    floor_prov = json.loads((FLOOR / "MODEL_PROVENANCE.json").read_text(encoding="utf-8"))
    floor_manifest = json.loads((FLOOR / "MANIFEST.json").read_text(encoding="utf-8"))
    legacy_records = json.loads((ANALYSIS / "cell_transcriptome_validation_20261014/results/"
                                 "generation_provenance.json").read_text(encoding="utf-8"))
    legacy_prov, = (row for row in legacy_records if (row["cohort"], row["K"], row["draw"]) ==
                    ("imperial_eskd", "k4000", 0))
    legacy_info = records["legacy_k4000_poisson_d0"][2]
    floor_info = records["legacy_target_bulk_x256_floor_d0"][2]
    assert floor_info["sha256"] == floor_manifest["sha256"]
    assert legacy_info["checkpoint_sha256"] == legacy_prov["checkpoint_sha256"] == floor_prov["checkpoint_sha256"]
    floor_info.update(checkpoint_sha256=floor_prov["checkpoint_sha256"],
                      K_cond=floor_prov["K_condition"], readout="threshold_then_floor",
                      target_bulk_multiplier=floor_prov["input_raw_bulk_multiplier"],
                      generation_seed=floor_prov["generation_seed_base"],
                      cells_per_bulk=floor_prov["N_generated_per_sample"],
                      steps=floor_prov["steps"], eta=floor_prov["eta"])
    legacy_info.update(K_cond=4000, readout="poisson", generation_seed=20260927,
                       cells_per_bulk=4000, steps=50, eta=0)

    shared_eligible = earlier.primary_analysis_eligible & latest.primary_analysis_eligible
    archived_medians = pd.read_csv(TABLES / "qc_pbisc_umi_same_covid_bulks.csv", index_col="sample_id")
    pd.testing.assert_index_equal(archived_medians.index.rename("sample"), latest.index)
    np.testing.assert_array_equal(archived_medians.earlier_ceiling_median, earlier.median_umi)
    np.testing.assert_array_equal(archived_medians.latest_ceiling_median, latest.median_umi)
    rows = []
    for name, (samples, _, info) in records.items():
        pd.testing.assert_series_equal(samples.donor, latest.donor)
        median_umi = samples.median_umi
        rows.append({"archive": name, "n_samples": len(samples), "n_donors": samples.donor.nunique(),
                     "n_genes": len(gene_ids), "cv_pct": 100 * cv(median_umi),
                     "mean_of_sample_medians": median_umi.mean(),
                     "n_both_ceiling_eligible": int(shared_eligible.sum()) if "ceiling" in name else None,
                     "cv_both_ceiling_eligible_pct": 100 * cv(median_umi[shared_eligible]) if "ceiling" in name else None,
                     **info})
    result = pd.DataFrame(rows)
    result.to_csv(TABLES / "qc_pbisc_covid_reference_depth_archive.csv", index=False)
    print(result[["archive", "cv_pct", "mean_of_sample_medians", "n_both_ceiling_eligible",
                  "cv_both_ceiling_eligible_pct"]].to_string(index=False))
    for name, samples in (("earlier", earlier), ("latest", latest)):
        print(name, "support-overlap samples:", ", ".join(samples.index[samples.support_donor_overlap]))


if __name__ == "__main__":
    main()
