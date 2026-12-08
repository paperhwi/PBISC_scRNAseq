"""Independent verification of bundled tables, SHA-256 data manifest, and headline statistics
for the 5-way bulk-only comparator benchmark (Real, PBiSC, scSemiProfiler, Bulk2SC, bulk2scDiff).

Usage:
  python verify_tables.py
  python verify_tables.py --export-xlsx
"""
import argparse
import hashlib
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata

PKG_ROOT = Path(__file__).resolve().parent
TAB_DIR = PKG_ROOT / "tables"
DEG_DIR = TAB_DIR / "deg_5way"
RDEG_DIR = TAB_DIR / "rare_deg_5way"

CT6 = ["T cell", "B cell", "Monocyte", "NK cell", "DC", "Other"]
CT4_FILE = {"T cell": "Tcell", "B cell": "Bcell", "NK cell": "NKcell", "Monocyte": "Monocyte"}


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


def file_sha256(p: Path) -> str:
    raw = p.read_bytes()
    if p.suffix.lower() in (".csv", ".json"):
        raw = raw.replace(b"\r\n", b"\n")
    return hashlib.sha256(raw).hexdigest()


def check_manifest():
    m = pd.read_csv(TAB_DIR / "00_data_manifest.csv")
    checked = 0
    for row in m.itertuples(index=False):
        p = PKG_ROOT / row.path
        assert p.exists(), f"Missing file in manifest: {row.path}"
        h = file_sha256(p)
        assert h == row.sha256, f"SHA-256 mismatch for {row.path}"
        checked += 1
    print(f"[PASS] Manifest SHA-256 verified ({checked} files)")


def check_fig5_ilisi():
    pre = pd.read_csv(TAB_DIR / "fig5_pre_pca_ilisi_5way.csv").set_index(["cohort", "source"])
    post = pd.read_csv(TAB_DIR / "fig5_post_harmony_ilisi_5way.csv")
    assert len(post) == len(pre) == 12
    for row in post.itertuples(index=False):
        ref_pre = float(pre.loc[(row.cohort, row.source), "ilisi_mean_of_medians"])
        assert abs(float(row.ilisi_pre_mean_of_medians) - ref_pre) < 1e-6, f"Pre-PCA iLISI mismatch {row}"
        assert abs(float(row.ilisi_delta_post_minus_pre) - (float(row.ilisi_post_mean_of_medians) - float(row.ilisi_pre_mean_of_medians))) < 1e-10
        assert abs(np.mean([row.ilisi_post_seed0, row.ilisi_post_seed1, row.ilisi_post_seed2]) - float(row.ilisi_post_mean_of_medians)) < 1e-10
    print(f"[PASS] Fig 5 pre-PCA & post-Harmony 30D PCA iLISI cross-checked ({len(post)} rows)")


def check_fig5_composition():
    units = pd.read_csv(TAB_DIR / "fig5_composition_5way_units.csv")
    summ = pd.read_csv(TAB_DIR / "fig5_composition_5way_summary.csv")
    l1 = pd.read_csv(TAB_DIR / "fig5_composition_L1_vs_RealB.csv")
    for row in summ.itertuples(index=False):
        g = units[(units.cohort == row.cohort) & (units.source == row.source) & (units.condition == row.condition)][row.cell_type]
        assert len(g) == int(row.count), f"Count mismatch {row}"
        assert abs(float(g.mean()) - float(row.mean)) < 1e-10
        assert abs(float(g.std(ddof=1)) - float(row.std)) < 1e-10
    for row in l1.itertuples(index=False):
        rvec = summ[(summ.cohort == row.cohort) & (summ.condition == row.condition) & (summ.source == "Real B")].set_index("cell_type").loc[CT6, "mean"].to_numpy() / 100.0
        gvec = summ[(summ.cohort == row.cohort) & (summ.condition == row.condition) & (summ.source == row.source)].set_index("cell_type").loc[CT6, "mean"].to_numpy() / 100.0
        val = round(float(np.abs(gvec - rvec).sum()), 4)
        assert abs(val - float(row.composition_L1_vs_RealB)) < 1e-6, f"L1 mismatch {row}: {val}"
    # Verify unified scSemiProfiler Real-A label transfer composition L1
    sc_cov_ctl = float(l1[(l1.cohort == "covid") & (l1.condition == "control") & (l1.source == "scSemiProfiler")]["composition_L1_vs_RealB"].iloc[0])
    pb_cov_ctl = float(l1[(l1.cohort == "covid") & (l1.condition == "control") & (l1.source == "PBISC")]["composition_L1_vs_RealB"].iloc[0])
    assert pb_cov_ctl < sc_cov_ctl, "Expected PBISC L1 < scSemiProfiler L1 under unified six_tr labels"
    print(f"[PASS] Fig 5 composition summary ({len(summ)} rows) & L1 vs Real B ({len(l1)} rows) exact match")


def check_fig5_programs():
    df = pd.read_csv(TAB_DIR / "fig5_published_disease_signals_5way.csv")
    for (coh, src), g in df.groupby(["cohort", "source"]):
        q_rec = bh(g["p"].to_numpy(float))
        assert np.allclose(q_rec, g["q_7"].to_numpy(float), equal_nan=True, atol=1e-12), f"BH q_7 mismatch {coh}/{src}"
    print(f"[PASS] Fig 5 published disease programs BH q_7 verified ({len(df)} rows)")


def check_fig5_deg():
    df = pd.read_csv(TAB_DIR / "fig5_deg_fidelity_5way.csv")
    for row in df.itertuples(index=False):
        rt = pd.read_csv(DEG_DIR / f"deg_{row.cohort}_{CT4_FILE[row.celltype]}_Real.csv.gz")
        gt = pd.read_csv(DEG_DIR / f"deg_{row.cohort}_{CT4_FILE[row.celltype]}_{row.source}.csv.gz")
        x, y = rt["logFC"].to_numpy(float), gt["logFC"].to_numpy(float)
        truth, call = rt["deg"].to_numpy(bool), gt["deg"].to_numpy(bool)
        ok = np.isfinite(x) & np.isfinite(y)
        if not bool(row.feasible):
            assert ok.sum() == 0
            assert np.isnan(row.r) and np.isnan(row.AUROC) and np.isnan(row.recall_same_sign)
            continue
        r_rec = float(np.corrcoef(x[ok], y[ok])[0, 1])
        au_rec = auroc(np.abs(y), truth)
        tp_same = int((call & truth & (np.sign(x) == np.sign(y))).sum())
        rec_same = float(tp_same / truth.sum())
        assert abs(r_rec - float(row.r)) < 1e-10, f"r mismatch {row}"
        assert abs(au_rec - float(row.AUROC)) < 1e-10, f"AUROC mismatch {row}"
        assert abs(rec_same - float(row.recall_same_sign)) < 1e-10, f"recall_same_sign mismatch {row}"
    # Confirm unified scSemiProfiler Sepsis B cell infeasibility flag
    b_sc = df[(df.cohort == "sepsis") & (df.celltype == "B cell") & (df.source == "scSemiProfiler")].iloc[0]
    assert not bool(b_sc["feasible"]) and b_sc["n_gen"] == "12/1"
    print(f"[PASS] Fig 5 broad DEG metrics recomputed from 48 gzipped tables ({len(df)} rows) exact match")


def check_fig6_similarity_and_rare_deg():
    prof = pd.read_csv(TAB_DIR / "fig6_interpatient_similarity_5way.csv")
    summ = pd.read_csv(TAB_DIR / "fig6_similarity_summary_5way.csv")
    for row in summ.itertuples(index=False):
        sub = prof[(prof.cohort == row.cohort) & (prof.subset == row.subset) & (prof.source == row.source)]
        assert len(sub) == int(row.n_profiles)
        if len(sub) > 0:
            assert abs(float(sub["median_interpatient_r"].median()) - float(row.median_r)) < 1e-10
            assert abs(float(sub["median_interpatient_r"].quantile(0.25)) - float(row.q25_r)) < 1e-10
            assert abs(float(sub["median_interpatient_r"].quantile(0.75)) - float(row.q75_r)) < 1e-10

    rdeg = pd.read_csv(TAB_DIR / "fig6_rare_deg_summary_5way.csv")
    n_checked = 0
    for row in rdeg.itertuples(index=False):
        if row.source == "Real" or not (bool(row.feasible) and bool(row.real_feasible)):
            continue
        safe = row.subset.replace("/", "_").replace(" ", "_")
        rt = pd.read_csv(RDEG_DIR / f"rare_deg_{row.cohort}_{safe}_Real.csv.gz")
        gt = pd.read_csv(RDEG_DIR / f"rare_deg_{row.cohort}_{safe}_{row.source}.csv.gz")
        x, y = rt["logFC"].to_numpy(float), gt["logFC"].to_numpy(float)
        truth, call = rt["deg"].to_numpy(bool), gt["deg"].to_numpy(bool)
        ok = np.isfinite(x) & np.isfinite(y)
        r_rec = float(np.corrcoef(x[ok], y[ok])[0, 1])
        assert abs(r_rec - float(row.logFC_r)) < 1e-10
        if truth.sum() > 0:
            assert abs(auroc(np.abs(y), truth) - float(row.AUROC)) < 1e-10
            tp_same = int((call & truth & (np.sign(x) == np.sign(y))).sum())
            assert abs(tp_same / truth.sum() - float(row.recall_same_sign)) < 1e-10
        n_checked += 1
    print(f"[PASS] Fig 6 similarity ({len(summ)} groups) & rare DEGs ({n_checked} feasible comparisons) exact match")


def check_qc_cvs():
    ms = pd.read_csv(TAB_DIR / "qc_matched_panel_umi_samples.csv")
    msum = pd.read_csv(TAB_DIR / "qc_matched_panel_umi_summary.csv")
    col_map = {"Real": "real_same_panel_median_umi", "Real QC panel": "real_qc_panel_median_umi", "scSemiProfiler": "scsemi_median_umi"}
    for row in msum.itertuples(index=False):
        v = ms[ms.cohort == row.cohort][col_map[row.source]]
        cv = float(v.std(ddof=1) / v.mean())
        assert abs(cv - float(row.cv)) < 1e-10, f"Matched CV mismatch {row}"

    cs = pd.read_csv(TAB_DIR / "qc_common_panel_umi_samples.csv")
    csum = pd.read_csv(TAB_DIR / "qc_common_panel_umi_summary.csv")
    for row in csum.itertuples(index=False):
        v = cs[(cs.cohort == row.cohort) & (cs.source == row.source)]["median_umi"]
        cv = float(v.std(ddof=1) / v.mean())
        assert abs(cv - float(row.cv)) < 1e-10, f"Common CV mismatch {row}"
    print(f"[PASS] QC matched-panel & common-panel sample-median CVs (ddof=1) exact match")


def export_excel():
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter

    sheets = [
        ("QC_Matrix_Summary", "qc_matrix_summary_all_sources.csv"),
        ("QC_Annotation_Transfer", "qc_annotation_transfer_summary.csv"),
        ("QC_Cal_vs_Measured_60k", "qc_bulk2scdiff_cal_vs_measured_60k.csv"),
        ("QC_Per_Sample", "qc_per_sample_summary.csv"),
        ("QC_Bulk2SC_Outlier_Sens", "audit_bulk2sc_outlier_sensitivity.csv"),
        ("QC_COVID_Rare_Markers", "audit_covid_rare_label_support.csv"),
        ("QC_PBISC_Depth_OOF_R2", "qc_pbisc_umi_target_association.csv"),
        ("Fig5_PreHarmony_iLISI", "fig5_pre_pca_ilisi_5way.csv"),
        ("Fig5_PostHarmony_iLISI", "fig5_post_harmony_ilisi_5way.csv"),
        ("Fig5_Comp_L1_vs_RealB", "fig5_composition_L1_vs_RealB.csv"),
        ("Fig5_Comp_Summary", "fig5_composition_5way_summary.csv"),
        ("Fig5_Comp_Bootstrap", "fig5_composition_5way_bootstrap.csv"),
        ("Fig5_Disease_Programs", "fig5_published_disease_signals_5way.csv"),
        ("Fig5_DEG_Fidelity_60k", "fig5_deg_fidelity_5way.csv"),
        ("Fig5_DEG_FullCell_Sens", "fig5_deg_fidelity_fullcell_sensitivity.csv"),
        ("Fig5_DEG_Independent_Sens", "fig5_deg_single_condition_donor_sensitivity.csv"),
        ("Fig5_DEG_scSemi_LabelSens", "fig5_deg_scsemi_label_sensitivity.csv"),
        ("Fig6_Rare_Parent_Shares", "fig6_rare_parent_shares_5way.csv"),
        ("Fig6_Rare_Patient_Boot", "fig6_rare_patient_bootstrap_5way.csv"),
        ("Fig6_Rare_Similarity", "fig6_similarity_summary_5way.csv"),
        ("Fig6_Rare_DEG_Summary", "fig6_rare_deg_summary_5way.csv"),
    ]
    wb = Workbook()
    wb.remove(wb.active)
    hdr_fill = PatternFill("solid", fgColor="0F4D92")
    hdr_font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
    body_font = Font(name="Arial", size=9.5, color="222222")
    thin = Side(style="thin", color="D9DEE5")
    border = Border(left=thin, right=thin, top=thin, bottom=thin)
    for title, fn in sheets:
        df = pd.read_csv(TAB_DIR / fn)
        ws = wb.create_sheet(title)
        for ci, col in enumerate(df.columns, start=1):
            cell = ws.cell(row=1, column=ci, value=str(col))
            cell.fill = hdr_fill; cell.font = hdr_font; cell.border = border
            cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        for ri, row in enumerate(df.itertuples(index=False), start=2):
            for ci, val in enumerate(row, start=1):
                v = None if pd.isna(val) else (val.item() if hasattr(val, "item") else val)
                c = ws.cell(row=ri, column=ci, value=v)
                c.font = body_font; c.border = border
        for ci, col in enumerate(df.columns, start=1):
            ws.column_dimensions[get_column_letter(ci)].width = min(max(len(str(col)) + 4, 12), 36)
        ws.freeze_panes = "A2"
    out_xlsx = TAB_DIR / "PBISC_FiveWay_Fig5_6_and_QC_Tables_20261208.xlsx"
    wb.save(out_xlsx)
    print(f"[PASS] Exported workbook: {out_xlsx}")


def main():
    ap = argparse.ArgumentParser(description="Verify bundled tables and headline metrics.")
    ap.add_argument("--export-xlsx", action="store_true", help="Also build the formatted multi-sheet Excel workbook.")
    args = ap.parse_args()
    check_manifest()
    check_fig5_ilisi()
    check_fig5_composition()
    check_fig5_programs()
    check_fig5_deg()
    check_fig6_similarity_and_rare_deg()
    check_qc_cvs()
    if args.export_xlsx:
        export_excel()
    print("ALL VERIFICATION CHECKS PASSED!")


if __name__ == "__main__":
    main()
