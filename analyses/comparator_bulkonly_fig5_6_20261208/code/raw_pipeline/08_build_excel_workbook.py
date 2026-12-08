"""Build a single clean, publication-formatted Excel workbook containing all
QC, Figure 5 (5-way), Figure 6 (5-way), and Rare-Population DEG summary tables.
"""
import sys
from pathlib import Path

ROOT = Path(r"F:\PBISC")
sys.path.insert(0, str(ROOT / ".analysis_runtime"))

import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

OUT_ROOT = ROOT / "comparator_bulkonly_fig5_6_analysis_20261207"
TAB_DIR = OUT_ROOT / "tables"
OUT_XLSX = TAB_DIR / "PBISC_FiveWay_Fig5_6_and_QC_Tables_20261207.xlsx"

SHEETS = [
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


def style_sheet(ws, df):
    header_fill = PatternFill("solid", fgColor="0F4D92")
    header_font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
    body_font = Font(name="Arial", size=9.5, color="222222")
    zebra_fill = PatternFill("solid", fgColor="F5F7FA")
    thin = Side(style="thin", color="D9DEE5")
    border = Border(left=thin, right=thin, top=thin, bottom=thin)

    # Header
    for ci, col in enumerate(df.columns, start=1):
        cell = ws.cell(row=1, column=ci, value=str(col))
        cell.fill = header_fill
        cell.font = header_font
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        cell.border = border
    ws.row_dimensions[1].height = 24

    # Rows
    for ri, row in enumerate(df.itertuples(index=False), start=2):
        for ci, val in enumerate(row, start=1):
            if pd.isna(val):
                v = None
            elif hasattr(val, "item"):
                v = val.item()
            else:
                v = val
            cell = ws.cell(row=ri, column=ci, value=v)
            cell.font = body_font
            cell.border = border
            if ri % 2 == 1:
                cell.fill = zebra_fill
            if isinstance(v, float):
                cell.number_format = "0.0000" if abs(v) < 10 else "#,##0.00"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            elif isinstance(v, int) and not isinstance(v, bool):
                cell.number_format = "#,##0"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.alignment = Alignment(horizontal="left", vertical="center")

    # Auto column width (bounded)
    for ci, col in enumerate(df.columns, start=1):
        max_len = len(str(col))
        for ri in range(2, min(len(df) + 2, 200)):
            val = ws.cell(row=ri, column=ci).value
            if val is not None:
                max_len = max(max_len, len(str(val)))
        ws.column_dimensions[get_column_letter(ci)].width = min(max(max_len + 3, 10), 42)

    ws.freeze_panes = "A2"
    ws.auto_filter.ref = f"A1:{get_column_letter(len(df.columns))}{len(df)+1}"


def main():
    wb = Workbook()
    ws0 = wb.active
    ws0.title = "README_Overview"

    overview_rows = [
        ("Item", "Details"),
        ("Project", "5-Way Bulk-Only Benchmark: Real vs PBISC vs scSemiProfiler vs Bulk2SC vs bulk2scDiff (Fig. 5-6 + Rare DEGs + Detailed QC)"),
        ("Cohorts", "Sepsis (Ye et al. 2026: 122 bulk-only samples, 4,000 cells/sample = 488,000 cells) & COVID-19 (Imperial ESKD, Stephenson et al. 2025: 164 bulk-only samples, 4,000 cells/sample = 656,000 cells)"),
        ("Reference Donors (Identical 5-donor split)", "Sepsis: Res-S177, Skin-S46, Res-S174, HC16, HC12 (3 sepsis : 2 control); COVID-19: C31_1304, C197_2605, C237_2805, C240_2905, C85_2004 (1 pos : 4 neg)"),
        ("Primary bulk2scDiff File", "The delivery README designates bulk2scdiff_cal_* as primary. The 60k sensitivity also covers bulk2scdiff_measured_*."),
        ("Annotation Pipeline", "Pairwise Harmony, 30 PCs from 2,000 Real-A HVGs, and 30-NN majority vote. A Sepsis PBiSC rerun agreed with 99.97% of fine and 99.99% of broad labels."),
        ("DEG Revision", "Shared-panel CPM and BH, same-direction recall, single-condition donor sensitivity, and infeasibility recorded as missing values."),
        ("Comparison Scope", "Case-control group fidelity. Donor overlap and input/annotation scope differ across sources."),
        ("Sheets Included", f"{len(SHEETS)} quantitative summary tables covering QC, Fig. 5 (iLISI, 6-type composition, bootstrap, disease programs, Welch DEGs & split-half reliability), and Fig. 6 (rare shares, patient bootstrap, inter-patient similarity, rare-population DEGs)"),
    ]
    ov_df = pd.DataFrame(overview_rows[1:], columns=overview_rows[0])
    style_sheet(ws0, ov_df)
    ws0.column_dimensions["A"].width = 34
    ws0.column_dimensions["B"].width = 120
    for r in range(2, len(ov_df) + 2):
        ws0.cell(row=r, column=2).alignment = Alignment(horizontal="left", vertical="center", wrap_text=True)
        ws0.row_dimensions[r].height = 28

    for sheet_name, fname in SHEETS:
        p = TAB_DIR / fname
        if not p.exists():
            print(f"WARNING: missing {p}", flush=True)
            continue
        df = pd.read_csv(p)
        ws = wb.create_sheet(title=sheet_name[:31])
        style_sheet(ws, df)
        print(f"Added sheet {sheet_name} ({len(df)} rows x {len(df.columns)} cols)", flush=True)

    wb.save(OUT_XLSX)
    print(f"Saved workbook: {OUT_XLSX} ({OUT_XLSX.stat().st_size:,} bytes)", flush=True)


if __name__ == "__main__":
    main()
