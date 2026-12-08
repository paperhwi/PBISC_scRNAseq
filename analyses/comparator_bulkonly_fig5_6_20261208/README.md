# 5-Way Bulk-to-Single-Cell Comparator Benchmark (Figures 5–6 & UMI Depth QC, `2026-12-08`)

Real scRNA-seq와 4종 bulk-to-single-cell 생성 모델(**PBiSC**, **scSemiProfiler**, **Bulk2SC**, **bulk2scDiff** [calibrated / measured])을 두 코호트(**Ye 2026 Sepsis**, **Imperial ESKD COVID-19**)에서 동일한 Real A post-Harmony 30-NN 라벨 전이 체계로 비교·검수한 독립 재현 패키지입니다.

- **신규 비교 데이터셋 (`comparator_bulkonly_20261206`)**: Sepsis 122건 / COVID-19 164건 타깃 bulk 및 PBiSC와 동일한 5명 paired reference로 처음부터 학습한 Bulk2SC 및 bulk2scDiff K=4,000 생성본 (`provenance/`에 출처 README, `samples.csv`, `SHA256SUMS`, `*.RECEIPT.json` 수록; 원시 `.h5ad` 바이너리는 제외).
- **2026-12-08 검수 및 라벨 통일 반영**:
  1. `scSemiProfiler`의 Fig. 5 조성·광역 DEG를 기존 자체 라벨(`six_type`)에서 Real A 전이 라벨(`six_tr`)로 통일해 4개 생성 모델·전 패널에 단일 전이 체계를 적용했습니다(Sepsis B cell은 12/1 단위로 검정 불가 `NA`, 기존 `six_type` 대조 민감도표는 `tables/fig5_deg_scsemi_label_sensitivity.csv`에 보존).
  2. Supp. Fig. 18(Fig. 6 Part 1B) PBiSC 환자 단위를 최신 라벨(`annotated_h5ad_20261112`)과 동일 범위로 재산출했습니다.
  3. PBiSC 깊이 out-of-fold $R^2$를 시드 고정 환자→폴드 분할 20회 중앙값·범위로 교체했습니다(COVID-19 `0.67 [0.65–0.70]`, Sepsis `0.66 [0.46–0.69]`).
  4. QC Fig. 2의 fine 상태 수를 ~60k 세포 규모로 통일하고, DEG 검정 유전자/유의 DEG 표기 및 Sepsis Real CV(`40.1%`)를 보완했습니다.

## 빠른 실행 (통합 논문용 11개 그림 + 개별 27개 그림 독립 재현 + 표 전수 검산)

별도의 `.h5ad` 원본이나 외부 경로 없이 저장소에 포함된 `tables/`와 `plot_cache/`만으로 **최종 통합 논문용 그림 11종(`Figure 5`, `Figure 6`, `Supplementary Figures 1–9`)** 및 **개별 진단 그림 27종(Figure 5×8, Figure 6×6, QC×13)**을 모두 PNG/PDF/SVG로 재생성하고 핵심 수치를 검산할 수 있습니다.

```bash
pip install -r ../../requirements.txt

# 1. SHA-256 매니페스트 및 핵심 통계량(조성 L1, BH q, 광역/희귀 DEG, 유사도, UMI CV) 독립 검산
python analyses/comparator_bulkonly_fig5_6_20261208/verify_tables.py

# 2. 통합 논문용 11개 그림 + 개별 27개 그림 전체 재현 (기본 출력: analyses/comparator_bulkonly_fig5_6_20261208/figures/)
python analyses/comparator_bulkonly_fig5_6_20261208/reproduce_all_figures.py

# 선택 실행 예시
python analyses/comparator_bulkonly_fig5_6_20261208/reproduce_all_figures.py --only unified
python analyses/comparator_bulkonly_fig5_6_20261208/reproduce_all_figures.py --only fig5 --formats png,pdf
python analyses/comparator_bulkonly_fig5_6_20261208/reproduce_all_figures.py --out-dir ./reproduced_figs
python analyses/comparator_bulkonly_fig5_6_20261208/verify_tables.py --export-xlsx
```

## 핵심 결과 요약 (통일된 Real A 전이 라벨 기준)

### Figure 5 · 6개 광역 세포군 조성 L1 vs Real B (낮을수록 유사)

| 코호트 / 조건 | PBiSC | scSemiProfiler | Bulk2SC | bulk2scDiff (cal) |
| --- | ---: | ---: | ---: | ---: |
| Sepsis Control | **0.141** | 0.174 | 0.358 | 0.213 |
| Sepsis Case | **0.109** | 0.619 | 0.507 | 0.162 |
| COVID-19 Control | **0.281** | 0.286 | 0.740 | 0.290 |
| COVID-19 Case | **0.199** | 0.404 | 0.893 | 0.269 |

### Figure 5 · 광역 질환 DEG (~60k 생성 세포, 공통 CPM 패널; Sepsis / COVID-19 평균)

| 방법 | 60k raw logFC r | 60k AUROC | 60k 방향 일치 recall | 전체 세포 방향 일치 recall | 단일 조건 환자 60k r |
| --- | ---: | ---: | ---: | ---: | ---: |
| PBiSC | **0.601 / 0.426** | **0.856 / 0.898** | **57.1%** / 16.3% | 57.1% / 49.0% | **0.601 / 0.419** |
| Bulk2SC | 0.133 / 0.043 | 0.650 / 0.603 | 8.0% / 0.5% | 4.1% / 6.1% | 0.133 / 0.032 |
| bulk2scDiff (cal) | 0.244 / 0.122 | 0.675 / 0.636 | 3.8% / 0.4% | 2.3% / 0.5% | 0.244 / 0.109 |
| scSemiProfiler\* | 0.180 / 0.229 | 0.602 / 0.777 | 2.1% / **19.0%** | NA | 0.180 / 0.191 |

\* scSemiProfiler Sepsis는 Real A 전이 라벨(`six_tr`) 기준 B cell이 `12/1` 단위(control < 2)로 검정 불가(`NA`)하여 적격 3개 세포군(T, NK, Monocyte) 평균입니다. COVID-19는 4개 세포군 모두 적격입니다.

## 디렉터리 구성

| 경로 | 설명 |
| --- | --- |
| `reproduce_all_figures.py` | 통합 논문용 11개 그림(`unified_manuscript/`) + 개별 27개 그림 원클릭 독립 재현 CLI |
| `verify_tables.py` | `tables/00_data_manifest.csv` SHA-256 무결성 및 핵심 통계량 독립 재계산 검산 |
| `style_5way.py` | 공통 출판 스타일(색상, 폰트, 벡터/PNG 저장) |
| `download_comparator_matrices.py` | GitHub Release(`v2026.12.08-bulk2sc-bulk2scdiff-cells`)에서 Bulk2SC·bulk2scDiff annotated `.h5ad` 행렬·Pseudobulk·Harmony 임베딩 자동 다운로드 및 SHA-256 검증 CLI |
| `annotated_cells/` | Bulk2SC 및 bulk2scDiff(`cal` 전세포 488k/656k, `measured` pub60k 민감도 60k) 세포 단위 Real A 30-NN 전이 라벨 CSV 6종(`.csv.gz`, 총 19.4 MB) |
| `code/plot_unified_manuscript_portable.py` | 최종 통합 **Figure 5, Figure 6, Supplementary Figures 1–9** 생성 모듈 (번들 데이터 전용) |
| `code/plot_fig5_portable.py`, `plot_fig6_portable.py`, `plot_qc_portable.py` | 개별 진단 그림 27종 생성 모듈 (번들 데이터 전용) |
| `code/raw_pipeline/` | 원시 `.h5ad`부터 라벨 전이(`01`), 매트릭스·깊이 QC(`02a`/`02b`, `matched_panel_umi`, `common_panel_umi`, `comparator_umi_variation`, `pbisc_depth_audit`, `pbisc_reference_depth_archive`), UMAP(`03`), Fig. 5/6 계산(`04`/`05`), 민감도(`09`/`10`), post-Harmony iLISI(`12`), annotated `.h5ad` 조립(`13`)을 수행한 원본 분석 코드 전체 |
| `tables/` | 최종 요약·검정 CSV/JSON/히트맵 NPZ, 48종 광역 DEG(`deg_5way/`), 37종 희귀 DEG(`rare_deg_5way/`), `00_data_manifest.csv` |
| `plot_cache/` | 8종 Post-Harmony UMAP(`.csv.gz`), 정밀 KDE 곡선 캐시(`qc_kde_plot_cache.npz`), 전이 신뢰도 boxplot 통계(`qc_transfer_conf_bxpstats.json`), HSPC/scSemi 단계 메타데이터 JSON |
| `provenance/` | 비교군 생성본(`comparator_bulkonly_20261206`) README, `SHA256SUMS`, `samples.csv`, `*.RECEIPT.json`, GitHub Release 매니페스트(`release_bulk2sc_bulk2scdiff_manifest.csv`, `SHA256SUMS_release_bulk2sc_bulk2scdiff.txt`) |
| `reports/` | [`Fig5_6_FiveWay_Comparison_Report.md`](reports/Fig5_6_FiveWay_Comparison_Report.md), [`QC_Report_Bulk2SC_bulk2scDiff_vs_Real_PBISC_scSemi.md`](reports/QC_Report_Bulk2SC_bulk2scDiff_vs_Real_PBISC_scSemi.md), [`Audit_Corrections_20261208.md`](reports/Audit_Corrections_20261208.md) |

## 재현되는 그림 목록

### 1. 최종 통합 논문용 그림 (11종, `figures/unified_manuscript/`)
- **Main Figures (2종)**: `Figure5_BulkOnly_Composition_and_Disease_Programs_5way` (`a–t`), `Figure6_Assigned_Rare_Populations_and_Molecular_Profiles_5way` (`a–h`)
- **Supplementary Figures (9종)**:
  - `SuppFig1_PostHarmony_UMAPs_All4Generators_5way` (4종 생성 모델 전체 Post-Harmony UMAP + 패널별/요약 Post-Harmony vs Pre-PCA 30D PCA iLISI)
  - `SuppFig2_Donor_Composition_and_12Gene_Heatmaps_5way` (6개 광역 세포군 환자별 비율 + 12유전자 질환 프로그램 히트맵)
  - `SuppFig3_Sepsis_Welch_DEG_5way` (Sepsis 6종 DEG 지표 + 4×5 Volcano grid)
  - `SuppFig4_COVID_Welch_DEG_5way` (COVID-19 6종 DEG 지표 + 4×5 Volcano grid)
  - `SuppFig5_Rare_Patient_Frequencies_and_UMAPs_5way` (희귀 세포군 환자별 빈도 + 4종 생성 모델 희귀 UMAP)
  - `SuppFig6_Rare_Population_Disease_DEGs_5way` (희귀 세포군 Case-vs-Control DEG 요약 + 4×5 Volcano grid)
  - `SuppFig7_Matrix_QC_GeneDropout_and_TransferConf` (RNA 깊이·검출 유전자·극단치·유전자 결손·30-NN 전이 신뢰도)
  - `SuppFig8_Sample_UMI_Depth_Variation_Audit` (공통 패널 샘플 UMI ECDF 및 PBiSC/Bulk2SC/bulk2scDiff/scSemiProfiler 깊이 변동 기전)
  - `SuppFig9_Comparator_Failure_Mode_Mechanisms` (Bulk2SC Harmony HSPC 청크 쌍봉성·사전 정체성 및 bulk2scDiff 보정 트레이드오프)

### 2. 개별 진단 컴포넌트 그림 (27종, `figures/`)

- **Figure 5 (8종)**: `Fig5_Part1A_PostHarmony_UMAPs_5way`, `Fig5_Part1B_Expression_Depth_iLISI_Composition_5way`, `Fig5_Part2_Donor_Fractions_All6Types_5way`, `Fig5_Part3A_Published_Disease_Programs_5way`, `Fig5_Part3B_12Gene_Disease_Heatmaps_5way`, `Fig5_Part4A_DEG_Fidelity_Summary_5way`, `Fig5_Part4B_Volcano_Grid_Sepsis_5way`, `Fig5_Part4C_Volcano_Grid_COVID_5way`
- **Figure 6 (6종)**: `Fig6_Part1A_Rare_Parent_Shares_5way`, `Fig6_Part1B_Rare_Patient_Proportions_5way`, `Fig6_Part2_Rare_UMAP_Localization_5way`, `Fig6_Part3_Rare_Similarity_and_Markers_5way`, `Fig6_Part4A_Rare_Population_DEGs_5way`, `Fig6_Part4B_Rare_DEG_Volcanoes_5way`
- **QC Figures (13종)**: `QC_Fig1_Depth_Sparsity_Outliers`, `QC_Fig2_GeneCoverage_Dropout_TransferConf`, `QC_Fig3_MatchedSample_PanelUMI`, `QC_Fig4_SharedGenePanel_SampleUMI`, `QC_Fig5_Comparator_UMI_DepthVariation`, `QC_Fig6_PBiSC_BulkFeature_Depth`, `QC_Fig7_PBiSC_Composition_Depth`, `QC_Fig8_PBiSC_ReferenceDepth_Archive`, `QC_Fig9_scSemiProfiler_ExportPanelPoisson`, `QC_Fig8A_HSPC_Chunk_Bistability`, `QC_Fig8B_HSPC_PreHarmony_Identity`, `QC_Fig9A_Bulk2scDiff_Cal_vs_Meas_DEG`, `QC_Fig9B_Bulk2scDiff_Gene_Shifts`

## Bulk2SC 및 bulk2scDiff 생성 세포 라벨 CSV & Annotated `.h5ad` 행렬 자료

- **세포별 라벨 CSV (Git `main` 직접 수록, `annotated_cells/`, 6종 총 19.4 MB)**:
  - `cell_labels_bulk2sc_sepsis.csv.gz` (`488,000` cells), `cell_labels_bulk2sc_covid.csv.gz` (`656,000` cells)
  - `cell_labels_bulk2scdiff_cal_sepsis.csv.gz` (`488,000` cells), `cell_labels_bulk2scdiff_cal_covid.csv.gz` (`656,000` cells)
  - `cell_labels_bulk2scdiff_measured_sepsis_pub60k.csv.gz` (`60,000` pub60k cells), `cell_labels_bulk2scdiff_measured_covid_pub60k.csv.gz` (`60,000` pub60k cells)
- **대용량 Annotated `.h5ad` 단일세포 카운트 행렬 · Pseudobulk · Harmony 30D 임베딩 (GitHub Release [`v2026.12.08-bulk2sc-bulk2scdiff-cells`](https://github.com/paperhwi/PBISC_scRNAseq/releases/tag/v2026.12.08-bulk2sc-bulk2scdiff-cells), 총 2.71 GB)**:
  - 모든 `.h5ad`는 원본 카운트 행렬 `X`와 `var`를 바이트 변경 없이 보존하면서 `obs`에 Real A post-Harmony 30-NN 전이 라벨(`celltype_broad`, `celltype_major`, `celltype_fine`, `transfer_confidence`, `label_source`, `in_published_60k`, `in_primary_scope`), `uns['raw_input_sha256']`, `uns['annotation']`을 병합했습니다(`bulk2sc`·`bulk2scdiff_cal`은 `obsm['X_umap_post_harmony_pub60k']` 포함; `bulk2scdiff_measured`는 전세포 원본 `X` + `pub60k` 6만 세포 민감도 라벨 수록).
  - 다운로드 및 SHA-256 자동 검증:
    ```bash
    python analyses/comparator_bulkonly_fig5_6_20261208/download_comparator_matrices.py --list
    python analyses/comparator_bulkonly_fig5_6_20261208/download_comparator_matrices.py --all
    ```
