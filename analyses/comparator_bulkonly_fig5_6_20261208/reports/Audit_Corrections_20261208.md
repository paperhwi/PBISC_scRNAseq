# Figure 5–6 5종 비교 분석 재검수 결과 (2026-12-08)

대상: `comparator_bulkonly_fig5_6_analysis_20261207` (코드, 표, 그림, 보고서)  
변경 전 원본: `_audit_backup_20261208/`

## 1. 결론

주요 결론(PBiSC의 logFC r·AUROC 우위, Bulk2SC 조성 편향, bulk2scDiff 분포 압축, COVID-19 60k에서 scSemiProfiler recall 우위)은 **모두 유지**된다. 계산 오류 1건(Supp. Fig. 18의 PBiSC 입력)과 재현 불가 수치 1건(PBiSC 깊이 R²)을 고쳤고, 나머지는 표기·범위 문제다.

## 2. 독립 재계산으로 확인한 항목 (일치)

| 영역 | 확인 방법 | 결과 |
| --- | --- | --- |
| 보고서 수치 ↔ 표 | Fig. 5 조성 L1, 평균±SD, 질환 프로그램 Δ와 명목/BH 개수, 광역 DEG r·AUROC·recall(60k, 전체 세포, 단일 조건), Fig. 6 유사도, 희귀 DEG, HSPC 마커 | 전부 일치 |
| 질환 프로그램 | Real B COVID T IFN을 h5ad에서 별도 코드로 재계산 | Δ 0.952, p 0.006 일치 |
| 광역 DEG 파이프라인 | scSemiProfiler pseudobulk를 h5ad에서 다시 만들어 DEG 재계산 | r, AUROC, recall이 저장값과 동일 |
| Pseudobulk | 그룹을 무작위로 골라 원본 h5ad 카운트 합과 비교 (Bulk2SC, bulk2scDiff, PBiSC) | 6,000개 유전자 전부 차이 0 |
| 라벨 ↔ h5ad 행 | 비교 모델 6개 표는 row_index로, PBiSC 표는 위치로 대조 | 전부 일치 |
| 60k 부분집합 | 범위, 샘플 균형, 세 비교 모델이 같은 행을 쓰는지 | 정상 |
| iLISI | 임베딩에서 다시 계산 | 저장값과 일치 |
| QC 깊이 | 매트릭스 요약, 동일/공통 패널 CV, scSemiProfiler 단계별 CV, bulk2scDiff UMI 범위, Bulk2SC·PBiSC 재가중, 극단치, 보관 실행 CV | 전부 일치 (CV는 모두 ddof=1) |
| COVID 제외 5개 방문 | 362개 매핑표와 대조 | 실측 scRNA 대응 검체가 없음. Real에 적용한 제외가 실제로는 아무것도 빼지 않는 것은 정상 |

## 3. 수정 사항

| # | 문제 | 수정 | 영향 |
| --- | --- | --- | --- |
| 1 | **Supp. Fig. 18 (Fig. 6 Part 1B)의 PBiSC 환자 단위가 이전 라벨 판(2026-11-10)에서 왔다.** 다른 Fig. 5–6 분석이 쓰는 현재 라벨(annotated_h5ad_20261112)과 최대 3.1%p 달랐다. 또 COVID 제외 5개 방문이 PBiSC에만 남아 있었다(PBiSC 76개 단위 vs Bulk2SC·bulk2scDiff 73개). Real과 scSemiProfiler 보관값은 다시 계산한 값과 완전히 일치했다. | `05_fig6_and_rare_deg_compute.py` step2에서 PBiSC를 현재 라벨로, 비교 모델과 같은 범위에서 다시 계산(`--supp18-only`). 표, 그림, 워크북을 다시 만들었다. | 유의/비유의가 뒤집힌 검정은 없다. PBiSC 6개 검정의 별 등급만 바뀌었다(예: Sepsis Macrophage case ** → *, COVID B_ASC_IgG case * → **). |
| 2 | **PBiSC 깊이 out-of-fold R²가 재현되지 않았다.** 섞지 않은 `GroupKFold`는 동률 환자 크기를 불안정하게 정렬하므로, 폴드 배정이 라이브러리 버전에 따라 바뀐다. | `pbisc_depth_audit.py`가 시드를 고정한 환자→폴드 분할 20회의 중앙값과 범위를 보고하도록 바꿨다(`--association-only`). QC Fig. 6에 범위 막대를 추가했다. | 정규화 발현 R²: COVID-19 0.67 → 0.67 (0.65–0.70), Sepsis 0.71 → **0.66 (0.46–0.69)**. 원시 read 총량 R²는 두 코호트 모두 −0.03으로 그대로다. 결론은 같다. |
| 3 | QC Fig. 2c·f의 fine 상태 수를 서로 다른 세포 수(488k/656k vs 51k/60k)에서 비교했다. | `02b`에 `n_fine_populated_60k`를 추가하고, 그림을 약 60k 규모로 통일했다. | bulk2scDiff (cal) fine 상태 수: Sepsis 44 → 42, COVID-19 39 → 35 |
| 4 | QC 보고서와 Fig. 2의 "DEG 패널 중 523개 출력 0"이 실제로는 **검정한 전체 유전자 5,610개**를 가리켰다. | 문구를 "DEG 검정 유전자 5,610개 중 523개(유의 DEG 35개 중 0개)"로, 범례를 "DEG-tested genes"로 바꿨다. | 표기만 바뀜 |
| 5 | QC 보고서 표의 "샘플 중앙 UMI CV" 열이 행마다 다른 패널·검체 기준으로 계산됐다. Sepsis Real은 NA였다. | 각 행의 기준을 각주로 밝히고, Sepsis Real을 40.1%(108개 샘플)로 채웠다. | 표기 |
| 6 | K4000 깊이 표(164/122)에 primary scope 밖의 PIC06과 C31 support-overlap 3개 방문이 포함됐다. | 이 범위를 보고서에 명시하고 primary-scope 값을 병기했다(PBiSC 12.35/14.78%, Bulk2SC 2.95/15.25%). | 변화 ≤ 0.07%p |
| 7 | QC Fig. 8A 범례가 하드코딩돼 있었다("0.03%"; 실제 값은 0.03–0.04%). 주석에 정리되지 않은 문장이 남아 있었다. | 범례를 데이터로 생성하게 하고 주석을 정리했다. | 표기 |
| 8 | scSemiProfiler가 Fig. 5 안에서 라벨 체계를 섞어 썼다. 조성·광역 DEG만 자체 라벨 `six_type`을, 질환 프로그램·UMAP·Fig. 6은 Real A 전이 라벨 `six_tr`/`fine_tr`을 썼다. | `04_fig5_compute.py` Step 2(조성)와 Step 4(광역 DEG)를 모두 Real A 전이 라벨(`six_tr`)로 통일해 모든 생성 모델·전 패널에 동일 전이 체계를 적용했다. 검정 불가 arm(`n_case < 2` 또는 `n_ctrl < 2`)은 `0.0` 대신 `NA`(`feasible=False`)로 기록하고, volcano 패널의 `n` 표시 오류(`0/0`)도 수정했다(`06_plot_fig5_5way.py`). 기존 `six_type`과의 대조표는 `10_scsemi_label_sensitivity.py` / `fig5_deg_scsemi_label_sensitivity.csv`에 보존했다. | scSemiProfiler 조성 L1: COVID control 0.221 → **0.286**(PBiSC 0.281이 전 4개 층에서 최저), Sepsis case 0.461 → **0.619**. 광역 DEG: Sepsis B cell이 12/1로 검정 불가(`NA`), 적격 3개 세포군 평균 r 0.180 / AUROC 0.602 / recall 2.1%. COVID-19(4개 세포군) r 0.229 / AUROC 0.777 / recall 19.0%(PBiSC 60k 16.3%보다 높다는 판단 유지). |
| 9 | iLISI는 질의 세포 자신을 이웃에 포함하고, 제곱 거리에 커널을 적용한다. | 보고서에 방법을 명시만 했다. 기존 파이프라인과 연속성을 지키려고 코드는 바꾸지 않았다. | 모든 소스에 같은 편향(+0.035 수준)이 걸리므로 순위는 같다. |
| 10 | Sepsis 패널의 중복 심볼 10개는 첫 번째 ID만 쓴다. | 보고서에 명시했다. 모든 소스가 같은 방식이라 코드는 유지했다. | QC Fig. 2b의 출력 0 유전자 수가 2–3개 과대 집계된다. |
| 11 | **Fig. 6e–h 희귀 상태 타-환자 분자 유사도의 세포 수 하한이 비대칭이었다.** `05_fig6_and_rare_deg_compute.py` Step 3의 `min_cells_for()`에 `source != "Real"` 조건이 들어가 Real에만 `≥3`이 적용됐고(Sepsis `Mono_c06-CD14-MKI67` Real `24개 r=0.522 → 17개 r=0.669`), Sepsis `adult_ICU_ctrl` 포함 및 COVID 5개 제외 방문 처리가 제출본 PDF와 달랐다. | `05_fig6_and_rare_deg_compute.py` Step 3(`--similarity-only`)에서 `source != "Real"`을 제거해 5개 소스 모두 동일한 하한(`Mono·MKI67 ≥1`, `CD14mono_dex ≥2`, 기타 `≥3`)과 제출본 표본 범위(Sepsis `adult_HC + adult_sepsis`, COVID `in_primary_scope` case/control)로 통일했다. 표, 워크북, `Fig6_Part3`, 통합 `Figure 6`, GitHub 패키지를 갱신했다. | Real·PBiSC·scSemiProfiler 19개 그룹 전체가 제출본 PDF(`270` Sepsis / `625` COVID 프로필)와 `max |Δn| = 0`, `max |Δr| = 0.000000`으로 완전 일치. Bulk2SC·bulk2scDiff도 동일 기준으로 산출됨(총 `619` Sepsis / `1,311` COVID 프로필). |

## 4. 갱신한 산출물

- 코드: `04_fig5_compute.py`, `05_fig6_and_rare_deg_compute.py`, `06_plot_fig5_5way.py`, `pbisc_depth_audit.py`, `02b_qc_annotation_and_plots.py`, `09_plot_qa_mechanism_figs.py`, `08_build_excel_workbook.py`, 신규 `10_scsemi_label_sensitivity.py`
- 표: `fig5_composition_5way_units.csv`, `fig5_composition_5way_summary.csv`, `fig5_composition_5way_bootstrap.csv`, `fig5_composition_L1_vs_RealB.csv`, `fig5_deg_fidelity_5way.csv`, `fig5_deg_single_condition_donor_sensitivity.csv`, `deg_5way/*scSemiProfiler*.csv.gz`, `fig6_rare_patient_units_5way.csv.gz`, `fig6_rare_patient_bootstrap_5way.csv`, `qc_pbisc_umi_target_association.csv`, `qc_annotation_transfer_summary.csv`, `qc_hspc_chunk_bistability_covid.csv`, 신규 `fig5_deg_scsemi_label_sensitivity.csv`, 워크북(시트 2개 추가)
- 그림: Fig5_Part1B, Fig5_Part2, Fig5_Part4A, Fig5_Part4B, Fig5_Part4C, Fig6_Part1B, QC_Fig1, QC_Fig2, QC_Fig6, QC_Fig7, QC_Fig8A
- 보고서: 두 md 보고서, docx(scSemiProfiler 통일 수치·R² 문장·갱신된 그림), 최신 발표자료 `..._QA_PBiSC_Depth_QA21_20261207.pptx`

> [!WARNING]
> `PBiSC_Fig5-6_Comparator_Audit_10min_QA_PBiSC_Depth_20261207.pptx`는 PowerPoint에서 열려 있어(잠금 파일 있음) 수정하지 않았다. 이전 판의 다른 발표자료에는 바뀐 그림과 수치가 들어 있지 않다.
