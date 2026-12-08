# Figure 5–6 5종 비교 검수 및 수정 결과

2026-12-07 · PBiSC 연구팀 내부 검토

## 결론

PBiSC는 Sepsis와 ESKD COVID-19 모두에서 4개 광역 세포군 평균 logFC 상관 및 Real-DEG 순위 AUROC가 가장 높았다. Bulk2SC의 가장 큰 차이는 광역 조성 편향과 여러 질환 프로그램의 방향 손실이었다. bulk2scDiff는 평균 조성과 여러 프로그램의 방향을 더 잘 재현했지만, 환자 간 분산과 효과 크기가 작았다. COVID-19의 약 60k 세포 조건에서는 scSemiProfiler의 DEG recall이 PBiSC보다 높았고, PBiSC는 생성 세포를 더 사용했을 때 COVID-19 recall이 올라갔다.

## 검수에서 수정한 항목

| 항목 | 수정 및 영향 |
| --- | --- |
| Fig. 5 DEG CPM | 실측은 저장 유전자 전체, 생성은 DEG 패널로 나뉘던 CPM 분모를 Sepsis 5,664개, COVID-19 5,610개 공통 검정 유전자로 통일했다. BH에는 동일 패널을 사용하고 Welch p를 구할 수 없는 유전자는 보정에 p=1을 적용했다. |
| DEG의 방향과 유효성 | 원래 unsigned recall과 함께 동일 방향 recall·precision을 저장했다. Bulk2SC COVID B cell의 disattenuated r≈2.02는 보정 실패로 표시하고 원값을 진단 열에 보존했다. 해당 60k의 생성 control은 4개 평가 단위였다. Real split-half AUROC는 반복성 benchmark로 표기했다. |
| COVID-19 방문 범위 | 기존 임상 제외 5개 방문을 disease-program 계산 및 Real DEG에도 적용했다. 생성 K4000의 reference-overlap 3개 방문 제외는 primary scope에서 적용된다. 동일 환자가 양 조건에 등장하는 영향을 확인할 수 있도록 single-condition donor 민감도를 별도로 계산했다. |
| Disease-program 다중 검정 | 명목 p와 각 모델·코호트별 7개 프로그램의 BH q를 함께 제공했다. 명목 Welch CI/p는 환자 중복이 있는 COVID 분석에서 탐색적으로 읽는다. |
| Fig. 6 평가 불가 | 분자 유사도 미산출은 NA이며, 희귀 DEG의 실측·생성 feasibility를 구분했다. 사전 정의한 27개 상태의 검정 단위 수를 모두 수록했다. Cross-state Real 기준선에서도 같은 환자를 제외했다. |
| QC 해석 | iLISI는 30D PCA에서 Harmony **이전**에 계산된 source 혼합도다. 전이 투표는 정답 확률로 보정된 지표가 아니다. Bulk2SC 극단치 제외와 COVID HSPC raw marker 진단을 추가했다. |
| Fig. 6 환자별 희귀 빈도 (2026-12-08) | Supp. Fig. 18 확장의 PBiSC 환자 단위가 이전 PBiSC 라벨 판(2026-11-10)에서 왔고(현재 라벨 대비 최대 3.1%p 차이), COVID 제외 5개 방문도 PBiSC에만 남아 있었다. 현재 라벨과 Bulk2SC·bulk2scDiff와 같은 범위로 PBiSC를 다시 산출했다(Real·scSemiProfiler 보관값은 재산출과 완전 일치). 유의/비유의 판정이 바뀐 항목은 없고 PBiSC 6개 검정의 별 등급만 바뀌었다. |
| scSemiProfiler 라벨 통일 (2026-12-08) | 기존에 Fig. 5 조성·광역 DEG만 scSemiProfiler 자체 라벨(`six_type`)을 쓰고 질환 프로그램·UMAP·Fig. 6은 Real A 전이 라벨(`six_tr`/`fine_tr`)을 쓰던 혼용을 해소하여, 모든 생성 모델과 모든 Fig. 5–6 패널을 Real A post-Harmony 30-NN 전이 라벨로 통일했다. 통일 후 scSemiProfiler Sepsis B cell은 12/1 단위(control < 2)로 검정 불가(`NA`)가 되어 Sepsis 평균은 적격 3개 세포군(T, NK, Monocyte) 기준이다. 기존 `six_type` 비교값은 민감도 표에 보존했다. |
| Fig. 6e–h 분자 유사도 하한·범위 일치 (2026-12-08) | `05_fig6_and_rare_deg_compute.py` Step 3에서 `source != "Real"` 조건 때문에 Real에만 세포 수 하한 `≥3`이 걸려 있던 비대칭을 제거하고, 모든 5개 소스에 제출본 원고와 동일한 대칭 하한(`Mono_c06-CD14-MKI67 ≥1`, `CD14mono_dex ≥2`, 기타 `≥3`) 및 표본 범위(Sepsis `adult_HC + adult_sepsis`, COVID-19 `in_primary_scope` case/control)를 적용했다. 재산출 후 Real·PBiSC·scSemiProfiler 19개 그룹이 제출본 PDF(`270` Sepsis / `625` COVID 프로필)와 소수점 6자리까지 완전 일치한다(Bulk2SC·bulk2scDiff 포함 총 `619` / `1,311` 프로필). |

## 비교 설계와 해석 범위

- Sepsis 122개, COVID-19 164개 bulk input에 대해 PBiSC, Bulk2SC, bulk2scDiff는 동일 생성 대상과 샘플당 4,000개 세포를 사용한다. Sepsis paired reference는 3 case / 2 control, COVID-19는 1 positive / 4 negative다.
- PBiSC는 사전학습 후 LoRA로 적응했고 두 bulk comparator는 5명 레퍼런스에서 처음부터 학습했다. 아키텍처, 사전학습, calibration, readout 및 donor draw의 기여를 분리하는 ablation은 이 실험 설계에 없다.
- scSemiProfiler는 기존 전달본 51,000 / 60,000개 세포에 해당한다. 생성 대상의 환자 범위가 K4000 모델과 다르다. Fig. 5 조성 평가에서 Real B와 K4000 모델 간 공통 환자 수는 Sepsis case/control 0/0, COVID-19 7/0이다. scSemiProfiler와 Real B의 COVID-19 공통 환자 수는 12/12다. 조성 L1은 질환군 평균 비율의 거리다.
- iLISI와 UMAP에는 Real A와 대상 소스를 비교한다. UMAP은 비교 쌍별 Harmony 후 각각 적합된 좌표로, 패널 사이의 좌표 위치를 직접 비교할 수 없다. 질환 프로그램은 Real B, 광역 DEG는 full Real, 희귀 분자 유사도와 희귀 DEG는 Real A+B를 기준으로 계산했다.
- 그림과 표의 결과는 해당 전달본과 전이 라벨에 대한 평가다. count 및 라벨 파일을 검수했고 모델 재학습과 새 reference draw는 수행 범위 밖이었다.

## Figure 5 · 조성, 질환 효과, DEG

**Bulk2SC의 조성 편향.** COVID-19 case에서 전이된 Monocyte 비율은 48.6%로 Real B 14.9%보다 높고, T cell은 21.4%로 Real B 46.4%보다 낮았다. 조성 L1은 PBiSC / Bulk2SC / bulk2scDiff / scSemiProfiler 순서로 Sepsis case 0.109 / 0.507 / 0.162 / 0.619, COVID-19 case 0.199 / 0.893 / 0.269 / 0.404였다. Real A 전이 라벨 통일 후 COVID-19 control에서도 PBiSC 0.281이 scSemiProfiler 0.286보다 낮아, 네 코호트×조건 모두에서 PBiSC의 조성 L1이 가장 작았다(Sepsis control 0.141 vs scSemiProfiler 0.174). Bulk2SC는 bulk-derived cell-type proportions를 통해 생성 분포를 조절한다. TAPE의 원래 비율을 이 전달본에서 직접 확인할 수 없어, 조성 편향에서 deconvolution과 라벨 전이의 기여는 분리되지 않는다.

**bulk2scDiff의 좁은 분포.** COVID-19 case B cell 환자별 비율의 평균±SD는 Real B 17.3±8.6%, PBiSC 18.0±9.4%, bulk2scDiff 10.9±0.8%다. COVID-19 T IFN 프로그램 Δ는 Real B +0.95, PBiSC +0.80, Bulk2SC +0.02, bulk2scDiff +0.12, scSemiProfiler +2.19다. 단일 조건 환자만 남겨도 해당 IFN 예의 크기 패턴이 이어졌다. 반면 COVID Monocyte S100 계열 프로그램 Real B의 Δ는 +0.99에서 +0.19로 바뀌어 방문 구성에 민감했다. PBiSC도 Sepsis Monocyte MHC-II 감소 크기를 과소추정했다(−0.64 vs Real B −1.80). 

기발표 방향 일치와 유의 기준을 동시에 만족한 프로그램 수는 아래와 같다. 분모는 코호트당 7개다. 프로그램 Δ는 case와 control의 donor-condition 평균 log2(CPM+1) 점수 차이다.

| 방법 | 명목 p 기준 Sepsis / COVID | 7개 프로그램 BH 기준 Sepsis / COVID |
| --- | --- | --- |
| Real B | 6 / 7 | 4 / 7 |
| PBiSC | 6 / 7 | 6 / 7 |
| Bulk2SC | 3 / 3 | 3 / 3 |
| bulk2scDiff (cal) | 7 / 6 | 7 / 6 |
| scSemiProfiler | 4 / 6 | 4 / 6 |

**광역 질환 DEG.** T, B, NK, Monocyte 평균이며 각 셀은 Sepsis / COVID-19 순서다. 방향 일치 recall의 기준은 실측에서 BH q<0.05 및 |log2FC|≥1인 유전자다. 평가용 약 60k는 생성 세포에 적용되며, 실측 pseudobulk는 전체 기준이다. 두 조건에 기여한 COVID 환자를 제외한 민감도에서도 평균 r 순위의 핵심 패턴이 유지됐다. 이는 동일 환자에서 생성 대 실측 정확도를 검정한 결과와 구분된다.

| 방법 | 60k raw logFC r | 60k AUROC | 60k 방향 일치 recall | 전체 세포 방향 일치 recall | 단일 조건 환자 60k r |
| --- | --- | --- | --- | --- | --- |
| PBiSC | 0.601 / 0.426 | 0.856 / 0.898 | 57.1% / 16.3% | 57.1% / 49.0% | 0.601 / 0.419 |
| Bulk2SC | 0.133 / 0.043 | 0.650 / 0.603 | 8.0% / 0.5% | 4.1% / 6.1% | 0.133 / 0.032 |
| bulk2scDiff (cal) | 0.244 / 0.122 | 0.675 / 0.636 | 3.8% / 0.4% | 2.3% / 0.5% | 0.244 / 0.109 |
| scSemiProfiler\* | 0.180 / 0.229 | 0.602 / 0.777 | 2.1% / 19.0% | NA | 0.180 / 0.191 |

\* scSemiProfiler의 Sepsis는 Real A 전이 라벨(`six_tr`) 기준 B cell이 12/1 단위(control < 2)로 검정 불가(`NA`)하여 적격 3개 세포군(T, NK, Monocyte) 평균이다. COVID-19는 4개 세포군 모두 적격이다.

Sepsis에서는 샘플, COVID-19에서는 환자×조건을 평가 단위로 사용했다. 광역 DEG에서는 방문·세포군당 ≥20개 세포를 요구했다. 적격 세포가 부족하면 동일 데이터에서도 세포군별 환자 수가 달라진다. Fixed-threshold recall은 방향 및 호출 기준을 통과한 정도를, AUROC는 |logFC| 순위를 평가한다.

## Figure 6 · 희귀 상태의 전이, 발현, DEG

- COVID HSPC의 타 환자 Real 대비 중앙 r은 Real 0.596, PBiSC 0.604, Bulk2SC 0.112였다. Bulk2SC에서 HSPC로 전이된 4,338세포 가운데 4,302개가 ≥0.8 투표를 받았지만, CD34, SPINK2, PRSS57, SOX4 중 2개 이상이 검출된 비율은 1.8%였다. PBiSC는 4,565개 중 90.0%였다. 기준은 COVID 적격 case/control 방문이며, r은 샘플×상태 pseudobulk의 분자 유사도다.
- 동일 범위에서 CD14mono_dex와 T CD4 cycling 라벨은 비교 bulk 모델 양쪽에서 0개다. PBiSC는 74개와 463개로 전이됐고 각각 ≥0.8 투표는 0개였다. CD14mono_dex의 PBiSC 유사도는 r=0.655(18개 적격 프로파일)로 분자 근거가 일부 있으며, 덱사메타손 노출의 인과효과는 이 비교로 확인할 수 없다.
- Sepsis 증식 단핵구는 PBiSC에서도 분자 유사도가 낮았다(r=0.165, Real=0.522; 전 소스 공통 ≥1세포 기준). Sepsis macrophage에서는 Bulk2SC가 PBiSC보다 높은 중앙 유사도를 보였다(0.616 vs 0.576). 희귀 그룹 포착 수는 ≥1 전이 세포의 기준이므로 marker나 환자별 충분한 세포 수를 함께 확인해야 한다.
- 희귀 DEG는 방문당 해당 상태 ≥10개 세포 및 조건당 ≥3개 평가 단위 기준으로, 실측에서 9/27개 상태가 가능했다. 아래는 Sepsis Mono HLA-DRA 예다. COVID CD14mono_IFN 및 pDC에서는 전반적으로 raw logFC r이 낮았다.

| 방법 | Case / control | logFC r | AUROC | 동일 방향 recall |
| --- | --- | --- | --- | --- |
| Real A+B | 18 / 5 | NA | NA | NA |
| PBiSC | 67 / 34 | 0.415 | 0.765 | 47.2% |
| Bulk2SC | 68 / 33 | 0.097 | 0.562 | 0.0% |
| bulk2scDiff (cal) | 68 / 36 | 0.213 | 0.703 | 2.1% |
| scSemiProfiler | 0 / 0 | NA | NA | NA |

## 산출물

- [QC 보고서](QC_Report_Bulk2SC_bulk2scDiff_vs_Real_PBISC_scSemi.md)
- [통합 워크북](../tables/PBISC_FiveWay_Fig5_6_and_QC_Tables_20261207.xlsx)
- [Fig. 5 공통 패널 DEG](../tables/fig5_deg_fidelity_5way.csv)
- [단일 조건 환자 민감도](../tables/fig5_deg_single_condition_donor_sensitivity.csv)
- [희귀 상태 DEG feasibility](../tables/fig6_rare_deg_summary_5way.csv)
- [scSemiProfiler 라벨 민감도](../tables/fig5_deg_scsemi_label_sensitivity.csv)
- [Supp. Fig. 18 환자별 희귀 빈도 검정](../tables/fig6_rare_patient_bootstrap_5way.csv)
- [Fig. 5 DEG 교정 그림](../figures/Fig5_Part4A_DEG_Fidelity_Summary_5way.pdf)
- [Fig. 6 분자 유사도 교정 그림](../figures/Fig6_Part3_Rare_Similarity_and_Markers_5way.pdf)
- [연구팀 발표자료](../presentation/PBiSC_Fig5-6_Comparator_Audit_20261207.pptx)

방법 출처. [Kim et al., Bulk2SC](https://pubmed.ncbi.nlm.nih.gov/43084611/) · [Xiao & Raue, bulk2scDiff](https://doi.org/10.64898/2026.08.20.745960) · [Wang et al., scSemiProfiler](https://doi.org/10.1038/s41467-024-50150-1)
