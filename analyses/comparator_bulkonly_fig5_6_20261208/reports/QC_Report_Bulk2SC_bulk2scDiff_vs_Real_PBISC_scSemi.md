# Bulk2SC 및 bulk2scDiff 원본과 주석 QC

2026-12-07 · [Figure 5–6 교정 보고서](Fig5_6_FiveWay_Comparison_Report.md)

## 파일과 원본 연결

- 원본 폴더의 SHA-256 manifest 15개 항목이 모두 일치했다. H5AD 6개는 int32 CSR counts이며, 코호트별 6,000개 Ensembl ID와 순서가 일치한다. Sepsis 488,000개 / COVID-19 656,000개 세포, 샘플당 4,000개 세포를 확인했다.
- 원본 `obs`와 라벨의 행 번호를 대조해 sample ID, donor ID, group, eligibility, support overlap이 일치함을 확인했다. 저장 count는 양수이며 모든 행에 count가 있었다. 각 코호트의 Bulk2SC / bulk2scDiff cal / measured는 동일 60k 행 번호를 사용했다. Measured 주석은 60k이며 원본 행렬 QC는 전체 세포에 적용했다.
- Sepsis의 성인 분석은 소아 대조군 1개 샘플을 제외하며 주요 case–control 비교는 성인 sepsis 대 성인 건강 대조군이다. COVID-19 K4000 주분석은 support donor의 다른 방문 3건을 제외한다. Endpoint에 따라 회복군 및 추가 임상 방문 제외가 적용된다. QC 전체 행렬 및 60k 임베딩과 endpoint 표의 범위는 각각 표기했다.

## 저장 count의 분포

| 코호트 | 방법 | 셀 수 | 중앙 UMI | 샘플 중앙 UMI CV | Real-A HVG 중 출력 0 |
| --- | --- | --- | --- | --- | --- |
| sepsis | Real | 633,072 | 2,042 | 40.1% | 0 |
| sepsis | scSemiProfiler | 51,000 | 1,901 | 3.26% | 903 |
| sepsis | PBISC | 488,000 | 2,121 | 14.6% | 33 |
| sepsis | Bulk2SC | 488,000 | 1,622 | 14.9% | 94 |
| sepsis | bulk2scDiff_cal | 488,000 | 1,682 | 0.7% | 163 |
| sepsis | bulk2scDiff_measured | 488,000 | 1,696 | 0.4% | 163 |
| covid | Real | 578,835 | 1,338 | 33.2% | 0 |
| covid | scSemiProfiler | 60,000 | 1,439 | 0.14% | 889 |
| covid | PBISC | 656,000 | 1,592 | 12.3% | 71 |
| covid | Bulk2SC | 656,000 | 1,612 | 2.9% | 239 |
| covid | bulk2scDiff_cal | 656,000 | 1,299 | 0.4% | 412 |
| covid | bulk2scDiff_measured | 656,000 | 1,293 | 0.4% | 413 |

실측 세포별 UMI는 PBiSC 6,000개 피처 패널에 매핑된 실측 유전자 카운트를 중복 없이 합산했다. 생성 세포별 UMI는 각 모델의 저장 패널 카운트 합계다. 이 지표는 데이터별 패널 UMI 분포를 비교하는 QC다. [실측 패널 UMI 집계 코드](../../deliverables/manuscript_real_pbisc_scsemi_20261110/code/prepare_full_umi.py)

*샘플 중앙 UMI CV 열의 산출 기준은 행마다 다르다.* K4000 생성 행은 저장 6,000개 유전자와 모델별 전체 생성 대상(Sepsis 122개, COVID-19 164개), scSemiProfiler 행은 실측과 맞춘 저장 패널(아래 절), 실측 행은 기존 QC 패널(Sepsis 108개 샘플·5,967개 유전자, COVID-19 187개 샘플·5,785개 유전자)이다. 2026-12-08 재검수에서 기존 NA였던 Sepsis 실측 CV를 같은 기준으로 산출해 40.1%로 채웠다(5,961개 공통 패널에서도 40.12%). 열 내부의 값을 서로 다른 기준 간 순위로 읽지 않는다.

CV는 샘플별 UMI 중앙값의 표본 표준편차를 평균으로 나눈 값이다. COVID-19 실측 187개 샘플의 중앙값 평균은 1,274.04 UMI, 표준편차는 423.58 UMI이며 CV는 33.247%다. COVID-19 K4000 생성 표는 모델별 164개 생성 대상 샘플을 집계하므로 실측과 생성의 CV는 각 데이터의 평가 범위에서 해석한다.

scSemiProfiler는 원본 H5AD의 저장 패널 카운트를 세포별로 합산한 뒤 `obs/sample`로 묶어 같은 CV를 구했다. COVID-19 102개 샘플의 중앙값 평균은 1,438.57 UMI, 표준편차는 1.97 UMI이며 CV는 0.13672%다. Sepsis 34개 샘플은 평균 1,889.60 UMI, 표준편차 61.52 UMI, CV 3.25572%다. QC Figure 1a와 1d는 각 소스의 **세포별** UMI 분포를 보여준다. QC Figure 1g–h와 QC Figure 3은 동일 샘플 및 동일 유전자 패널로 집계한 **샘플별 중앙 UMI**의 누적 분포를 보여준다. [QC Figure 1](../figures/QC_Fig1_Depth_Sparsity_Outliers.png) · [QC Figure 3](../figures/QC_Fig3_MatchedSample_PanelUMI.png) · [샘플별 집계](../tables/qc_matched_panel_umi_samples.csv) · [CV 집계](../tables/qc_matched_panel_umi_summary.csv)

- **Bulk2SC.** COVID-19 단일 세포에 PRTG 1,298,292 counts가 있었고, 총 UMI는 1,302,444였다. Full primary-scope 평가에서 >50,000 UMI 세포는 Sepsis 4개와 COVID-19 19개였다. 라벨 고정 후 해당 count를 pseudobulk에서 제외했을 때 4개 세포군별 raw logFC r의 최대 절대 변화는 0.015였다. 전체 유전자 평균 그림의 스파이크는 이 민감도와 별개로 극단치 영향을 받는다.
- **bulk2scDiff.** 전달 문서상 ≥3 reference-cell 검출 필터가 적용됐다. COVID-19 cal에서 813/6,000개 유전자 전체가 출력 0이며, Real-A HVG 중 412개와 DEG 검정 유전자 5,610개 중 523개가 출력 0이다(유의 DEG 35개 중에는 0개; Sepsis도 유의 DEG 104개 중 0개). 개별 유전자에서 input filtering과 출력 미검출을 판별하려면 학습 gene mask가 필요하다.
- **scSemiProfiler.** Sepsis 51k, COVID-19 60k 전달본에서 저장 유전자와 nonzero 유전자 수가 다르다. PBiSC와 비교군의 전이 라벨은 Real A의 post-Harmony 30-NN 투표로 부여되며, 높은 투표 지지만으로 희귀 상태의 분자 동일성을 판단하기 어렵다. QC Figure 2c·f의 fine 상태 수는 2026-12-08 재검수에서 약 60k 세포 규모로 맞췄다(PBiSC, Bulk2SC, bulk2scDiff cal은 공개 60k 부분집합). 전체 세포로 세면 N이 커질수록 상태 수가 늘어 bulk2scDiff cal이 Sepsis 44개, COVID-19 39개로 보였으나 60k에서는 42개, 35개다. Sepsis 저장 패널에는 중복 심볼 10개가 있으며 모든 분석이 첫 번째 Ensembl ID를 사용한다. 이 때문에 QC Figure 2b의 공통 패널 출력 0 유전자 수가 Sepsis에서 2–3개 과대 집계되며(PBiSC 186 vs 심볼 합산 184), 다른 수치에는 영향이 없다.

### COVID-19 scSemiProfiler의 공통 export 깊이

scSemiProfiler와 동일한 **102개 샘플 및 저장 유전자 5,745개**를 기준으로 다시 집계한 실측 CV는 **35.09%**였다. 실측 세포 281,844개의 원시 카운트에서 5,745개 유전자를 심볼로 일대일 매핑해 합산했다. 샘플별 중앙값은 545–2,288 UMI, 평균은 1,207.20 UMI, 표본 표준편차는 423.60 UMI였다. Sepsis와 마찬가지로 실측과 생성에 같은 샘플 ID와 같은 유전자 집합을 사용했다. [실측 H5AD](../../bulkonly_lora5_20261006/analysis/original_scRNA/covid_eskd/eskd_covid19_recap.h5ad) · [scSemiProfiler H5AD](../../bulkonly_lora5_20261006/analysis/integration_report_20261012/three_model_20261022/data/covid_scsemi.h5ad) · [동일 패널 집계 코드](../code/matched_panel_umi.py)

기존 PBiSC QC 패널을 같은 102개 샘플에 적용했을 때 실측에 매핑된 유전자는 5,785개였다. 샘플별 중앙값은 547–2,291 UMI, CV는 **35.06%**였다. scSemiProfiler 유전자 패널로 바꾸면서 CV는 0.03%p 증가했다. 전체 실측 187개 샘플의 33.25%는 별도 집계다. [기존 실측 패널 집계 코드](../../deliverables/manuscript_real_pbisc_scsemi_20261110/code/prepare_full_umi.py)

`strict_5pairs` draw0 export는 5개 paired reference 샘플의 27,162개 세포를 합쳐 모델링 유전자 5,927개의 세포별 UMI 합계 중앙값을 구했다. 이 값인 **1,439**를 모든 생성 세포의 기대 UMI 합계로 사용했다. 동일한 생성 세포를 원래 추론 행렬에서 찾아 정규화 발현합을 계산하면 102개 샘플의 중앙값 CV는 11.49%였다. 실행 기록의 깊이 설정과 export 메타데이터를 대조하고, 원래 추론값을 세포별 발현합으로 나눈 뒤 1,439를 곱해 한 타깃의 1,500개 행을 재현했다. 전체 export 142개 샘플의 213,000개 세포에서도 기대 UMI 합계는 수치 오차 범위에서 모두 1,439였다. 60,000개 QC 세포를 패널에 매핑한 뒤 샘플별 기대 UMI 중앙값의 CV는 사실상 0%였다. [원래 추론 행렬과 입력 기록](../../scSemiProfiler%20Generated%20cells/imperial_eskd/strict_5pairs/native_csr.tar) · [export 실행 기록](../../scSemiProfiler%20Generated%20cells/imperial_eskd/strict_5pairs/evaluation_exports.tar)

**Poisson 재현 검증.** `npz_row`로 60,000개 QC 세포를 export 행에 연결하고 저장 코드의 패널 매핑, 유전자 가용성 마스크, Poisson 시드 `20261030`을 적용했다. 재현한 유전자별 카운트는 저장 H5AD와 전부 일치했다. 세포별 UMI는 1,290–1,596이었고, 샘플당 586–589개 세포의 중앙값은 1,434–1,444 UMI였다. 패널 매핑 후 동일한 세포별 기대 합계에서 Poisson 추출을 250회 반복하니 CV 중앙값은 0.139%, 5–95백분위는 0.123–0.156%였다. 관측 CV 0.1367%는 이 범위에 들며, 공통 깊이로 스케일링한 뒤 샘플 중앙값에 남는 Poisson 변동으로 설명된다. [카운트 변환 코드](../../bulkonly_lora5_20261006/analysis/integration_report_20261012/three_model_20261022/code/scsemi_prep.py)

### Sepsis scSemiProfiler의 패널 매핑과 UMI CV

scSemiProfiler와 샘플 ID가 일치하는 성인 **34개 샘플의 실측 CV는 32.58%**였다. 기존 Sepsis QC와 같은 `in_paper_scheme` 기준을 적용해 실측 세포 202,330개를 포함했다. scSemiProfiler 저장 패널의 Ensembl ID 5,961개를 실측 원시 카운트에 매핑해 세포별 UMI를 합산했다. 샘플별 중앙값은 800–4,570 UMI, 평균은 2,126.28 UMI, 표본 표준편차는 692.65 UMI였다. 기존 PBiSC QC 패널에서 실측에 매핑된 5,967개 유전자를 사용하면 같은 34개 샘플의 CV는 32.57%였다. 이 집계의 세포별 카운트 합계는 기존 실측 QC 집계와 일치했다. [실측 H5AD](../../bulkonly_lora5_20261006/analysis/original_scRNA/sepsis_GSE279452_full/sepsis_GSE279452_recap.h5ad) · [scSemiProfiler H5AD](../../bulkonly_lora5_20261006/analysis/integration_report_20261012/three_model_20261022/data/sepsis_scsemi.h5ad) · [동일 패널 집계 코드](../code/matched_panel_umi.py)

Sepsis export는 레퍼런스 세포의 모델링 유전자 UMI 합계 중앙값을 사용해 세포당 기대 UMI를 **1,982**로 고정했다. 최종 QC에 포함된 동일 34개 샘플, 51,000개 세포를 `npz_row`로 연결해 단계별로 비교했다. [Sepsis export 원본](../../bulkonly_lora5_20261006/analysis/integration_report_20261012/scsemi_eval_20261022/stage_sepsis/scsemi.npz)

| 처리 단계 | 샘플별 UMI 중앙값 범위 | CV |
| --- | ---: | ---: |
| Export 기대 UMI | 1,982 | 수치 오차 범위에서 0% |
| QC 패널 매핑 후 기대 UMI | 1,749.09–1,979.10 | 3.214% |
| Poisson 추출 후 저장 카운트 | 1,747–1,979 | 3.256% |

패널 매핑에는 export의 모델링 유전자 5,975개 중 5,961개가 남았다. 빠진 14개 유전자의 발현량을 합산하면 매핑 전후 기대 UMI 차이와 일치했다. 손실은 미토콘드리아 유전자 `MT-CO2`, `MT-CO3`, `MT-CYB`, `MT-ND3`, `MT-ND4L`, `MT-ND1`, `MT-ATP8`, `MT-ND6`에 집중됐다. 세포당 빠진 기대 UMI를 샘플별로 중앙값 집계하면 2.9–232.9 UMI였다. 샘플마다 빠진 양이 달라 패널 매핑에서 CV가 3.214%까지 올라갔다. [패널 매핑 및 카운트 변환 코드](../../bulkonly_lora5_20261006/analysis/integration_report_20261012/three_model_20261022/code/scsemi_prep.py)

**Poisson 재현 검증.** 저장 코드의 유전자 가용성 마스크와 시드 `20261030`을 적용해 51,000개 세포의 저장 H5AD 유전자별 카운트를 모두 재현했다. 매핑 전과 매핑 후의 세포별 기대 UMI 합계에서 각각 Poisson 추출을 250회 반복했다. 매핑 전 CV의 중앙값은 0.074%, 5–95백분위는 0.060–0.090%였다. 매핑 후 CV의 중앙값은 3.273%, 5–95백분위는 3.242–3.299%였다. 저장본에서 Poisson 추출 전후 CV 차이는 0.042%p였다. [저장 H5AD](../../bulkonly_lora5_20261006/analysis/integration_report_20261012/three_model_20261022/data/sepsis_scsemi.h5ad)

![scSemiProfiler의 export, 패널 매핑, Poisson 단계별 CV. COVID-19는 0에 가까운 값에서 0.137%로, Sepsis는 0에 가까운 값에서 3.214%, 3.256%로 변했다.](../figures/QC_Fig9_scSemiProfiler_ExportPanelPoisson.png)

**QC Figure 9.** COVID-19 102개와 Sepsis 34개의 scSemiProfiler 생성 세포를 단계별로 연결해 구한 샘플별 중앙 UMI CV. 각 코호트의 동일 세포를 추적했으며, 앞의 두 단계는 기대 UMI, 마지막 단계는 저장 카운트 기준이다. [PDF](../figures/QC_Fig9_scSemiProfiler_ExportPanelPoisson.pdf)

### 다섯 소스의 공통 검체 및 공통 유전자

현재 전달본에서 Real, scSemiProfiler, PBiSC, Bulk2SC, bulk2scDiff (cal)가 모두 공유하는 검체는 **두 코호트 모두 0개**였다. 따라서 다섯 소스의 동일 검체 기준 CV는 산출할 수 없다. COVID-19는 검증된 362개 채혈 시점 매핑표에서 scSemiProfiler 타깃 102개와 K4000 타깃 164개를 모두 확인했다. 두 집합에 같은 환자 17명이 있었고, 검체 매핑과 환자·조건·첫 양성검사 후 경과일을 대조했을 때 동일한 방문은 0개였다. Sepsis는 실측·scSemiProfiler의 34개와 K4000의 122개 사이에서 샘플 ID와 GEO GSM 액세션 교집합이 모두 0개였다. [COVID-19 검체 매핑표](../../HSPC_CD56brightNK_COVID_analysis_summary_20261116/29_Verified_OfficialR_Deconv_True11_20261120/data/table_s2_sample_1to1_mapping_362.csv) · [K4000 전달 명부](../../comparator_bulkonly_20261206/README.md)

공통 저장 유전자는 **COVID-19 5,745개**, **Sepsis 5,961개**였다. 원본 H5AD에서 각 유전자의 카운트를 합산했으며, 공통 좌표에 있으면서 모델 출력이 전역 0인 유전자도 포함했다. 아래 CV는 각 집합 내부에서 동일 검체로 계산했다. K4000은 Fig. 5–6의 세 생성 전달본 전체이며, 샘플당 4,000개 생성 세포를 사용했다. [공통 패널 집계 코드](../code/common_panel_umi.py) · [검체 교집합](../tables/qc_common_panel_umi_overlap.csv) · [샘플별 집계](../tables/qc_common_panel_umi_samples.csv) · [CV 집계](../tables/qc_common_panel_umi_summary.csv) · [QC Figure 4](../figures/QC_Fig4_SharedGenePanel_SampleUMI.png)

| 검체 집합 | 소스 | COVID-19 CV | Sepsis CV |
| --- | --- | ---: | ---: |
| Real · scSemiProfiler 공통 (102개 / 34개) | Real | 35.09% | 32.58% |
| Real · scSemiProfiler 공통 (102개 / 34개) | scSemiProfiler | 0.14% | 3.26% |
| K4000 세 모델 공통 (164개 / 122개) | PBiSC | 12.30% | 14.71% |
| K4000 세 모델 공통 (164개 / 122개) | Bulk2SC | 2.93% | 15.19% |
| K4000 세 모델 공통 (164개 / 122개) | bulk2scDiff (cal) | 0.41% | 0.92% |

같은 K4000 검체 및 유전자 패널에서 bulk2scDiff (cal)의 샘플 간 UMI CV는 두 코호트 모두 세 모델 중 가장 작았다. Bulk2SC의 CV는 COVID-19에서 PBiSC보다 낮았고, Sepsis에서는 비슷했다. 실측과 K4000의 CV는 서로 다른 검체 집합에서 구했으므로 검체를 맞춘 모델 간 순위로 해석할 수 없다.

K4000 깊이 표(이 절과 아래 Bulk2SC·PBiSC 절)의 164개 / 122개는 primary scope 밖의 소아 대조군 PIC06과 COVID-19 support-overlap 방문 3건(C31_positive_8/13/15)을 포함한다. Primary scope(161개 / 121개)로 다시 계산하면 CV는 PBiSC 12.35% / 14.78%, Bulk2SC 2.95% / 15.25%, bulk2scDiff (cal) 0.41% / 0.92%였고, 재가중·Spearman ρ를 포함한 모든 깊이 지표의 변화는 0.07%p 이하였다.

### bulk2scDiff의 공통 UMI 스케일과 세포별 깊이

calibrated 전달 H5AD의 `uns/count_semantics`에는 디코더 출력의 `expm1`에 **레퍼런스 세포의 UMI 중앙값 / 10,000**을 곱해 유전자별 Poisson 카운트를 뽑았다고 기록돼 있다. 기록된 커밋 `d055f5c`에서 입력은 총량 10,000 기준으로 정규화되고, VAE 디코더에는 전체 발현합을 고정하는 출력 제약이 없다. 이 변환식의 세포별 기대 UMI 합계는 공통 배율과 역변환된 디코더 발현합의 곱이므로 세포마다 달라질 수 있다. 서버 실행 스크립트와 Poisson 추출 전 행렬은 로컬 전달본에서 확인되지 않아 기대값의 행별 재현은 미검증이다. [COVID-19 전달 H5AD](../../comparator_bulkonly_20261206/imperial_eskd/bulk2scdiff_cal_imperial_eskd_fig5ref_K4000.h5ad) · [Sepsis 전달 H5AD](../../comparator_bulkonly_20261206/ye2026_sepsis/bulk2scdiff_cal_ye2026_sepsis_fig5ref_K4000.h5ad) · [입력 정규화 코드](https://github.com/raue-lab/bulk2scDiff/blob/d055f5c08529a99efee93aa44afe060e3f8b819f/guided_diffusion/cell_datasets_loader.py#L219-L232) · [VAE 디코더](https://github.com/raue-lab/bulk2scDiff/blob/d055f5c08529a99efee93aa44afe060e3f8b819f/VAE/VAE_model.py#L84-L98)

| 코호트 | 세포별 UMI 1–99백분위 | 샘플별 UMI 중앙값 범위 | 샘플별 중앙값 CV |
| --- | ---: | ---: | ---: |
| COVID-19 · 164개 샘플, 5,745개 유전자 | 764–1,650 | 1,280–1,310 | 0.41% |
| Sepsis · 122개 샘플, 5,961개 유전자 | 521–2,035 | 1,576–1,647 | 0.92% |

두 코호트 모두 샘플별 중앙값의 범위가 세포별 분포보다 좁았다. Sepsis의 521–2,035는 공통 5,961개 유전자에서 다시 계산한 값이며, 저장 좌표 6,000개 전체에서 구한 값은 764–2,097 UMI였다. [UMI 범위 집계](../tables/qc_bulk2scdiff_panel_umi_spread.csv)

### Bulk2SC의 세포군 조성과 샘플별 깊이 변동

Bulk2SC는 TAPE로 추정한 조성에 따라 세포군별 생성 수를 정하고, GMVAE 디코더의 유전자별 ZINB에서 카운트를 추출한다. 공통 패널에서 샘플별 중앙 UMI의 CV는 COVID-19 **2.93%**, Sepsis **15.19%**였으며, 50,000 UMI 초과 세포를 제외해도 이 정밀도에서 같은 값이었다. 전이 라벨 기준 단핵구 분율의 샘플 간 5–95백분위는 COVID-19 39.7–56.0%, Sepsis 5.8–48.5%였다. [Bulk2SC 생성 코드](https://github.com/wdnlotm/bulk2sc_GMVAE/blob/9b2357ace9609cc5193e618775216922f8f7b1b9/_5_scRNA_generation/GMVAE_generate_by_modelpt.py#L86-L118) · [실행 설정](../../comparator_bulkonly_20261206/README.md)

| 전이 라벨로 집계한 조건 | COVID-19 CV | Sepsis CV |
| --- | ---: | ---: |
| 관측 | 2.93% | 15.19% |
| 세포군별 UMI 분포를 통일하고 샘플별 조성만 사용 | 2.25% | 10.09% |
| 조성을 통일하고 샘플별 세포군 내 UMI 분포 사용 | 1.55% | 12.89% |

첫 재가중은 해당 샘플을 뺀 코호트의 세포군별 UMI 분포에 각 샘플의 전이 라벨 비율을 적용했다. 두 번째는 코호트의 전체 세포군 비율을 각 샘플의 세포군별 UMI 분포에 적용했다. 세포가 없는 세포군에는 해당 샘플을 뺀 코호트 분포를 사용했다. 두 결과는 별도 민감도 분석이다. Sepsis의 높은 CV에는 더 넓은 조성 변화와 전이 라벨 내 깊이 차이가 함께 관찰됐다. 예를 들어 `Res-S195`의 조성만 반영한 예측 중앙값은 1,569 UMI, 관측은 494 UMI였고, T세포 전이 라벨 내 중앙값은 352 UMI로 Sepsis 전체의 해당 라벨 중앙값 1,614 UMI보다 낮았다. 원래 TAPE 비율과 생성 파티션이 포함된 서버 산출물이 있어야 두 기여를 직접 확인할 수 있다. [재가중 집계](../tables/qc_bulk2sc_umi_cv_sensitivity.csv) · [집계 및 그림 코드](../code/comparator_umi_variation.py) · [QC Figure 5](../figures/QC_Fig5_Comparator_UMI_DepthVariation.png)

### PBiSC의 타깃 bulk 발현, 세포군 조성, 레퍼런스 깊이

PBiSC의 샘플별 중앙 UMI CV는 공통 유전자 패널에서 **COVID-19 12.30%, Sepsis 14.71%**였다. 위 K4000 분석과 같은 COVID-19 164개 샘플·5,745개 유전자, Sepsis 122개 샘플·5,961개 유전자에서 샘플당 생성 세포 4,000개의 저장 카운트를 사용했다. 두 원본 H5AD에는 support gate를 통과한 연속 rate를 유전자별로 올림하는 `support-ceiling.v1`이 기록돼 있다. 이전 저장 rate를 재판독하는 로컬 코드에서 ceiling 분기는 유전자별 올림을 적용하며, 세포별 총 UMI를 공통값에 맞추는 단계는 없다. [COVID-19 원본 H5AD](../../20261104%20New%20reference%20dataset/imperial_eskd_newref_ceiling.h5ad) · [Sepsis 원본 H5AD](../../NewLora/ye2026_sepsis_draw1_K4000_ceiling.h5ad) · [보관된 readout 코드](../../readout_ablation_sepsis_20261106/readout_ablation/readouts.py)

#### 타깃 bulk 발현 패턴과 생성 깊이

타깃 bulk의 HTSeq 원시 카운트를 생성 검체에 연결했다. 유전자에 할당된 전체 read 수와 생성 UMI 중앙값의 Spearman ρ는 COVID-19 **0.11**, Sepsis **0.21**이었다. 공통 패널에 할당된 read 수와의 ρ는 각각 0.14, 0.30이었다. 환자 단위 5-fold 교차검증(COVID-19 76명, Sepsis 122명)에서 원시 전체 read 수의 로그를 사용한 선형회귀의 검증 R²는 COVID-19 **−0.03**(범위 −0.06 ~ −0.01), Sepsis **−0.03**(−0.12 ~ 0.00)이었다. 공통 패널의 bulk 발현을 `log1p(CP10K)`로 변환하고 상위 PC 10개로 ridge 회귀를 적합했을 때 검증 R²는 **0.67**(0.65–0.70), **0.66**(0.46–0.69)이었다. 값은 시드를 고정한 환자→폴드 무작위 분할 20회의 중앙값과 범위이며, PCA와 회귀는 각 훈련 폴드에서만 적합했다. 기존 표의 단일 `GroupKFold` 분할(COVID-19 0.67, Sepsis 0.71)은 동률 환자 크기의 불안정 정렬로 폴드가 라이브러리 버전에 따라 달라져 재현되지 않았기 때문에 2026-12-08 재검수에서 교체했다. 이 결과는 정규화된 bulk 발현 패턴과 생성 깊이의 연관성을 보여준다. 생성기의 bulk 깊이 입력을 독립적으로 바꾼 실험이 없어 해당 입력의 인과 효과는 미확인이다. [COVID-19 HTSeq 원본](../../bulkonly_lora5_20261006/analysis/bulk_public/zenodo6497251_imperial_eskd/htseq_counts.csv) · [Sepsis HTSeq 원본](../../bulkonly_lora5_20261006/analysis/bulk_public/GSE279448/GSE279448_RAW.tar) · [환자 단위 교차검증 결과](../tables/qc_pbisc_umi_target_association.csv)

![COVID-19와 Sepsis의 검증 R². 전체 read 수는 두 코호트 모두 −0.03, 정규화 bulk 발현은 각각 0.67과 0.66(분할 20회 중앙값).](../figures/QC_Fig6_PBiSC_BulkFeature_Depth.png)

**QC Figure 6.** 환자 단위 교차검증에서 타깃 bulk의 두 표현으로 생성 세포의 샘플별 중앙 UMI를 예측한 R². 막대는 환자→폴드 분할 20회의 중앙값, 오차 막대는 범위다. [PDF](../figures/QC_Fig6_PBiSC_BulkFeature_Depth.pdf)

#### 세포군 비율 표준화

생성 세포 ID로 연결한 6개 상위 전이 라벨을 사용했다. 샘플별 세포군 비율만 반영한 분석에서는 해당 샘플을 제외한 코호트의 세포군별 UMI 분포에 관측 비율을 적용했다. 비율을 통일한 분석에서는 코호트 전체의 세포군 비율을 각 샘플의 세포군별 UMI 분포에 적용했다. 해당 세포군이 관측되지 않은 조합은 COVID-19 0개, Sepsis 6개였고, 이 경우 해당 샘플을 제외한 코호트 분포를 사용했다. 각 혼합 분포에서 중앙값을 구한 다음 샘플 간 CV를 계산했다. [재현 코드](../code/pbisc_depth_audit.py) · [샘플별 집계](../tables/qc_pbisc_umi_depth_samples.csv) · [코호트별 집계](../tables/qc_pbisc_umi_depth_summary.csv)

![관측 CV는 COVID-19 12.30%, Sepsis 14.71%. 샘플별 조성만 적용하면 2.94%, 3.84%, 조성을 통일하면 13.27%, 15.11%.](../figures/QC_Fig7_PBiSC_Composition_Depth.png)

**QC Figure 7.** 관측 CV와 전이 라벨 기준 두 가지 재가중 조건의 CV. 샘플별 비율만 반영하면 CV는 COVID-19 **2.94%**, Sepsis **3.84%**였다. 세포군 비율을 통일한 뒤에도 CV는 **13.27%, 15.11%**로 유지됐다. 따라서 관측된 샘플 간 깊이 차이는 상위 세포군의 비율 차이만으로는 설명하기 어렵고, 같은 전이 라벨 안에서도 남았다. 두 재가중은 각각의 민감도 분석으로, CV 기여분을 합산할 수 없다. [PDF](../figures/QC_Fig7_PBiSC_Composition_Depth.pdf)

#### 레퍼런스 깊이의 효과

전달 명부에 기재된 코호트별 5개 레퍼런스의 실측 세포를 공통 패널로 집계한 전체 세포 중앙값은 COVID-19 **1,557 UMI**, Sepsis **1,855 UMI**였다. 샘플별 중앙값 범위는 각각 1,375–1,807과 1,654–2,325.5 UMI였다. [레퍼런스 명부](../../comparator_bulkonly_20261206/README.md) · [레퍼런스 깊이 집계](../tables/qc_pbisc_umi_depth_support.csv)

COVID-19 원본 H5AD 네 개에서 동일 타깃 bulk 164개, 공통 유전자 5,745개, 검체당 생성 세포 4,000개를 사용해 CV를 다시 계산했다. 이전 ceiling D0와 최신 ceiling D1의 CV는 전체 164개에서 **23.62%와 12.30%**, 두 실행 모두 분석 적격인 **156개**에서도 **23.63%와 12.30%**였다. 두 ceiling 실행의 기록상 seed, `K_cond=1000`, readout은 같았다. 레퍼런스 입력과 support-overlap 검체는 달랐고, 체크포인트의 일치 여부는 확인할 수 없었다. [Ceiling 실행 기록](../../NewLora/analysis_20261105_floor_newlora_newref/README.md) · [검산 결과](../tables/qc_pbisc_covid_reference_depth_archive.csv)

별도의 레거시 실행 두 건은 체크포인트 SHA-256이 일치했다. 같은 164개에서 CV는 기존 Poisson **19.53%**, 타깃 bulk 원시 카운트를 256배로 입력하고 floor를 적용한 실행 **22.07%**였다. 타깃 bulk 입력 배율과 카운트 readout이 함께 바뀌었다. 두 비교 모두 **레퍼런스 깊이만의 효과를 분리할 수 없다**. 최신 D1의 체크포인트와 실제 sampler, condition-builder, 생성용 레퍼런스 입력을 확보하지 못해 깊이만 바꾼 신규 생성은 수행하지 못했다. [레거시 ×256 실행 설정](../../new_inference_depth256_K4000_floor1e-4_20261021/covid/MODEL_PROVENANCE.json) · [재현 코드](../code/pbisc_reference_depth_archive.py) · [생성 provenance 감사](../../HSPC_CD56brightNK_COVID_analysis_summary_20261116/26_MultiDraw_Replication_20261119/generation_audit/GENERATION_AUDIT_KO.md)

![이전 및 최신 ceiling CV는 전체 164개에서 23.62%와 12.30%, 공통 적격 156개에서 23.63%와 12.30%. 동일 체크포인트의 레거시 Poisson 및 타깃 bulk 256배와 floor 조건은 19.53%와 22.07%.](../figures/QC_Fig8_PBiSC_ReferenceDepth_Archive.png)

**QC Figure 8.** 동일 COVID-19 타깃 bulk를 사용한 보관 실행의 샘플별 중앙 UMI CV. 왼쪽은 ceiling 실행의 공통 적격 검체 민감도다. 오른쪽은 동일한 레거시 체크포인트를 사용한 두 실행이며 타깃 bulk 입력 배율과 readout이 함께 달랐다. [PDF](../figures/QC_Fig8_PBiSC_ReferenceDepth_Archive.pdf) · [그림 코드](../code/plot_depth_audit_followups.py)

## bulk2scDiff 입력 보정 민감도

| 코호트 | 평균 r cal / measured | 평균 AUROC cal / measured | 샘플 조성 L1 중앙값 |
| --- | --- | --- | --- |
| sepsis | 0.244 / -0.004 | 0.675 / 0.583 | 0.250 |
| covid | 0.122 / 0.053 | 0.636 / 0.600 | 0.086 |

보정의 이득은 Sepsis에서 더 컸다. Measured Sepsis의 4개 세포군은 고정 기준 DEG 호출이 모두 0개였다. 보정된 모델도 효과 진폭 압축과 제한된 전이 상태 포착이 남았다. 

## 연결 자료

- [행렬 QC](../tables/qc_matrix_summary_all_sources.csv)
- [극단치 및 유전자 미검출 상세](../tables/qc_outlier_and_zero_gene_details.json)
- [Bulk2SC UMI 극단치 민감도](../tables/audit_bulk2sc_outlier_sensitivity.csv)
- [COVID 희귀 상태 raw marker 점검](../tables/audit_covid_rare_label_support.csv)
- [라벨 전이 QC](../tables/qc_annotation_transfer_summary.csv)
- [Pre-Harmony PCA iLISI](../tables/fig5_pre_pca_ilisi_5way.csv) — k=90 이웃에 질의 세포 자신이 포함되고 perplexity 커널은 제곱 유클리드 거리에 적용된다(기존 Real B·PBiSC 파이프라인과 동일). R `lisi` 방식과 절대값은 다르며(예: Sepsis Bulk2SC 1.238 vs 자기 제외 1.274) 모든 소스에 같은 편향이라 순위에는 영향이 없다.
