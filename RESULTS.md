# 실험 결과 기록

사람 GlyT1 가상 스크리닝의 실험별 결과를 연구 질문 단위로 기록한 문서다. 요약과 저장소 안내는 [README](README.md), 실험별 재실행 명령은 [재현 방법](REPRODUCE.md), 과제 항목별 진행 상황은 [로드맵](ROADMAP.md)에 있다.

일곱 결론의 원자료·도표, 기준선과 반례, 직접 재계산 범위는 [핵심 결론과 반례](README.md#핵심-결론과-반례)에 모았다.

## 연구 결과 요약

첫 후속 실험으로 선택한 **CHEMBL4575765**의 RF 순위는 고정 ADMET 2위, 중앙값 ADMET 1위였다. 같은 모분자를 Chemprop으로 정렬하면 각각 243위와 309위였다. 세 선택성 모델의 GlyT1−GlyT2 예측 차이는 +1.48, +0.68, +0.64다. 분자별 실측은 아직 없다. [최종 후보 비교](experiment/selection_audit/finalist_decisions.csv) · [제출 보고서](report/EPP_GlyT1_가상스크리닝_보고서.pdf)

REINVENT4로 활성 1위와 고정 ADMET 세 후보에서 각각 256회씩 생성했다. 중복 제거 후 통과한 골격은 99개였고, 81개가 ChEMBL 37에 없었다. 이 중 42개는 원래 단일 출발점의 2,048회 생성물 전체에도 없었다. 고정 1위 CHEMBL4931612에서 13개, 고정 2위 CHEMBL4575765에서 29개가 추가됐다. [출발점별 집계](experiment/generative/seed_sensitivity/summary.csv) · [전체 생성 기록](experiment/generative/seed_sensitivity/draws.csv.gz)

탐색 모집단은 **ChEMBL 37의 고유 화합물 ID 2,921,148개 전체**다. 공식 구조 파일에는 2,897,819개 ID의 canonical SMILES가 있다. 구조식이 없는 23,329개도 개별 ID 목록으로 보관해 전체 수와 대조했다. 같은 골격을 공유하는 분자, 입체이성질체, 염 등이 있어 ChEMBL ID 수와 고유 모분자·골격 수는 다르다. [전체 ID 대조 기록](experiment/full_library/source_manifest.json)

사람 GlyT1 측정값이 있는 구조 305개를 골격 단위로 학습 213개·검증 46개·시험 46개로 나눴다. 검증 MAE는 랜덤 포레스트 0.781, Chemprop D-MPNN 0.786이고 시험 MAE는 각각 0.981, 1.063 pIC₅₀였다. 전체 스크리닝은 두 모델을 모두 적용한다. 순위는 사전에 정한 검증 MAE 기준에 따라 랜덤 포레스트 예측값을 쓴다. Chemprop의 예측값과 학습 구조와의 거리는 개별 후보 해석에 함께 쓴다. 두 모델의 검증 MAE 차이(Chemprop − RF)는 +0.0052 pIC₅₀였고, 같은 검증 골격을 짝지어 다시 뽑은 95% 부트스트랩 구간은 −0.068~+0.141이었다. [보고서용 모델 선택·계산 범위 한 장 표](experiment/model_selection_summary/model_selection.pdf) · [골격별 오차 차이 검산](experiment/model_comparison/paired_mae.csv)

두 모델 모두 2,897,798개 ID에 유한한 점수를 냈다. 구조식이 있는 나머지 21개는 구조 해석 또는 표준화 단계에서 실패했다. 점수를 얻은 구조의 고유 Murcko 골격 그룹은 863,127개다. 비고리형 구조는 한 그룹으로 센다. 기측정 구조와 중복을 제외하고 화학적 선별 기준을 적용한 외부 모분자는 2,595,427개(843,630개 골격)였다. 원래 활성·유사도·물성 기준을 통과한 모분자 24,962개에는 골격 11,891개가 있었고, 이 중 11,882개는 학습 화합물 213개에서 관찰되지 않았다.

**골격이 가장 많이 줄어든 선별 조건은 학습 분자와의 유사도였다.** 전수 점수화와 모분자 중복 제거를 마친 뒤, 최근접 학습 분자와의 Tanimoto 유사도 ≥ 0.30을 적용하자 모분자는 2,528,290개에서 51,247개로, 고유 골격은 817,679개에서 24,479개로 줄었다. 이후 물성을 통과한 모분자 24,962개는 모두 Lipinski 위반 1개 이하였다. W13 지침에 따라 골격당 최대 2개를 남기면 15,043개, 최대 3개를 남기면 16,697개이며 두 상한에서 상위 세 후보가 일치했다. 최종 선별에 적용한 최대 3개 조건은 11,891개 골격을 보존했다. [보고서용 한 장 PDF](experiment/scaffold_quota/screening_funnel.pdf) · [단계별 화합물·골격 집계표](experiment/scaffold_quota/screening_funnel.csv) · [모분자별 판정](experiment/scaffold_quota/parent_decisions.csv.gz)

골격별 대표 3개는 CHEMBL1314552, CHEMBL1336897, CHEMBL1317922다. 세 화합물은 서로 다른 골격으로 분류되고 모두 학습 세트에 없던 골격을 갖지만, 이미다졸-설포닐기와 피페리딘 고리를 공유한다. 랜덤 포레스트의 세 예측값 차이는 최대 0.08 pIC₅₀로, 시험 오차에 비해 작다. 전체 2,897,798개 ID에서 두 모델 예측값 간의 피어슨 상관계수는 0.022였다. [분자 간 지문 유사도](experiment/full_library/selection/representative_similarity.csv) · [두 모델의 예측 비교](experiment/full_library/selection/model_coverage.json)

골격 분리 시험에 쓰인 문헌 9편은 모두 학습 세트에도 있었다. 새 문헌에서의 오차를 확인하기 위해 개발 세트의 15편을 한 편씩 제외해 평가했다. 259개 분자에 같은 가중치를 주면 MAE는 학습 중앙값 0.907, RF 0.932, Chemprop 1.009였다. 문헌마다 먼저 MAE를 구해 15편을 같은 비중으로 평균해도 중앙값 0.989, RF 0.996, Chemprop 1.025로 순서는 같았다. 따라서 세 후보는 구조와 물성을 고려해 정한 실험 우선순위로 해석한다. [평가 집단별 성능표](experiment/model_selection_summary/performance.csv) · [학습·시험 문헌 중복](experiment/model_results/split_context.csv)

최초 상위 3개를 원자료로 추적했을 때 ChEMBL의 표적 ID와 실험 설명이 일치하지 않았다. 세 구조가 나온 특허 실험은 사람 GlyT1c 결합을 측정했다. `experiment/full_library/initial_review/`에는 이 중간 결과와 정정 근거가 있다. 전체 ChEMBL에서 GlyT1 관련 실험 설명을 다시 검색해 기존 표적 ID 바깥의 사람 GlyT1 측정 실험 11개를 확인했다. 그 참여 ID와 동일 모구조를 기측정 목록에 반영해 후보를 재선발했다. 모델·활성·유사도·물성 및 순위 기준은 처음 고정한 설정을 사용했다. 종이나 표적을 판정할 수 없는 기록은 검토표에서 구분한다. [원 특허 US9656955B2](https://patents.google.com/patent/US9656955B2/en)

## 과제 지침에 따른 표적·골격 검증

FECH 결핍형 EPP에서 글리신 수송을 억제하는 GlyT1과 헴 합성 효소 FECH의 기능 회복을 비교했다. 환자 유래 세포·무작위 임상시험과 사람 글리신 흡수 실측 자료가 있어 GlyT1을 가상 선별의 표적으로 삼았다. [표적·조절 방향·문헌·PDB 비교](experiment/target_selection/README.md)

전체 ID에서 Lipinski를 평가한 2,897,798개 중 2,507,931개가 위반 1개 이하, 389,867개가 위반 2~4개였다. 구조를 평가할 수 없었던 23,350개도 ID와 사유를 기록했다. [위반 수별 집계](experiment/ro5_audit/counts.csv) · [전체 ID별 네 물성과 판정](experiment/ro5_audit/id_ro5.csv.gz)

활성 점수를 사용하지 않고 전체 Ro5 통과 ID 안에서 골격별 최대 3개를 먼저 남기면 1,160,257개 ID와 736,546개 골격이 보존됐다. 이 목록과 GlyT1 통과 모분자 대표 ID 24,962개의 교집합은 10,016개(8,702개 골격)였다. 이 안에서도 본 분석의 세 후보가 같은 순서로 선발됐다. [선별 순서·상한별 비교](experiment/scaffold_quota/README.md)

최종 세 후보는 각각 다른 Murcko 골격을 가지면서도 18개 중원자의 부분구조를 공유한다. 각 분자의 골격을 직접 추출했을 때 중원자·결합 수는 순서대로 28·31, 23·25, 24·26이었다. 두 그림은 후보를 같은 순서로 배치했다. [각자의 골격을 표시한 그림](experiment/scaffold_quota/scaffold_structures.pdf) · [공통 부분구조를 표시한 그림](experiment/candidate_comparison/comparison.pdf) · [골격 원자·결합 검산](experiment/scaffold_quota/structure_checks.csv)

동일한 ChEMBL 입력 2,048개에서 RF 작업자를 1개에서 2개로 늘리자 3회 중앙 경과시간이 11.46초에서 5.52초로 줄고, 프로세스 트리의 관측 최대 RSS 중앙값은 230.7 MiB에서 421.4 MiB로 늘었다. 각 회차의 성공 2,044개와 실패 4개의 결과는 원래 전수 계산과 일치했다. 이 수치는 실패 사례를 포함한 지정 표본의 실측값이다. [회차별 시간·메모리·실패 수](experiment/parallel_benchmark/runs.csv)

아래 개별 실험에서 언급하는 골격당 1개 규칙은 당시 계산에 사용한 기준이다. W13의 최종 선별은 [골격당 최대 3개 판정표](experiment/scaffold_quota/id_decisions.csv.gz)에서 ID별로 확인할 수 있다.

### ADMET 조건을 적용한 후보 비교

활성 우선 분석에서 선발한 세 후보는 고정 ADMET 기준에서 모두 DILI 예측 점수 0.5 이상이었다. 이미 점수화한 모분자 24,962개를 대상으로 위험 관련 분류 점수 4개와 수용해도 예측을 함께 적용하면 1,571개가 고정 기준을 통과했다. 그 안에서 골격당 최대 3개를 보존한 996개 중 CHEMBL4931612, CHEMBL4575765, CHEMBL3717903이 RF 순위 상위였다. 5개 항목의 모집단 중앙값으로 경계를 바꾸면 1,785개가 통과했고, CHEMBL4575765가 두 조건의 상위 세 후보에 공통으로 들었다. [기준과 판정 근거](experiment/README.md#admet을-선별-조건에-넣으면-어떤-후보가-남는가) · [두 후보군의 원수치](experiment/selection_audit/admet_scenario_candidates.csv)

## 원자료 목록

<details>
<summary>연구 질문별 결과와 원자료 목록 펼치기</summary>

| 확인할 내용 | 파일 |
|---|---|
| 전체 ChEMBL 노트북 | [전수 탐색 재실행과 결과 확인](experiment/full_library/whole_release.ipynb) |
| 데이터 정제와 제외 사유 | [측정 → 화합물 → 골격](experiment/data/curation_flow.csv) · [실험별 판정](experiment/data/assay_audit.csv) · [측정별 판정](experiment/data/measurement_audit.csv) |
| 모델 선택과 계산 범위 | [모델 성능·역할 한 장 표](experiment/model_selection_summary/model_selection.pdf) · [모델별 적용 대상과 실행 기록](experiment/model_selection_summary/execution.csv) · [분할별 예측 원자료](experiment/model_results/predictions.csv) |
| 전수 계산 기록 | [랜덤 포레스트 결과](experiment/full_library/results/score_manifest.json) · [Chemprop 결과](experiment/full_library/chemprop_results/chemprop_manifest.json) · [모델별 계산 범위](experiment/full_library/selection/model_coverage.json) |
| 구조 다양성과 선발 | [전수 스크리닝 퍼널](experiment/full_library/figures/screening_funnel.pdf) · [단계별 화합물·골격 수](experiment/full_library/selection/screening_funnel.csv) · [탈락 사유별 ID 수](experiment/full_library/selection/decision_counts.csv) |
| 개별 화합물 추적 | [전체 ID별 최종 판정](experiment/full_library/selection/id_decisions.csv.gz) · [공식 구조 목록과 점수 행 순서 대조](experiment/full_library/score_id_audit.json) · [원본 SMILES에서 두 모델 예측 재계산](experiment/full_library/selection/replay_audit.json) |
| 기측정 화합물 확인 | [실험 설명 검토](experiment/full_library/assay_review/reviewed_assays.csv) · [추가 제외 집계](experiment/full_library/selection/exclusion_review.json) · [최종 대표의 출처](experiment/full_library/selection/representative_provenance.json) |
| 후보 우선순위 | [최종 세 후보 구조·실험 우선순위 한 장 비교](experiment/candidate_comparison/comparison.pdf) · [분자별 수치](experiment/candidate_comparison/candidates.csv) · [기준을 모두 통과한 구조](experiment/full_library/selection/qualified.csv.gz) |
| 세 자리에서의 구조 다양성 | [기존·다양성 조합 구조 그림](experiment/week1_diversity/comparison.png) · [후보별 점수와 RF 순위](experiment/week1_diversity/comparison.csv) · [점수 허용폭별 결과](experiment/week1_diversity/sensitivity.csv) |
| 새 특허에서의 활성 판별 | [49개 분자별 예측과 원문 한계값](experiment/week2_validation/predictions.csv) · [특허별 적중·오판 수](experiment/week2_validation/metrics.csv) |
| 문헌을 제외했을 때의 순위·분류 성능 | [실험별 순위 지표](experiment/metrics_ranking/ranking_groups.csv) · [별도로 학습한 분류기의 문헌별 성능](experiment/metrics_ranking/classification_document_metrics.csv) · [모델 비교 그림](experiment/metrics_ranking/ranking_classification.png) |
| GlyT1·GlyT2 선택성 | [두 표적 산점도](experiment/glyt2_selectivity/selectivity.png) · [24,962개 전체 점수](experiment/glyt2_selectivity/selectivity_scores.csv.gz) · [최종 세 후보](experiment/glyt2_selectivity/representatives.csv) |
| 알려진 활성 분자의 회수율 | [상위 5% 농축 곡선](experiment/retrospective_enrichment/enrichment.png) · [농축 지표](experiment/retrospective_enrichment/metrics_summary.csv) · [실제 선발 건수](experiment/retrospective_enrichment/metrics_operational.csv) |
| 세 후보의 흡수·분포·대사·배설·독성 예측 | [비토퍼틴과의 비교 그림](experiment/admet_full/profile.png) · [41개 항목의 후보별 값과 백분위](experiment/admet_full/profile_candidates.csv) · [전체 통과 구조의 예측값](experiment/admet_full/predictions.csv.gz) |
| 세 후보의 GlyT1 활성 예측구간 | [후보별 구간](experiment/conformal_uncertainty/candidate_intervals.csv) · [시험 분자의 실제 포함률](experiment/conformal_uncertainty/coverage_summary.csv) · [후보와 구조 유사도별 그림](experiment/conformal_uncertainty/intervals.png) |
| REINVENT4가 추가로 탐색한 구조 | [세 집단의 화학 공간](experiment/generative/chemical_space.png) · [ChEMBL 37 구조·골격과 대조](experiment/generative/novelty_by_stage.csv) · [생성 후보와 기존 후보의 점수](experiment/generative/lead_profiles.csv) |
| 외부 라이브러리가 추가한 골격 | [여섯 라이브러리 비교 그림](experiment/external_libraries/library_comparison.png) · [동일 표본 크기의 기대 골격 수](experiment/external_libraries/rarefaction.csv) · [중복을 제거한 추가 탐색 범위](experiment/external_libraries/added_coverage.csv) |
| GNINA 도킹 검증 | [실험 자세와 재도킹·대조군·후보 비교 그림](experiment/week3_docking/docking_validation.png) · [분자별 1위 자세 점수](experiment/week3_docking/top_poses.csv) |
| 두 실험 구조의 재도킹 | [두 억제제의 자세 재현과 고정 좌표 점검](experiment/docking_validation_followup/validation.png) · [당시 대조군·후보별 실행 판정](experiment/docking_validation_followup/decisions.csv) |
| 8WFJ가 실측 억제력 순서를 구별하는가? | [실측 대조군과 도킹 점수 비교](experiment/docking_8wfj/validation.png) · [도킹 전 고정한 판정 기준](experiment/docking_8wfj/protocol.json) |
| 두 도킹 엔진은 대조군의 강·약 순서에 합의하는가? | [재도킹과 실측 순위 비교](experiment/docking_engine_comparison/comparison.png) · [방법별 적중률과 순위 상관](experiment/docking_engine_comparison/metrics.csv) |
| 두 GlyT1 구조 모두 앙상블 도킹에 사용할 수 있는가? | [9J8D·8WFJ의 실험 자세 재현](experiment/docking_ensemble/comparison.png) · [도킹 1위와 실험에 가장 가까운 자세 비교](experiment/docking_ensemble/structural_summary.csv) |
| SMILES 사전학습과 그래프 attention이 후보 선발을 개선하는가? | [같은 골격 분할의 모델별 오차](experiment/model_comparison/comparison.png) · [기존 대표 세 분자의 모델별 순위](experiment/model_comparison/lead_predictions.csv) · [외부 특허 검증](experiment/model_comparison/patent_metrics.csv) |
| 시험 골격을 바꾸면 모델 선택과 1위 후보가 달라지는가? | [10개 분할의 MAE·AUROC 분포](experiment/repeated_cv/repeated_performance.png) · [분할별 모델 선택](experiment/repeated_cv/primary/decisions.csv) · [세 후보의 순위 변동](experiment/repeated_cv/lead_summary.csv) |
| 후보의 합성 접근성 | [세 후보와 비토퍼틴의 비교 그림](experiment/synthetic_accessibility/accessibility.png) · [조건별 상위 세 골격](experiment/synthetic_accessibility/gate_picks.csv) · [공개 시험 자료 검산](experiment/synthetic_accessibility/benchmark/metrics.csv) |
| 물리화학 기술자로 본 후보 순위 | [LightGBM 성능과 후보 순위 그림](experiment/model_comparison/b6/comparison.png) · [세 후보의 점수와 동점 처리 순위](experiment/model_comparison/b6/lead_ranks.csv) · [별도 특허의 정량 실측 검증](experiment/model_comparison/b6/patent_exact_metrics.csv) |
| 구조·물성·시각화 | [구조 비교](experiment/full_library/figures/structures.png) · [구조 유사도와 예측 활성 분포](experiment/full_library/figures/external_screen.png) · [Caco-2 투과성 예측](experiment/full_library/selection/admet_profile.csv) |

</details>

## 실험 피드백: 왜 이 세 분자를 우선 검증하는가?

**한 분자를 먼저 측정한다면 CHEMBL1314552가 우선이다.** 원래 대표 3개 중 RF와 Chemprop의 예측값이 모두 가장 높고, 최근접 학습 유사도 하한을 0.40으로 올리거나 2차원 지문 유사도 0.50으로 후보를 묶어도 대표로 남는다. 세 후보를 구별하는 RF 점수 차이는 최대 0.08 pIC₅₀여서 실제 억제력의 서열을 정할 만큼 크지 않다. 아래 평가는 원래의 후보표를 기준으로 각 선발 결정에 얼마나 민감한지 확인한 결과다.

![세 후보의 공통 부분구조와 치환기, GlyT1 활성·GlyT2 대비 선택성·약물성 예측을 비교한 표](experiment/candidate_comparison/comparison.png)

**CHEMBL1336897은 첫 후보와 같은 조건에서 비교할 분자다.** 세 후보 중 예측 수용해도가 가장 높고, hERG 차단 점수(0.300)와 CYP3A4 억제 점수(0.407)가 가장 낮다. **CHEMBL1317922는 선택성 예측이 모델에 얼마나 의존하는지 확인할 분자다.** GlyT1과 GlyT2의 예측 pIC₅₀ 차이가 RF에서는 +2.04로 세 후보 중 가장 크고, 단일 표적 Chemprop에서는 +0.62로 가장 작다. 두 표적의 흡수 억제 IC₅₀를 같은 조건에서 측정하면 어느 순서가 관측되는지 알 수 있다. 표의 활성·선택성·약물성 수치는 예측값이다. [인쇄용 한 장 비교표](experiment/candidate_comparison/comparison.pdf) · [구조 및 예측 원자료](experiment/candidate_comparison/candidates.csv)

### 1. 활성 기준 통과와 상위 순위는 다르다

최종 통과 모분자 24,962개의 ID를 Chemprop 예측과 연결해 **이 통과 집단 안에서** Chemprop pIC₅₀의 내림차순 순위를 계산했다. [후보별 순위 검산](experiment/feedback/selection_original_ranks.csv)

| RF 선발 후보 | RF pIC₅₀ | Chemprop pIC₅₀ | 통과 집단 내 Chemprop 순위 |
|---|---:|---:|---:|
| CHEMBL1314552 | 8.23 | 7.44 | 2,000위 |
| CHEMBL1336897 | 8.16 | 7.19 | 8,624위 |
| CHEMBL1317922 | 8.15 | 7.09 | 10,763위 |

세 후보는 두 모델에서 모두 6.5를 넘었다. 다만 두 모델의 검증 평균절대오차(MAE) 차이는 **0.005 pIC₅₀**에 그쳤고, 전체 점수화 ID에서 두 예측값의 피어슨 상관은 **0.022**였다. 검증 오차로 RF를 선발한 결정과 두 모델이 개별 분자에 주는 우선순위에는 이만큼 불확실성이 있다. [사전 검증 규칙](experiment/model_protocol.json) · [전체 모델 비교](experiment/full_library/selection/model_coverage.json)

### 2. 실제로 후보를 좁힌 기준과 그 민감도

[단계별 집계](experiment/full_library/selection/flow.csv)에서 외부 고유 모분자 2,595,427개 중 RF 활성 기준(pIC₅₀ ≥ 6.5)을 통과한 것은 **2,528,376개(97.4%)**다. 비토퍼틴 비유사성·골격 조건까지 적용해도 2,528,290개가 남는다. 반면 최근접 학습 분자와의 유사도 기준을 적용하면 **51,247개**, 물성 기준까지 적용하면 **24,962개**다. 활성 필터가 강한 억제제만 걸러냈다고 보기 어렵고, 97.4%는 실측 활성률이 아니다.

같은 6.5 기준에서 **실측 미달 분자를 미달로 판정한 비율(특이도)**은 RF와 Chemprop 모두 검증 **1/13**, 시험 **15/21**이었다. 실측 활성 분자를 활성으로 판정한 비율(민감도)은 각각 **30/33**, **24/25**였다. 따라서 6.5는 후속 검토의 시작점이며, 여기에 통과했다는 사실만으로 강한 억제제일 가능성을 추정하기는 어렵다. [두 모델의 혼동행렬과 분모](experiment/feedback/selection_threshold_confusion.csv)

아래는 원래 통과 집단에 최소 학습 유사도만 더 엄격하게 적용하고, 원래의 정렬·골격당 한 개 규칙을 유지한 **사후 민감도 분석**이다.

| 최근접 학습 유사도 하한 | 통과 모분자 | 통과 골격 | 대표 후보 3개 |
|---:|---:|---:|---|
| 0.30 (원래 기준) | 24,962 | 11,891 | CHEMBL1314552, CHEMBL1336897, CHEMBL1317922 |
| 0.40 | 779 | 398 | CHEMBL1314552, CHEMBL1317922, CHEMBL1866612 |
| 0.50 | 94 | 26 | CHEMBL2313411, CHEMBL1881335, CHEMBL1550211 |

원래 후보의 최근접 학습 유사도는 0.387~0.473이다. **이 범위를 포함하는 두 구간에 검증 분자는 0개였다.** 시험 분자 중 0.30 이상~0.40 미만인 5개의 MAE는 RF **1.00**, Chemprop **0.90**이었다. 0.40 이상~0.50 미만인 6개는 각각 **1.18**, **1.01**이었다. 유사도 0.50 이상에서도 유사도가 커질수록 오차가 일관되게 줄지는 않았다. 세 후보 점수에 정밀한 오차 범위를 붙이기에는 해당 구간의 독립 측정값이 부족하다. [모든 구간의 표본 수와 MAE](experiment/feedback/selection_similarity_bin_errors.csv) · [유사도 하한별 후보](experiment/feedback/selection_support_thresholds.csv)

### 3. 새 골격과 새 문헌에서의 예측 오차

- **측정값의 분포.** 정확한 IC₅₀ 기록 700건을 실험 조건과 구조로 정제한 결과는 305개 구조·113개 골격이다. 실제 학습 분자 213개 중 **142개가 pIC₅₀ ≥ 6.5**였다. 다른 측정 단위·품질 조건을 통과했지만 부등호 하나 때문에 빠진 기록도 따로 집계했다. 193건 중 46건은 부등호만으로도 활성 기준 이상, 9건은 미달, 138건은 어느 쪽인지 판정할 수 없었다. 한계값을 정확한 IC₅₀로 대입하면 학습값이 왜곡되므로 부등호와 원 측정값을 함께 보관했다. [정제 흐름](experiment/data/curation_flow.csv) · [부등호 측정 193건](experiment/feedback/censored_measurements.csv)
- **원래 시험의 범위.** 분자 ID·표준화 SMILES·골격의 분할 간 중복은 0이었다. 시험 46개 중 15개가 한 골격에 속했고, 시험 문헌 9편과 실험 9개는 모두 학습에도 등장했다. 원래 시험은 새로운 골격에 대한 평가이며, 문헌을 바꾸었을 때의 오차는 아래에서 별도로 측정했다. [분할 중복 검사](experiment/model_results/leakage_checks.csv) · [분할 구성](experiment/model_results/split_context.csv)
- **한 편씩 제외한 문헌 검증.** 원래 학습·검증 자료의 15편, 259개 분자(96개 골격)를 사용했다. 매번 한 편을 평가용으로 떼어 놓고 나머지 문헌 중 일부를 Chemprop 조기 종료용으로 썼다. 중앙값·RF·Chemprop은 같은 학습 분자를 사용했다. 문헌, 실험, 표준화 구조 및 모분자 연결성의 분할 간 중복을 검사했고, 원래 시험 46개는 이 계산에서 제외했다. [문헌별 분자 수·골격 수·오차](experiment/feedback/document_metrics.csv) · [분자별 예측](experiment/feedback/document_predictions.csv)

| 문헌 검증 평균절대오차 (pIC₅₀) | 학습 중앙값 | RF | Chemprop |
|---|---:|---:|---:|
| 분자 259개를 같은 비중으로 평가 | **0.907** | 0.932 | 1.009 |
| 문헌 15편을 같은 비중으로 평가 | **0.989** | 0.996 | 1.025 |

새 문헌에서는 학습 중앙값 하나로 모든 분자를 예측하는 방법의 평균 오차가 가장 작았다. RF의 문헌별 MAE는 0.247~1.876, Chemprop은 0.427~2.196이었다. 오차가 가장 컸던 문헌 CHEMBL5726247의 표본 수는 17개였고, 문헌 3편은 표본이 1~2개에 불과했다. 따라서 외부 후보의 높은 예측값을 실험적 억제력으로 해석할 근거는 약하다. [문헌 검증 방법·집계](experiment/feedback/document_summary.json)

### 4. 최종 세 분자의 구조, 물성 및 실험 근거

**구조를 묶는 방법에 따라 3위가 바뀌었다.** 통과 분자 24,962개를 RF 순서로 훑으며 가장 높은 미배정 분자를 대표로 삼고, 대표와 Morgan 지문 Tanimoto가 정한 값 이상인 미배정 분자를 같은 집단에 넣었다. 기준을 0.40, 0.50, 0.60으로 두면 각각 4,430개, 8,718개, 13,266개 집단이 생겼고 원래 대표 중 각각 1개, 2개, 3개가 유지됐다. 사후 비교의 중심값인 0.50에서는 CHEMBL1336897과 CHEMBL1317922가 유사도 0.524로 한 집단에 들었다. 서로 다른 구조를 우선 시험할 때의 세 번째 비교 후보는 **CHEMBL1808634**다. 새 세 후보의 쌍별 지문 유사도는 0.346~0.471, 원래 세 후보는 0.446~0.524였다. [기준별 집단과 대표](experiment/feedback/selection_clusters.csv) · [후보 간 유사도](experiment/feedback/selection_representative_pairs.csv) · [모든 분자의 소속과 순위](experiment/feedback/selection_rank_and_cluster_memberships.csv.gz)

세 후보가 공유하는 부분은 중원자 18개이고, 여기에 연결된 나머지 중원자는 각각 15개, 8개, 8개다. 구조 그림에서 공통 부분은 청록색, 치환기는 주황색으로 표시했다. 분포 그림에는 후보 2·3을 구별할 수 있도록 실제 좌표를 확대한 패널을 넣었다. [구조 비교 그림](experiment/full_library/figures/structures.png) · [활성 분포와 후보 확대 그림](experiment/full_library/figures/external_screen.png)

| 화합물 | 분자량 (Da) | logP | 극성 표면적 (Å²) | ESOL logS | 사후 Caco-2 예측값 |
|---|---:|---:|---:|---:|---:|
| 비토퍼틴 | 543.46 | 3.94 | 79.81 | **−6.38** | −4.59 |
| CHEMBL1314552 | 485.53 | 2.19 | 78.75 | −4.70 | −4.95 |
| CHEMBL1336897 | 376.48 | 1.79 | 75.51 | −3.72 | −4.82 |
| CHEMBL1317922 | 396.90 | 1.79 | 84.30 | −3.85 | −4.95 |

비토퍼틴은 네 물성 조건 중 **ESOL logS ≥ −5.0** 조건에서만 탈락했다. 이 조건은 계산 용해도를 우선하는 선택이므로 실제 개발 가능한 분자도 제외할 수 있다. 이 표의 Caco-2 값은 선발 직후 네 분자에 적용한 ADMET-AI 투과성 예측이다. 모델의 원래 로그 척도에서 세 후보 모두 비토퍼틴보다 낮았으며, 사람에서의 흡수나 적혈구 전구세포 노출은 별도의 측정이 필요하다. B-1에서는 같은 모델로 통과 후보 전체를 계산했다. [조건별 판정표](experiment/feedback/property_comparison.csv) · [Caco-2 모델과 단위](experiment/full_library/selection/admet_metadata.json) · [전체 후보 분포](experiment/admet_full/profile_summary.csv)

CHEMBL1336897은 세 후보 중 계산 용해도가 가장 높아 같은 계열에서 물성 차이를 비교하는 데 의미가 있다. CHEMBL1317922는 최근접 학습 유사도가 0.473으로 세 후보 중 가장 높아 유사도 하한 0.40에서도 남았다. 2위와 3위를 함께 측정하면 공통 부분에 연결된 치환기 차이를 비교할 수 있다. 지문상 더 먼 비교 후보 CHEMBL1808634도 예측 pIC₅₀가 RF 8.14, Chemprop 7.35였지만, 최근접 학습 유사도는 0.354여서 0.40 기준에서는 탈락한다. [모든 통과 후보의 순위와 군집](experiment/feedback/selection_rank_and_cluster_memberships.csv.gz) · [최근접 학습 유사도](experiment/full_library/selection/qualified.csv.gz)

**질환과의 연결 근거는 기준 약물에서 나온다.** 비토퍼틴은 EPP 전임상 연구에서 적혈구계 PPIX 축적을 줄였고, AURORA 임상시험은 비토퍼틴의 전혈 유리 PPIX 변화를 측정했다. 이 프로젝트 모델의 학습값은 사람 GlyT1의 글리신 흡수 억제 IC₅₀다. 세 후보의 실험 검증에서는 사람 GlyT1 활성과 GlyT2 대비 선택성을 먼저 구별해야 한다. 적혈구 전구세포의 PPIX 감소, 환자의 광과민 통증 및 안전성은 각각 별개 평가 항목이다. [비토퍼틴 전임상 원논문](https://pubmed.ncbi.nlm.nih.gov/40663422/) · [AURORA 임상 원논문](https://pubmed.ncbi.nlm.nih.gov/41390126/)

ChEMBL 37에서는 표적 ID와 실험 설명을 교차 확인해 추가로 확인한 사람 GlyT1 실험 11개의 측정 기록을 제외 기준에 반영했다. 최종 세 후보에 연결된 ChEMBL 기록은 9건이고, 검토한 기록은 다른 표적 또는 분석계에 대한 것이었다. [추가 제외 집계](experiment/full_library/selection/exclusion_review.json) · [후보별 ChEMBL 실험 출처](experiment/full_library/selection/representative_provenance.json)

세 후보의 표준 InChI가 ChEMBL과 PubChem에서 일치하는지 확인하고, 연결된 BioAssay 407행(중복 없는 실험 114개)의 설명·측정 항목과 표적 식별자를 대조했다. 후보별 실험 수는 112개, 112개, 114개였다. 넓게 잡은 검색어에 걸린 실험 5개는 글리신 코돈을 언급한 실험 4개와 적혈구를 숙주로 사용한 기생충 성장 실험 1개였다. 이 범위에서 세 후보의 사람 GlyT1·GlyT2, PPIX, EPP 관련 측정은 확인되지 않았다. 2026년 11월 22일 후보별 식별자·단순 별칭 6개, 6개, 9개로 조회한 ClinicalTrials.gov 등록 연구도 0건이었다. 다른 이름의 특허·미공개 측정은 이 조회의 범위를 벗어난다. [후보별 검색어·조회 주소](experiment/feedback/pubchem_evidence.json) · [검색어 일치 실험의 판독 근거](experiment/feedback/pubchem_assay_flags.csv) · [후보별 PubChem 측정 행](experiment/feedback/pubchem_assay_summaries.csv.gz)

### 5. 예비 실험에서 전수 탐색으로 넓혀 얻은 구조와 계산 비용

예비 실험의 통과 모분자 **38개와 골격 24개 모두** 전수 실험에서도 통과했다. 여기에 새 통과 골격 **11,867개**가 더해져 총 11,891개가 됐다. 예비 대표는 올로파타딘 염산염 기록의 표준화 모분자(CHEMBL1719), GlyT2 기록이 있는 CHEMBL4522455, 피로발레론(CHEMBL201960)이었다. 이들의 대표 골격은 전수 실험 최종 세 후보와 겹치지 않았다. 넓어진 범위는 같은 분자의 점수를 더 많이 계산하는 데 그치지 않고, 실제로 비교할 수 있는 구조 계열을 늘렸다. [두 실험의 모분자·골격 교집합](experiment/feedback/pilot_full_comparison.json)

저장된 점수표의 파일 크기는 예비 RF 표 **93.5 KiB**, 전수 RF·Chemprop 압축 표 합계 **245.6 MiB**였다. 전수 RF 표는 표준화 구조·골격·유사도도 포함한다. 전수 원본 구조 압축 파일 **279.0 MiB**와 최종 판정·후보표는 이 합계에서 제외하고 별도로 집계했다. [파일 종류별 바이트 수](experiment/feedback/pilot_full_comparison.json)

예비 실험을 로컬 입력으로 재실행해 측정한 CPU 시간은 **37.58초**였다(준비 32.61초, RF 예측 1.63초, 선발 3.34초). 전수 실험은 원본 아카이브를 여섯 구간으로 나누고 구간마다 무작위로 한 묶음을 골라, 실제 운영 코드로 **49,152행**을 다시 계산했다. 재계산 점수를 대조하고 측정한 CPU 시간 합은 **393.95초**였다. 각 구간 행 수로 가중해 전체 구조 처리와 RF에 **4.69 CPU시간**, Chemprop에 **1.76 CPU시간**, 합계 **6.45 CPU시간**을 추정했다. 원 실행의 프로세스별 CPU 시간을 기록하지 않아 과거 실측값은 알 수 없다. 이 추정은 점수화와 묶음 저장을 포함하며 다운로드, 모델 로딩, 최종 선발, ADMET은 제외한다. 병렬 작업의 CPU 시간 합과 사용자가 기다리는 경과 시간은 다르다. [묶음별 실측값과 추정 방법](experiment/feedback/cpu_benchmark.json)

## 후속 분석 결과 — 세 분자만 검증할 수 있다면?

**문헌별로 세 분자씩 골랐을 때 Chemprop이 가장 많은 활성을 적중시켰다.** 전수 탐색의 RF 1위 후보 CHEMBL1314552는 활성이 실측된 학습 분자와 구조 일부를 공유한다. 이 두 결과는 실험 우선순위를 해석하는 근거이며, 최종 세 후보 각각의 사람 GlyT1 억제력과 GlyT2 대비 선택성은 직접 측정해야 한다.

### ① 상위 3개 모의 스크리닝

해당 문헌을 학습에서 제외한 모델의 예측을 사용했다. 같은 문헌·같은 실험에 고유 분자가 10개 이상이고 실측 pIC₅₀ ≥ 6.5인 분자와 미달 분자가 모두 있는 경우는 16개 묶음 중 11개였다. 248개 분자 중 165개가 활성 기준을 충족했다. 각 실험에서 RF와 Chemprop은 예측값 상위 3개를, 합의 방식은 두 모델의 평균 순위 상위 3개를 골랐다. 동점은 ChEMBL ID의 숫자 오름차순으로 풀었다. 무작위 기대값은 실험마다 그 실험의 활성 비율에 3을 곱해 합했다. [선발 규칙](experiment/followup/top3_protocol.json) · [실험별 표본 수와 포함 여부](experiment/followup/top3_groups.csv)

| 실험당 3개 선발 방식 | 총 33자리 중 활성 적중 수 | 무작위 기대보다 더 고른 수 | 무작위 기대를 초과한 실험 |
|---|---:|---:|---:|
| 무작위 선발의 기대값 | 21.06 | — | — |
| 랜덤 포레스트 | 22 | +0.94 | 6/11 |
| Chemprop | 25 | +3.94 | 8/11 |
| 두 모델의 평균 순위 | 24 | +2.94 | 6/11 |

무작위로 중복 없이 3개씩 뽑을 때 총 적중 수의 중앙 95% 범위는 **17~25개**였다. Chemprop은 무작위 기대보다 약 4개 더 맞혔고 이 범위의 상단에 있었다. 앞선 문헌 검증에서 절대 활성값의 평균 오차는 Chemprop이 가장 컸지만, 같은 실험에서 먼저 측정할 세 분자를 고르는 기준으로는 가장 많은 활성을 찾았다. 개발 자료로 실시한 사후 평가이므로 전수 선발 모델은 기존 RF를 사용했다. [실험별 적중 수](experiment/followup/top3_results.csv) · [선발된 분자와 실측값](experiment/followup/top3_picks.csv) · [무작위 선발 분포](experiment/followup/top3_summary.json)

![각 실험에서 상위 세 분자의 적중 수와 무작위 기대값의 차이. 오른쪽일수록 무작위 기대보다 많이 적중했다.](experiment/followup/top3_enrichment.png)

### ② 1위 후보의 구조를 학습 분자 및 비토퍼틴과 비교

후보 **CHEMBL1314552**를 학습 분자 213개 전체와 비교했을 때 가장 가까운 분자는 **CHEMBL4532784**였다. Morgan 지문 Tanimoto 유사도는 이 분자와 **0.435**, 비토퍼틴과 **0.286**이었다. 학습 분자에서 측정한 사람 GlyT1 IC₅₀는 **2.35 nM(실측 pIC₅₀ 8.63)**이고, 후보의 **예측 pIC₅₀는 RF 8.23, Chemprop 7.44**다. [계산 지문·실측값·실험 ID](experiment/followup/case_study.json)

그림의 청록색은 후보와 학습 분자가 공유하는 N-메틸이미다졸 설폰아마이드와 트리플루오로메틸페닐 부분이다. 설포닐기에 연결된 고리는 후보에서 피페리딘, 학습 분자에서 피페라진이다. 주황색은 후보와 비토퍼틴이 공유하는 N-아실피페라진이다. 학습 분자가 제공하는 구조적 단서와, 치환기 차이 때문에 실험으로 확인해야 하는 부분을 함께 볼 수 있다.

가까운 학습 분자 CHEMBL4532784에는 사람 GlyT2 IC₅₀ **>75,000 nM** 기록도 있다. 같은 논문이지만 GlyT1은 JAR 세포에서, GlyT2는 HEK293 세포에서 측정했다. 이 사례는 아래의 동일 세포계 선택성 집계에서 제외했고, 이웃 분자의 값을 후보 CHEMBL1314552에 대입하지 않았다. [GlyT2 측정 원자료](https://www.ebi.ac.uk/chembl/api/data/activity/19433940.json) · [원논문](https://doi.org/10.1021/acs.jmedchem.6b00914)

![학습 분자, 1위 후보, 비토퍼틴의 구조와 후보에 대한 유사도. 실측값은 왼쪽에, 후보 예측값은 중앙에 표시했다.](experiment/followup/case_structures.png)

### ③ 사람 GlyT1과 GlyT2를 얼마나 구분하는가?

**최종 후보 3개는 모두 비교 가능한 사람 GlyT1·GlyT2 실측 쌍이 0건이었다.** 이들의 GlyT1 예측 순위로 두 수송체 사이의 선택성을 판단할 수 없다. 비교 근거가 있는 다른 ChEMBL 화합물에 대해서는 같은 문헌에서 두 사람 수송체의 글리신 흡수 억제를 측정한 실험끼리 연결했다. 세포 배경과 측정 방식이 확인된 쌍을 사용하고 입체화학을 보존한 표준화 구조로 같은 화합물인지 확인했다. 선택성 배수는 **GlyT2 농도값 ÷ GlyT1 농도값**이며, 1보다 크면 해당 실험 조건에서 GlyT1 억제에 더 낮은 농도가 필요했다는 뜻이다. [최종 후보별 측정 유무](experiment/followup/glyt2_candidate_status.csv) · [실험 쌍별 포함·제외 근거](experiment/followup/glyt2_pair_audit.csv)

주 분석인 **IC₅₀ 쌍은 고유 구조 74개, 골격 37개**였다. 73개는 한쪽 측정이 한계값이어서 선택성의 하한 또는 상한만 계산할 수 있었다. 양쪽 모두 정확한 수치가 있는 **ALX-1393**은 GlyT1 4,000 nM, GlyT2 100 nM였다. 비율은 0.025로 이 조건에서는 **GlyT2 쪽이 40배** 강했다. 다른 문헌의 ORG-25543은 GlyT1 >100,000 nM, GlyT2 16 nM로 GlyT2 선호가 **6,250배 초과**였다. 두 예를 정확한 배수와 하한이 어떻게 다른지 보여 주는 사례로 사용했다. [전체 화합물별 측정과 부등호](experiment/followup/glyt2_pairs.csv) · [ALX-1393 원 실험](https://doi.org/10.1111/bph.12343) · [ORG-25543 원논문 표 1](https://doi.org/10.1021/jm0011272)

원자료 검토에서 세 가지 차이가 집계에 영향을 주었다.

- ORG-25543 등을 포함한 네 기록의 GlyT1 한계값은 ChEMBL에 >100 nM, 원논문 표에 >100 µM로 기재돼 있었다. 원문 단위를 적용하고 두 값을 결과표에 보관했다. [원논문 표 1](https://doi.org/10.1021/jm0011272)
- ChEMBL에 두 표적이 모두 사람으로 표시된 연구 한 편은 원논문에서 **생쥐 GlyT1과 사람 GlyT2**를 비교한 것으로 확인돼 제외했다. [종을 확인한 원논문 표 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6580377/)
- Santora 등의 논문은 본문 표와 보충 CSV에서 GlyT1 측정값을 각각 IC₅₀와 EC₅₀로 표기했다. 본문 표 기준으로 집계했고, 이 논문을 제외하면 IC₅₀ 쌍은 **44개 구조·25개 골격**이다. 원래 GlyT1 모델용 정제 자료 305개 중 이 논문의 구조는 29개였다. [논문 본문](https://doi.org/10.1021/acs.jmedchem.8b00372) · [보충 CSV](https://doi.org/10.1021/acs.jmedchem.8b00372.s002) · [범위별 집계](experiment/followup/glyt2_pair_summary.json)

보조 분석에서는 두 표적에서 흡수 억제 **EC₅₀**를 같은 방식으로 측정한 **118개 구조·39개 골격**을 확인했다. 두 값을 모두 정량해 비율을 계산한 구조는 39개, 비율의 한쪽 한계만 계산할 수 있는 구조는 74개, 양쪽 한계 기록만 있어 비율의 방향도 정할 수 없는 구조는 5개였다. IC₅₀와 EC₅₀를 합쳐 순위를 매기지 않았다. 공통 구조가 있어 검토한 실험 쌍 32개 가운데 8개가 전체 비교 기준을 통과했다. [실험 쌍별 판정](experiment/followup/glyt2_pair_audit.csv) · [측정별 집계](experiment/followup/glyt2_pair_summary.json)

**GlyT1 억제력이 높은 순서와 GlyT1 선택성이 높은 순서는 서로 달라질 수 있었다.** 같은 CHO 세포계에서 CHEMBL526079는 GlyT1 78 nM, GlyT2 1,100 nM로 약 **14배**였고, CHEMBL497766은 180 nM와 13,000 nM로 약 **72배**였다. 앞의 분자는 GlyT1을 더 낮은 농도에서 억제했고, 뒤의 분자는 두 표적을 더 뚜렷하게 구분했다. 이 실험에서 양쪽 값을 모두 정량한 24개 중 GlyT1 억제력 1위는 CHEMBL496333, 선택 비율 1위는 CHEMBL498384였다. 이 순위는 해당 실험의 기질 농도와 측정 시간에서 해석해야 한다. [같은 계열을 측정한 원논문](https://doi.org/10.1016/j.bmcl.2008.07.086) · [실험별 순위 비교](experiment/followup/glyt2_potency_selectivity.csv)

## 1주차 결과 · 같은 세 자리로 얼마나 다른 구조를 검증할 수 있는가?

**RF 1위 CHEMBL1314552를 고정하고 두 자리를 바꾸면, 세 분자 사이의 평균 지문 유사도가 0.480에서 0.309로 내려간다.** 동시에 통과 분자 24,962개 중 세 후보 중 하나와 유사도 0.50 이상인 분자는 85개에서 25개로 줄었다. 서로 더 먼 세 분자를 고르는 방식은 이 사례에서 통과 집단의 더 드문 구조를 골랐다. [세 쌍의 유사도](experiment/week1_diversity/pairwise.csv) · [전체 통과 집단과의 비교](experiment/week1_diversity/summary.json)

ChEMBL 37 전수 탐색에서 선발 기준을 통과한 **24,962개 전체**에서 시작했다. 주 분석의 허용폭은 결과를 계산하기 전에 RF 1위 대비 **예측 IC₅₀ 2배 이내**로 정했다. 이는 pIC₅₀ 차이 0.301 이내로, 실제 억제력이 동등하다는 의미는 없다. 이 조건을 만족한 **67개 분자·24개 골격**에서 1위를 고정하고, 이미 고른 후보들과의 최대 Tanimoto 유사도가 가장 낮은 분자를 한 자리씩 골랐다. 기존과 같은 무키랄 Morgan 지문(반경 2, 2,048비트)과 골격당 한 자리 규칙을 썼고, 동률은 기존 RF 순위로 풀었다. Chemprop은 선발 후 비교에 사용했다. [선발 규칙](experiment/week1_diversity/protocol.json)

| 세 자리 조합 | 두 번째·세 번째 자리 (기존 RF 순위) | 세 쌍 평균 / 최대 유사도 | 평균 예측 pIC₅₀ (RF / Chemprop) | 24,962개 중 후보와 유사도 ≥ 0.50 |
|---|---|---:|---:|---:|
| 기존 RF 선발 | CHEMBL1336897 (2위) · CHEMBL1317922 (3위) | 0.480 / 0.524 | 8.18 / 7.24 | 85개 (0.34%) |
| 구조 다양성 우선 | CHEMBL3438200 (60위) · CHEMBL2355069 (18위) | 0.309 / 0.319 | 8.09 / 6.95 | 25개 (0.10%) |

![기존 조합과 다양성 조합의 분자 구조, 공통 부분구조, 두 모델의 예측 활성, 최근접 학습 유사도 및 후보 세 쌍의 유사도](experiment/week1_diversity/comparison.png)

**구조가 어디까지 달라졌나?** 전체 통과 분자 중 N-메틸이미다졸 설폰아마이드(중원자 10개)를 가진 분자는 145개였지만, RF 2배 허용폭에 든 **67개는 모두** 이 부분을 갖고 있었다. 새로 뽑힌 두 분자는 기존 세 후보가 공유한 더 긴 18개 중원자 부분구조에서는 벗어났다. 허용폭을 3배로 넓히면 118개 중 14개가 10개 중원자 부분도 갖지 않았고, 대체 후보 두 자리 모두 이 14개에서 나왔다. 세 분자의 최대 유사도는 0.165였다. [부분구조와 집계](experiment/week1_diversity/summary.json) · [허용폭 1.5배·2배·3배 비교](experiment/week1_diversity/sensitivity.csv)

**무엇을 먼저 측정할까?** 두 모델의 지지를 받는 다른 구조를 하나 추가한다면 **CHEMBL2355069**가 우선이다. RF 8.10, Chemprop 7.37로 두 모델 모두 활성 기준 6.5를 넘었고, 허용폭을 1.5배로 줄여도 뽑혔다. **CHEMBL3438200**은 RF 7.95와 Chemprop 6.03으로 기준을 사이에 두고 예측이 갈리며, 최근접 학습 유사도도 0.321이다. 이 후보를 측정할 가치는 두 모델 중 어느 예측이 이 구조에서 실측과 맞는지 확인하는 데 있다. 1.5배 조건에서는 이 자리에 CHEMBL3503751이 뽑혀, 세 후보의 Chemprop 최저점이 7.12로 올라가면서 최대 쌍 유사도는 0.319로 같았다. 이 결과들은 다음 실험의 우선순위를 제시하며, 후보의 실제 GlyT1 억제력은 아직 측정해야 한다. [후보별 점수와 학습 이웃](experiment/week1_diversity/comparison.csv) · [허용폭별 세 후보](experiment/week1_diversity/sensitivity.csv)

## 2주차 결과 · 새 특허에서 활성 미달 분자를 걸러냈는가?

**활성 기준 pIC₅₀ 6.5에서 RF는 49개 전부를 활성으로 분류했다. Chemprop은 기준 미달 3개를 모두 걸러냈고, 활성 46개 중 9개도 미달로 분류했다.** 동일한 구조를 저장된 두 모델로 다시 점수화해 전수 탐색 때의 예측과 대조했다. 최대 차이는 RF 0, Chemprop 0.000000065 pIC₅₀였다. [활성 판정과 분자별 예측](experiment/week2_validation/predictions.csv) · [모델 재계산 검산](experiment/week2_validation/prediction_audit.json)

| 고정한 판별 방법 | 활성 적중 / 활성 전체 (민감도) | 미달 적중 / 미달 전체 (특이도) | 전체 적중 | 균형 정확도 |
|---|---:|---:|---:|---:|
| RF | 46/46 (100%) | 0/3 (0%) | 46/49 (93.9%) | 50.0% |
| Chemprop | 37/46 (80.4%) | 3/3 (100%) | 40/49 (81.6%) | 90.2% |
| 학습 중앙값 7.12로 모두 활성 판정 | 46/46 (100%) | 0/3 (0%) | 46/49 (93.9%) | 50.0% |

**평가 분자는 어떻게 골랐나?** 정량 학습에서 부등호 때문에만 제외된 193개 측정 중, 한계값만으로 IC₅₀가 기준 약 316 nM의 어느 쪽인지 정할 수 있는 기록은 55개였다. 이 중 기존 문헌과 겹친 6개를 제외해 두 특허의 49개 고유 분자가 남았다. 기존 정량 자료 305개와 문헌·실험·분자 ID·입체화학을 무시한 모구조가 겹치지 않았고, 17개 골격도 모두 새로웠다. 두 특허 표 1에서 **사람 GlyT1c를 발현한 CHO 세포의 글리신 흡수 IC₅₀** 열을 대조했다. 원문의 ≤/≥와 ChEMBL의 </> 표기 차이는 이 49개 판정에 영향을 주지 않았다. 한계값은 활성 분류에만 사용했다. [193개 측정의 포함·제외 사유](experiment/week2_validation/cohort_audit.csv) · [분자별 특허 실시예 대조](experiment/week2_validation/source_review.csv) · [특허 US9067871B2 표 1](https://patents.google.com/patent/US9067871B2/en) · [특허 US8653100B2 표 1](https://patents.google.com/patent/US8653100B2/en)

| 미달 분자 (원문 IC₅₀ ≥ 100 µM) | US9067871B2 실시예 | RF 예측 pIC₅₀ | Chemprop 예측 pIC₅₀ | 최근접 학습 분자와의 유사도 |
|---|---:|---:|---:|---:|
| CHEMBL3668263 | 54 | 6.68 | 6.36 | 0.212 |
| CHEMBL3668269 | 60 | 6.88 | 6.42 | 0.210 |
| CHEMBL3668272 | 63 | 6.96 | 6.39 | 0.280 |

미달 3개는 기존 품질 기준까지 통과한 분자 수다. 첫 특허 실시예 81도 원문에서 IC₅₀ ≥ 1,000 µM로 보고됐지만 ChEMBL 품질 경고가 있어 기존 정제 규칙에 따라 제외했다. [특허별 원자료와 제외 내역](experiment/week2_validation/source_review.json)

두 특허는 출원인과 측정법을 공유한다. Chemprop은 US9067871B2의 활성 14개 중 10개, US8653100B2의 활성 32개 중 27개를 맞혔다. 미달 3개는 모두 첫 특허에 있었다. 또 49개 중 실제 선별의 최근접 학습 유사도 하한 0.30을 충족한 5개는 모두 활성이었고 두 모델 모두 맞혔다. 따라서 **실제 후보 선별 조건 안에서 미달 분자를 가려내는 성능은 이번 자료로 계산할 수 없다.** [특허별 분모와 혼동행렬](experiment/week2_validation/metrics.csv) · [학습 유사도 기준별 집계](experiment/week2_validation/summary.json)

![특허별로 그린 분자 49개의 RF·Chemprop 예측값. 점선은 활성 기준 6.5이며, 마름모는 원문 한계값으로 미달이 확인된 분자다.](experiment/week2_validation/validation.png)

## 3주차 결과 · 도킹으로 어느 후보를 먼저 검증할지 구별할 수 있는가?

**이번 도킹은 1주차 후보의 우선순위를 바꿀 근거를 주지 못했다.** 기준 억제제 iclepertin에서 GNINA 1위 자세의 RMSD는 **3.78 Å**, 실험 자세와 가장 가까운 4위도 **3.21 Å**였다. 반환된 다섯 자세 모두 사전 기준인 2 Å를 넘었다. RMSD는 34개 중원자의 대칭을 반영해 계산했고, 비교 중 리간드를 회전·이동시켜 맞추지 않았다. [실험 자세](experiment/week3_docking/structure/iclepertin_native.sdf) · [재도킹한 다섯 자세](experiment/week3_docking/poses/iclepertin.sdf)

대조군에서도 강활성 분자의 점수가 더 높았던 비교는 **9쌍 중 6쌍**이었다. 동점은 없었고 AUROC는 **0.667**로 사전 기준 **0.75**에 미달했다. 구조 유사도로 짝지은 3쌍에 한정하면 실험 순서를 맞힌 것은 1쌍이었다. 특히 실측 53 nM인 CHEMBL404856의 CNNaffinity가 6.807로, 약 18배 약한 CHEMBL399144(965 nM)의 6.847보다 낮았다. 한 실험의 6개 분자가 만든 9쌍이므로 결과는 이 화학 계열에서 해석한다. [아홉 쌍의 점수와 판정](experiment/week3_docking/control_pairs.csv)

![왼쪽은 같은 수용체 좌표계에서 겹친 iclepertin의 실험 자세와 GNINA 1위 자세다. 가운데는 강활성·약활성 대조군의 실측값과 도킹 점수이며, 오른쪽은 1주차 후보 5개의 도킹 점수다.](experiment/week3_docking/docking_validation.png)

| 1주차 실험 후보 | 조합 내 자리 | 1위 자세 CNNscore | 해당 자세 CNNaffinity |
|---|---|---:|---:|
| CHEMBL1314552 | 두 조합 공통 1번 | 0.320 | 6.613 |
| CHEMBL1336897 | 기존 2번 | 0.538 | 6.347 |
| CHEMBL1317922 | 기존 3번 | 0.486 | 5.510 |
| CHEMBL3438200 | 다양성 2번 | 0.514 | 5.555 |
| CHEMBL2355069 | 다양성 3번 | 0.429 | 6.245 |

두 조합의 공통 후보 CHEMBL1314552는 다섯 분자에서 CNNaffinity가 가장 높았다. 두 검증 기준이 모두 미달했으므로 이 점수를 우선 측정의 추가 근거로 세지 않았다. CHEMBL1314552와 다양성 후보 CHEMBL2355069를 먼저 검토하는 근거는 1주차의 두 모델 예측과 구조 비교에서 나온다. [후보별 2차원 모델·도킹 결과](experiment/week3_docking/top_poses.csv) · [전체 55개 자세 점수](experiment/week3_docking/pose_scores.csv)

사람 GlyT1과 억제제 iclepertin이 결합한 3.0 Å 극저온 전자현미경 구조 9J8D를 사용했다. 리간드를 제거한 단백질에 나트륨 이온 2개와 염화 이온 1개를 유지하고, 모든 분자를 동일한 24 Å 정육면체 안에서 도킹했다. 재도킹 시작 자세는 iclepertin의 입체 SMILES에서 새로 생성했다. [실험 구조와 결합 부위](https://www.rcsb.org/structure/9J8D) · [수용체·리간드 준비 기록](experiment/week3_docking/structure/manifest.json)

후보 결과를 보기 전에 두 기준을 정했다. ① GNINA가 1위로 반환한 iclepertin 자세에서 대칭을 고려한 중원자 RMSD가 **2 Å 이하**여야 한다. 단백질의 좌표계를 고정해 실험 자세와 비교했다. ② 같은 사람 GlyT1 흡수 실험에서 강활성 3개와 약활성 3개를 비교한 9쌍의 **AUROC가 0.75 이상**이어야 한다. 각 분자의 1위 자세는 GNINA의 `CNNscore`로 정하고, 분자 간 순위는 해당 자세의 `CNNaffinity`로 비교했다. 두 기준을 모두 충족할 때만 도킹을 후보 우선순위의 추가 근거로 사용하도록 정했다. [사전 판정 기준](experiment/week3_docking/protocol.json) · [GNINA 공식 릴리스](https://github.com/gnina/gnina/releases/tag/v1.1)

대조군은 사람 BE(2)-C 세포의 같은 글리신 흡수 실험에서 골랐다. 기존 2차원 모델 자료 중 검증 세트 5개와 시험 세트 1개로, 파라미터를 학습한 213개와 겹치지 않는다. 검증 세트는 앞서 Chemprop의 조기 종료와 모델 선택에 사용됐다. 실측 IC₅₀는 강활성군 28~56 nM, 약활성군 674~965 nM였다. 예를 들어 CHEMBL404856과 CHEMBL399144는 분자량이 같고 페닐 고리의 염소 위치가 다르며, 실측값은 각각 53 nM와 965 nM였다. 흡수 억제와 iclepertin 포켓에서의 계산 결합 점수는 서로 다른 지표다. [대조군 원논문](https://doi.org/10.1016/j.bmcl.2007.06.074) · [분자별 측정·선정 근거](experiment/week3_docking/panels/panel.csv)

이 PC에서는 GNINA v1.1 공식 Linux 실행 파일을 CPU로 구동했다. 기본 CNN 세 모델은 첫 실행의 메모리를 초과했고, 메모리를 보강한 뒤에도 실험 자세 하나를 점검하는 데 초기화를 포함해 352초가 걸렸다. 재도킹·대조군·후보의 결과를 확인하기 전에 실행 비용에 맞춰 12개 모두에 단일 CNN `crossdock_default2018`, `--num_mc_saved 5`, 탐색 강도 4와 공통 시드를 적용했다. 실험 자세를 직접 입력했던 시간 측정용 점수는 검증 결과에서 제외했다. [실행 설정과 변경 사유](experiment/week3_docking/protocol.json)

최종 조건의 병렬 계산은 첫 분자 시작부터 마지막 분자 종료까지 **45분 24초**가 걸렸다. 분자별 경과 시간의 중앙값은 20분 59초였다. 12개 분자에서 3~5개씩 총 55개 자세가 저장됐고, 최종 자세의 중원자가 지정한 탐색 상자를 0.01 Å 넘게 벗어난 사례는 없었다. [분자별 소요 시간](experiment/week3_docking/runtime.csv) · [실행 환경 점검 기록](experiment/week3_docking/feasibility/decision.json) · [검증 결과 집계](experiment/week3_docking/summary.json)

계산은 한 가지 단백질 형태와 각 분자의 한 가지 입력 구조를 사용했다. 대조군은 중성형 SMILES에서 준비했고 pH에 따른 이온화 상태를 따로 비교하지 않았다. 다양성 후보 CHEMBL3438200과 CHEMBL2355069는 원자료에 지정되지 않은 입체중심이 하나씩 있어, 저장된 특정 입체배치의 점수로 해석해야 한다. 또한 Open Babel은 방향족 결합차수 할당 경고를 남겼고, 로그에는 영향을 받은 결합이 특정되지 않았다. [분자별 입체화학 기록](experiment/week3_docking/panels/panel.csv) · [재도킹 원본 로그](experiment/week3_docking/logs/iclepertin.log)

## 도킹 검증 보강 · 어느 단계까지 새 도킹이 필요한가?

**이 단계에서 새로 도킹한 분자는 실험 구조가 있는 억제제 2개였다.** ALX-5407은 1위 자세가 실험 구조에서 **1.520 Å** 떨어져 기준을 통과했다. Iclepertin은 탐색 강도를 높여도 1위가 **3.767 Å**여서 기준을 넘었다. 두 구조를 모두 통과해야 다음 단계로 넘어가도록 정했으므로, 당시에는 준비한 활성 대조군 4개와 신약 후보 3개의 추가 도킹을 보류했다. 이후 F-1에서 8WFJ만을 대상으로 대조군의 활성 순서를 별도로 평가했다. [두 구조의 판정표](experiment/docking_validation_followup/structural_summary.csv) · [당시 실행·보류한 분자 목록](experiment/docking_validation_followup/decisions.csv)

| 실험 구조와 억제제 | 반환 자세 수 | 1위 자세 RMSD | 가장 가까운 자세 RMSD (순위) | 2 Å 이내 자세 수 |
|---|---:|---:|---:|---:|
| 9J8D · iclepertin | 10 | 3.767 Å | 2.006 Å (2위) | 0 |
| 8WFJ · ALX-5407 | 10 | 1.520 Å | 1.333 Å (2위) | 3 |

Iclepertin에서 가장 가까운 자세는 3주차의 **3.215 Å에서 2.006 Å**로 개선됐지만, 1위 자세는 **3.776 Å에서 3.767 Å**로 거의 달라지지 않았다. 판정에는 원래 계산값 2.006233 Å를 사용했다. ALX-5407의 성공은 이 억제제가 결합한 구조에서 확인한 결과다. 다른 화학 계열의 점수 순위에 그대로 적용할 수 있는지는 별도 문제다. [20개 자세의 점수·RMSD](experiment/docking_validation_followup/pose_validation.csv)

![두 실험 구조에서 CNN이 정한 자세 순위와 실제 RMSD를 비교하고, iclepertin 실험 자세를 기존 다섯 자세와 함께 고정 좌표로 채점한 결과](experiment/docking_validation_followup/validation.png)

**선발 순서.** 실험으로 결합 자세가 알려진 억제제 두 개에서 모두 1위 자세 RMSD가 2 Å 이내일 때만 활성 대조군으로 넘어가도록 정했다. 첫 번째는 기존에 실패한 iclepertin(9J8D), 두 번째는 이 과제에서 처음 도킹하는 ALX-5407(8WFJ)이다. 두 구조는 서로 다른 화합물이 결합한 사람 GlyT1의 안쪽 열린 형태다. 8WFJ는 다른 구조에서 방법이 통하는지 보는 검사이며, 두 원논문에는 공통 연구자가 있다. [9J8D 실험 구조](https://www.rcsb.org/structure/9J8D) · [8WFJ 실험 구조](https://www.rcsb.org/structure/8WFJ) · [사전에 정한 판정 규칙](experiment/docking_validation_followup/protocol.json)

각 실험 구조에서 리간드가 관측된 위치에 24 Å 정육면체를 두고, 리간드의 시작 자세는 SMILES로 새로 생성했다. 3주차와 같은 CNN과 시드를 쓰면서 탐색 강도는 4에서 8로, 탐색 중 보관하는 국소 최솟값 수는 5에서 12로, 출력 자세 한도는 5에서 10으로 늘렸다. ALX-5407은 아민에 양전하, 카복실기에 음전하를 둔 순전하 0의 형태로 모델링했다. 이 전하 상태는 가정이며 RMSD는 실제 관측된 29개 중원자로 계산한다. [8WFJ 원자 대응·입체화학·전하 처리](experiment/docking_validation_followup/second_structure/manifest.json)

**실험 자세를 직접 주면 CNN이 고를 수 있었나?** 9J8D의 실험 자세와 3주차 예측 자세 5개의 좌표를 고정해 같은 CNN으로 채점했다. 실험 자세의 `CNNscore`는 **0.467**로 6개 중 **3위**였다. 기존 예측 1위(0.603)와 2위(0.501)가 더 높은 점수를 받았다. 실험 자세의 `CNNaffinity`는 7.186으로 1위였다. 두 점수는 용도가 다르므로 자세 재현은 미리 정한 `CNNscore` 순위로 판정했다. 이 비교에서 34개 중원자의 좌표 변화는 여섯 자세 모두 0 Å였다. [좌표 고정 점검의 실제 출력](experiment/docking_validation_followup/diagnostics/engine_fixed_scores.csv)

활성 대조군은 기존 3주차 대조군과 다른 논문의 한 사람 JAR 세포 실험에서 골랐다. 강활성 2개(15.1·22.7 nM)와 약활성 2개(2,445·661 nM)를 구조가 가까운 두 쌍으로 짝지었다. 네 강·약 교차 비교에서 AUROC 0.75 이상이고 두 쌍 모두 강활성 쪽 점수가 높을 때만 후보 3개를 계산하도록 정했다. 대상은 공통 1위 CHEMBL1314552, 두 2차원 모델이 모두 지지한 CHEMBL2355069, 두 모델의 판정이 갈린 CHEMBL3438200이다. [대조군 측정값과 선정 근거](experiment/docking_validation_followup/controls/panel.csv) · [대조군 원논문](https://pubmed.ncbi.nlm.nih.gov/23380375/)

## A-1 · 새 문헌에서 GlyT1 활성 분자를 먼저 고를 수 있는가?

Chemprop 회귀 점수로 실험마다 세 분자씩 골랐을 때 33자리 중 25개가 활성 기준(pIC₅₀ ≥ 6.5)을 충족했다. 무작위 기대값 21.06개에 대한 농축계수(EF@3)는 **1.187배**였다. 문헌을 단위로 10,000회 재표집한 95% 구간은 **0.996~1.442배**로, 새 문헌에서도 무작위보다 더 고를 수 있을지는 여전히 불확실하다. 실측 활성과 예측값의 순서가 얼마나 일치하는지 본 Spearman 상관도 낮았다. [순위 집계와 구간](experiment/metrics_ranking/ranking_summary.csv)

| 회귀 점수로 같은 실험 안에서 선발 | 무작위 순서의 기대값 | 랜덤 포레스트 | Chemprop |
|---|---:|---:|---:|
| 실측 pIC₅₀와의 Spearman ρ | 0.000 | 0.033 | 0.116 |
| 세 자리당 활성 농축계수 EF@3 | 1.000 | 1.021 | 1.187 |
| 맨 앞 순위에 더 큰 가중치를 준 BEDROC(α=20) | 0.637 | 0.559 | 0.646 |

개발 자료 259개(15개 문헌, 16개 실험)에서 문헌 하나씩을 통째로 제외해 얻은 예측을 사용했다. 주 평가에는 분자가 10개 이상인 11개 실험이 들어갔고, 모두 활성과 미달이 섞여 있었다(248개 중 활성 165개). 각 실험이 서로 다른 문헌에서 와서 문헌별·실험별 평균 순위 상관은 같았다. 표의 ρ=0은 무작위 순서의 기대값이다. 한 문헌 안에서 일정한 학습 중앙값은 ρ를 계산할 수 없다. 이번 계산은 점수가 같은 분자들이 가질 수 있는 순서를 평균했다. 그래서 RF는 적중 기댓값 21.5개이고, 앞선 분석에서 동점을 ChEMBL ID로 풀었을 때는 22개였다. [실험별 원자료](experiment/metrics_ranking/ranking_groups.csv) · [순위 계산 규칙](experiment/metrics_ranking/ranking_protocol.json) · [BEDROC 원논문](https://doi.org/10.1021/ci600426e)

같은 문헌 분할에서 **활성 전용 분류기**도 별도로 학습했다. RF는 지문으로, Chemprop은 분자 그래프로 활성 확률을 예측했다. 학습·조기 종료·평가 간에 문헌과 동일 모구조가 겹치지 않도록 분리했다. 표는 두 등급이 모두 있는 11개 문헌에서 각각 지표를 계산한 뒤 같은 가중치로 평균한 값이다. 기준 모델은 각 학습 묶음의 활성 비율을 그 문헌의 모든 분자에 똑같이 예측한다. [분자별 예측 확률](experiment/metrics_ranking/classification_predictions.csv) · [문헌별 분할](experiment/metrics_ranking/classification_folds.csv)

| 활성 분류 성능 | 학습 활성 비율 기준 | 랜덤 포레스트 | Chemprop |
|---|---:|---:|---:|
| AUROC | 0.500 | 0.601 | 0.511 |
| 평균 정밀도(AP, AUPRC) | 0.638 | 0.716 | 0.669 |
| 균형 정확도(활성 확률 ≥ 0.5) | 0.500 | 0.504 | 0.480 |

RF의 평균 정밀도는 상수 기준보다 0.078 높았다(문헌 재표집 95% 구간 +0.017~+0.142). 각 문헌에서 무작위로 순서를 매기는 경우의 평균 정밀도 기대값은 0.689였다. RF의 AUROC 개선 폭은 +0.101이지만 구간은 −0.042~+0.236이었고, 활성 여부를 판정한 균형 정확도는 0.504였다. **후속 실험에서는 기존 RF 선발 순위를 사용한다.** 이번 결과는 문헌 안에서의 선발 성능을 보여준다. ChEMBL 배경에서의 활성 회수 결과는 아래 C-1에 기록했다. [분류 성능표](experiment/metrics_ranking/classification_metrics.csv) · [기준 대비 차이의 구간](experiment/metrics_ranking/classification_intervals.csv) · [무작위 순서의 기대값](experiment/metrics_ranking/classification_summary.json) · [평균 정밀도 계산 정의](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.average_precision_score.html)

![문헌을 제외해 얻은 RF와 Chemprop 예측의 실험 내 순위 성능 세 지표와 별도 활성 분류기 성능 세 지표](experiment/metrics_ranking/ranking_classification.png)

## D-0 · 세 후보가 GlyT2보다 GlyT1을 더 강하게 억제할까?

두 표적의 점수 차이 Δ는 pIC₅₀(GlyT1) − pIC₅₀(GlyT2)다. 예를 들어 Δ가 +1이면 GlyT1에서의 예측 IC₅₀가 GlyT2보다 10배 낮다. A-1까지 사용한 GlyT1 모델과 새 GlyT2 모델로 기존 선발 기준을 통과한 24,962개의 두 표적 점수를 비교했다. 그림 A는 후보 예측, B는 같은 세포계에서 두 표적을 비교한 실측값과 한계, C는 최종 세 후보의 모델별 Δ다. [두 표적 점수표](experiment/glyt2_selectivity/selectivity_scores.csv.gz)

**최종 세 후보 모두 세 가지 계산에서 GlyT1 쪽으로 기울었지만 선택성 순서는 모델에 따라 바뀌었다.** RF에서는 CHEMBL1317922의 Δ가 가장 컸고, 단일·다중작업 Chemprop에서는 CHEMBL1314552가 가장 컸다. 다중작업 모델에서 세 후보의 차이는 최대 0.008 pIC₅₀였다. 세 후보와 가장 가까운 GlyT2 학습 구조의 지문 유사도도 0.260~0.312에 머물렀다. 세 후보의 기존 실험 우선순위를 유지하며, 어느 후보가 더 선택적인지는 같은 세포계의 두 표적 IC₅₀ 측정으로 판별한다. [후보별 원점수와 학습 이웃](experiment/glyt2_selectivity/representatives.csv)

| 후보 | GlyT1 RF pIC₅₀ | GlyT2 RF pIC₅₀ | RF Δ | 단일작업 Chemprop Δ | 다중작업 Chemprop Δ |
|---|---:|---:|---:|---:|---:|
| CHEMBL1314552 | 8.225 | 6.375 | +1.850 | +0.969 | +0.442 |
| CHEMBL1336897 | 8.157 | 6.156 | +2.001 | +0.727 | +0.441 |
| CHEMBL1317922 | 8.146 | 6.109 | +2.037 | +0.622 | +0.434 |

통과 후보 전체에서도 **20,473/24,962개(82.0%)**가 세 가지 모델에서 모두 Δ>0이었다. RF와 다중작업 Chemprop의 전체 선택성 순위 상관은 0.046이었다. 이 집단은 이미 GlyT1 예측 활성과 물성 등으로 선별됐으므로, 세 후보가 모두 양수라는 사실만으로 특별히 선택성이 높다고 판정하기 어렵다. [전체 예측 방향과 모델 간 순위 상관](experiment/glyt2_selectivity/summary.json)

**GlyT2 학습 자료.** ChEMBL 37의 사람 GlyT2(CHEMBL3060) 표적 IC₅₀ 기록 437건 중 등호로 보고된 값은 153건이었다. 종과 글리신 흡수 억제 여부, 단위, 출처와 중복을 점검한 뒤 서로 다른 실험에서 측정한 ALX-1393의 100 nM와 26 nM를 별도 기록으로 보관했다. 최종 주 분석에는 **56개 구조·28개 골격·5개 문헌**을 사용했다. 부등호, 전류 변화, 결합 치환과 EC₅₀는 정확한 흡수 IC₅₀ 회귀 라벨에서 제외했다. [정제 집계](experiment/glyt2_selectivity/curation_summary.json) · [측정별 판정](experiment/glyt2_selectivity/curat_measurements.csv) · [모델용 56개 구조](experiment/glyt2_selectivity/curated.csv)

**GlyT2 모델 성능.** 기존 GlyT1과 같은 골격 분할과 모델 설정으로 40개를 학습하고 8개로 모델을 선택한 뒤 남겨둔 8개로 평가했다. 검증 MAE는 RF 0.460, Chemprop 1.040이어서 산점도의 GlyT2 축에 RF를 사용했다. 시험에서는 RF 0.835, Chemprop 0.833, 학습 중앙값 0.802 pIC₅₀였다. 시험 구조의 골격 4개는 모두 처음이지만 문헌 3편은 학습에도 등장했다. 별도로 개발 자료 48개에서 문헌을 한 편씩 제외한 평균 오차는 분자 기준 RF 0.634, Chemprop 0.721, 중앙값 0.715였다. [골격 분할 성능](experiment/glyt2_selectivity/single_metrics.csv) · [문헌 분리 검증](experiment/glyt2_selectivity/single_document_summary.json)

**실측 선택성 검증.** 비교용 IC₅₀ 74쌍은 각각 적어도 한쪽 모델의 개발 문헌 또는 모구조와 겹쳤다. 그래서 비교 문헌 하나와 그 문헌에 기록된 모구조를 두 표적의 학습 자료에서 함께 제외하고 RF를 다시 학습했다. GlyT1을 더 강하게 억제한 구조 **69/69개**의 방향을 맞혔지만 GlyT2를 더 강하게 억제한 구조는 **0/5개**였다. 두 학습 중앙값으로만 방향을 예측해도 같은 결과였다. 한쪽 한계로 알려진 선택비의 크기까지 만족한 예측은 **1/73개**였다. 양쪽 값이 확정된 ALX-1393의 실측값은 GlyT1 4,000 nM와 GlyT2 100 nM로 Δ가 **−1.602**였는데, 문헌을 제외한 RF는 **+0.765**를 예측했다. [문헌별 재학습 결과](experiment/glyt2_selectivity/pair_document_evaluation.csv) · [74쌍의 실측값·한계와 예측](experiment/glyt2_selectivity/pair_checks.csv) · [ALX-1393 원논문 그림 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3949653/)

**다중작업 모델.** Chemprop 한 모델이 두 표적을 함께 예측하도록 학습했다. GlyT1 라벨 213개와 GlyT2 라벨 40개를 사용했고, 두 라벨이 모두 있는 학습 구조는 0개였다. 같은 GlyT2 시험 8개에서 MAE는 단일작업 Chemprop의 0.833에서 다중작업의 **0.793**으로 줄었다(8개 중 5개 개선). 검증 MAE는 1.040에서 0.586으로 줄었다. 시험 골격은 4개이고 실제 선택비로 학습한 쌍이 없어, 이 수치는 GlyT2 예측 오차의 변화로 해석한다. [동일 분할에서의 비교](experiment/glyt2_selectivity/multitask_comparison.csv) · [다중작업 학습 구성](experiment/glyt2_selectivity/multitask_summary.json)

측정법 확인이 간접적인 한 논문의 38개 구조는 민감도 분석에만 사용했다. 이 구조를 추가한 RF의 원래 시험 8개 MAE는 0.835에서 0.681로 낮아졌고, 세 후보의 GlyT2 예측은 각각 −0.334, +0.006, −0.176 pIC₅₀만큼 달라졌다. 주 분석에서 이 문헌을 제외한 판단과 각 실험의 원출처를 보관했다. [출처 대조 기록](experiment/glyt2_selectivity/source_review.json) · [민감도 결과](experiment/glyt2_selectivity/single_sensitivity_summary.json) · [후보별 변화](experiment/glyt2_selectivity/single_sensitivity_candidates.csv)

![선발된 화합물의 두 표적 예측값과 후보 3개, 문헌에서 측정한 정확한 IC₅₀ 한 쌍 및 한계 73쌍, 모델에 따른 후보별 선택성 차이](experiment/glyt2_selectivity/selectivity.png)

## C-1 · 알려진 GlyT1 활성 분자를 다시 찾을 수 있는가?

**RF 점수로만 줄을 세우면 상위 1%에서 활성 70개 중 19개(무작위 배경), 15개(물성 매칭 배경)를 회수했다. 기존 선발 필터와 골격당 한 자리 규칙까지 적용하면 두 배경 모두 2개만 회수했다.** 두 개는 서로 다른 문헌의 골격 시험 분자 CHEMBL483938과 CHEMBL4555741이었다. 실제로 세 자리만 사용하면 무작위 배경에서 첫 번째 분자 1개, 물성 매칭 배경에서 두 분자가 모두 선발됐다. 나머지 자리에 들어온 배경 구조들의 실측 활성은 모른다. [실제 선발 건수](experiment/retrospective_enrichment/metrics_operational.csv) · [두 패널의 최종 세 분자](experiment/retrospective_enrichment/top_three.csv)

| 배경 | 순위 방식 | EF 상위 1% | EF 상위 5% | AUROC | BEDROC(α=20) |
|---|---|---:|---:|---:|---:|
| 무작위 30,000개 | RF 점수 | 27.12 | 6.57 | 0.588 | 0.319 |
| | Chemprop 점수 | 1.43 | 1.43 | 0.412 | 0.066 |
| | 전체 선발 규칙 | 2.89 | 1.36 | 0.510 | 0.071 |
| 물성 매칭 3,500개 | RF 점수 | 21.25 | 6.27 | 0.547 | 0.329 |
| | Chemprop 점수 | 1.42 | 1.42 | 0.366 | 0.074 |
| | 전체 선발 규칙 | 3.38 | 1.46 | 0.512 | 0.088 |

EF는 해당 상위 구간에 든 활성 수를 무작위 순서의 기대 활성 수로 나눈 값이며 1이 무작위 기준이다. 상위 5%에서 RF 점수만 사용한 실제 회수는 23개와 22개였다. 표의 전체 선발 규칙은 지표 계산에 필요한 전체 순서를 만들기 위해 탈락자를 마지막 공동순위로 두고 동점을 평균한다. 반면 실제 운영은 통과한 골격 대표가 바닥나면 멈춘다. 예를 들어 물성 매칭 패널에서 상위 5% 예산은 179자리지만 대표가 16개뿐이라 16개만 선발했고, 실측 활성은 2개였다. BEDROC의 무작위 기대값은 각 패널에서 0.051과 0.060이다. [지표·무작위 기대값](experiment/retrospective_enrichment/metrics_summary.csv) · [동점 및 예산 처리](experiment/retrospective_enrichment/metrics_protocol.json)

**어디에서 놓쳤는가.** 골격 시험 활성 24개는 RF 활성 기준에서 1개, 물성에서 21개가 빠졌다. 외부 특허 활성 46개는 모두 RF 활성 기준을 통과했지만, 41개가 최근접 학습 구조 Tanimoto 0.30에 미달했고 나머지 5개가 물성에서 빠졌다. RF 점수만 쓴 무작위 배경 상위 1%의 19개 적중 중 18개가 골격 시험 분자였다. 이 시험 분자들의 골격은 학습에서 제외됐지만 출처 문헌은 개발 자료와 겹친다. 새로운 특허 화학 계열에 대한 회수 성능은 더 낮았다. [단계별 잔류 수](experiment/retrospective_enrichment/replay_flow.csv) · [분자별 첫 탈락 이유](experiment/retrospective_enrichment/heldout_replay.csv) · [문헌 하나를 뺐을 때 지표 변화](experiment/retrospective_enrichment/metrics_document_sensitivity.csv)

**평가 자료와 배경.** 기존 골격 시험의 활성 24개와 두 특허의 활성 46개를 합쳐 26개 골격의 활성 모구조 70개를 사용했다. 훈련·검증 모구조와의 중복은 0개다. 활성이 기준 미달로 확인된 23개는 별도 비교에 사용했고, 이 집단과 활성 70개를 구분한 RF AUROC는 0.799였다. 두 특허는 출원 주체와 흡수 실험법을 공유한다. 회고 검증에서는 원래 기측정 목록에서 제외되던 평가 분자만 다시 넣었다. 고정 체크포인트로 93개의 두 모델 점수를 재계산해 원본과 대조했다. [평가 자료](experiment/retrospective_enrichment/cohort.csv) · [실측 등급 비교](experiment/retrospective_enrichment/measured_control_metrics.csv) · [체크포인트 검산](experiment/retrospective_enrichment/heldout_replay_audit.json)

배경은 점수가 있는 ChEMBL 37 외부 모구조 2,641,676개에서 뽑았다. 무작위 30,000개에는 기존 화학 범위 밖의 517개도 들어갔다. 물성 매칭은 별도로 뽑은 60,000개에서 활성당 50개씩 중복 없이 골랐다. 형식전하가 같고 모든 평가 활성과의 지문 유사도가 0.40 이하인 구조 중 분자량·logP·수소결합 공여체와 수용체 수·회전결합 수가 가까운 것을 택했다. 쌍별 분자량 차이 중앙값은 12.5 Da, logP 차이는 0.238이었고, 수소결합 수용체 수에는 표준화 평균차 +0.351이 남았다. 두 패널에서 관측한 농축은 이 표집 조건에 해당한다. 최종 세 후보의 실제 활성은 별도 실험으로 확인해야 한다. [표집 기록](experiment/retrospective_enrichment/background_summary.json) · [물성 균형표](experiment/retrospective_enrichment/background_balance.csv) · [DUD-E 원논문](https://doi.org/10.1021/jm300687e)

![두 ChEMBL 배경에서 최초 5% 예산의 실제 활성 회수율과, 골격 시험 및 외부 특허 활성 분자가 각 선발 조건을 통과한 수](experiment/retrospective_enrichment/enrichment.png)

## B-1 · 세 후보와 비토퍼틴의 약물성·독성 예측

**CHEMBL1314552의 GlyT1 억제력을 먼저 측정할 때, CHEMBL1336897을 함께 비교할 근거가 생겼다.** GlyT1 예측 1위인 CHEMBL1314552는 세 후보 중 hERG 심장 이온채널 차단 점수와 약물대사효소 CYP3A4 억제 점수가 모두 가장 높았다. 통과 후보 전체를 기준으로 보면 hERG는 59.8백분위, CYP3A4 억제는 86.6백분위다. CHEMBL1336897은 두 점수가 세 후보 중 가장 낮고 예측 수용해도가 가장 높았다. 두 분자의 GlyT1 억제력, hERG 차단, CYP3A4 억제를 같은 조건에서 각각 비교하면 이 차이가 실제로 관측되는지 판별할 수 있다. [후보별 41개 원점수·백분위](experiment/admet_full/profile_candidates.csv)

| 분자 | 수용해도 log₁₀(mol/L) | Caco-2 투과성 (원 로그 척도) | hERG 차단 점수 (백분위) | CYP3A4 억제 점수 (백분위) |
|---|---:|---:|---:|---:|
| CHEMBL1314552 | −3.391 | −4.948 | 0.638 (59.8) | 0.808 (86.6) |
| CHEMBL1336897 | −2.521 | −4.817 | 0.300 (24.4) | 0.407 (57.8) |
| CHEMBL1317922 | −3.095 | −4.946 | 0.512 (46.1) | 0.410 (58.1) |
| 비토퍼틴 | −4.852 | −4.591 | 0.353 (29.6) | 0.498 (64.6) |

괄호 안은 선발을 통과한 24,962개 내에서 값이 낮은 쪽부터 센 백분위다. 동점에는 절반의 가중치를 주고 비토퍼틴도 같은 분포에 대조했다. 0~1 점수는 해당 현상에 대한 모델의 예측 강도다. 임상 이상반응 발생률은 별도의 근거가 필요하다. 표의 CYP3A4 항목은 효소 억제를, 그림의 별도 기질 항목은 그 효소에 의해 대사될 가능성을 나타낸다. [항목별 단위·점수 방향·출처](experiment/admet_full/endpoints.csv)

**용해도 모델을 바꾸면 선발 판단도 달라졌다.** 기존 ESOL 기준 logS ≥ −5를 통과한 24,962개 중 **1,516개(6.07%)**가 AqSolDB 예측에서는 −5 미만이었다. 두 예측의 순위 상관은 0.627이었다. 비토퍼틴은 반대로 ESOL −6.38에서 AqSolDB −4.85로 기준선을 넘었다. 세 후보는 두 모델에서 모두 기준을 충족했다. 기존 선발 순위를 유지하고, 이 비교는 용해도 실측이 필요한 근거로 사용했다. [같은 구조에서 대조한 용해도 결과](experiment/admet_full/profile_solubility.json)

**반감기와 분포용적은 수치 해석에 한계가 있었다.** CHEMBL1336897의 반감기 예측은 −8.42시간, 정상상태 분포용적 예측은 −3.83 L/kg였다. 통과 후보 전체에서도 각각 8,474개와 12,663개가 0 미만이었다. 계산 원값은 보존하고 물리적으로 불가능한 값은 후보 우선순위의 근거에서 제외했다. [항목별 분포와 범위 이탈 수](experiment/admet_full/profile_summary.csv)

ChEMBL 37 전체 2,921,148개 ID에서 기존 필터를 통과한 **24,962개 모구조(11,891개 골격) 전부와 비토퍼틴**에 ADMET-AI 2.0.1을 적용했다. 흡수 8개, 분포 3개, 대사 8개, 배설 3개, 독성 19개를 합해 총 41개다. 분류 31개와 회귀 10개는 각각 사전학습된 Chemprop v2 가중치 5개의 평균을 사용했다. CPU 4스레드에서 예측부터 압축 저장까지 **314초**가 걸렸고 1,023,483개 값이 모두 유한했다. 대표 후보·대조군과 순위 전반에서 고른 14개 구조를 공식 API로 다시 계산한 574개 값의 최대 절대 차이는 0.000008이었다. 이 검산은 계산 재현성을 확인한다. 실측 ADMET 자료에 대한 후보별 정확도는 별도로 평가해야 한다. [실행 기록](experiment/admet_full/predict_manifest.json) · [공식 API 대조](experiment/admet_full/verification.json) · [후보별 다섯 모델의 예측값](experiment/admet_full/shortlist_ensemble.csv) · [ADMET-AI v2 모델 설명](https://github.com/swansonk14/admet_ai/blob/c65bf0418e19c65d7228f9e40da5d0152aade756/README.md#versions)

![최종 세 후보와 비토퍼틴의 ADMET 아홉 항목. 각 칸의 윗줄은 예측값, 아랫줄은 통과 후보 24,962개 기준 백분위다.](experiment/admet_full/profile.png)

## A-3 · 예측 오차를 고려해도 세 후보가 활성 기준을 넘는가?

**CHEMBL1314552를 먼저 측정할 근거는 남지만, 세 후보의 실제 억제력 순서를 구별하기에는 구간이 넓다.** 기존 랜덤 포레스트(RF) 점수에 분자별 절대오차로 보정한 구간을 붙이면 세 후보 모두 하한이 선발 기준 pIC₅₀ 6.5를 조금 넘는다. 같은 골격에서 가장 큰 오차를 기준으로 보정하면 RF 하한은 각각 6.27, 6.20, 6.19로 내려간다. Chemprop 구간은 세 후보 모두 6.5의 양쪽에 걸친다. 후보 순위와 표의 중심값은 전수 탐색 때 사용한 값이다. [세 후보와 세 가지 보정법](experiment/conformal_uncertainty/candidate_intervals.csv)

| 기존 RF 순위 | 후보 | RF 예측값 (명목 90% 구간) | Chemprop 예측값 (명목 90% 구간) |
|---:|---|---:|---:|
| 1 | CHEMBL1314552 | 8.23 (6.62~9.83) | 7.44 (5.44~9.43) |
| 2 | CHEMBL1336897 | 8.16 (6.55~9.76) | 7.19 (5.20~9.19) |
| 3 | CHEMBL1317922 | 8.15 (6.54~9.75) | 7.09 (5.10~9.09) |

**구간을 어떻게 검증했는가.** 기존 검증 분자 46개는 모델 선택과 Chemprop 조기 종료에 쓰였다. 기존 모델을 고정하고, 원래 시험 46개의 골격 17개를 활성값을 사용하지 않고 기존 시드로 나눴다. 9개 골격의 23개 분자에서 절대오차를 작은 순서로 정렬해 22번째 값을 구간 반폭으로 썼다. 남은 8개 골격·23개 분자에서 실측값을 대조했다. RF 구간은 **21/23개(91.3%)**, Chemprop 구간은 **23/23개(100%)**를 포함했다. RF가 놓친 두 분자는 15개 분자가 속한 동일 골격에서 나왔다. 골격 안의 모든 분자가 포함된 경우는 각각 7/8개와 8/8개였다. [분할과 보정 규칙](experiment/conformal_uncertainty/frozen_protocol.json) · [골격별 결과](experiment/conformal_uncertainty/coverage_by_scaffold.csv) · [분할 적합 예측 원논문](https://arxiv.org/abs/1604.04173)

**보정 골격을 바꾸면 판단이 얼마나 달라지는가.** 17개 중 보정 골격 9개를 고르는 **24,310가지 조합 전부**에서 분자별 절대오차 보정을 반복했다. RF 하한이 6.5 이상인 조합은 1위 후보 **85.4%**, 2·3위 후보는 각각 **49.5%**였다. Chemprop은 세 후보 모두 0개 조합이었다. 이 비율은 같은 자료에서 보정 골격을 바꿨을 때 판단이 유지된 빈도다. 세 후보의 최근접 학습 유사도는 0.387~0.473으로, 위 고정 분할의 유사도 0.30 이상~0.50 미만에는 **보정 분자가 0개**였다. 그 범위의 평가 분자에서 RF는 10/11개, Chemprop은 11/11개를 포함했다. 전수 탐색에서 높은 점수로 선발된 각 후보에 대해 90% 포함률을 확인하려면 그 화학 영역의 독립 측정값이 필요하다. [모든 분할에서의 기준 통과 빈도](experiment/conformal_uncertainty/split_thresholds.csv) · [유사도 구간별 표본 수와 포함률](experiment/conformal_uncertainty/coverage_by_similarity.csv) · [선발 후 포함률에 관한 연구](https://arxiv.org/abs/2403.03868)

**모델이 스스로 보이는 변동도 비교했다.** RF 트리 300개와 Chemprop에서 드롭아웃을 켠 200회 예측의 표준편차로 오차를 나눠 다시 보정했다. 구간 폭을 분자별로 달리하면 두 모델 모두 23/23개를 포함했지만, 평가 분자에서 폭의 중앙값은 RF 3.21→4.27, Chemprop 3.99→6.63 pIC₅₀로 커졌다. Chemprop의 표준편차 하한을 0.05로 정했고 보정 분자 23개 중 14개에 이 하한이 적용됐다. 이 자료에서 드롭아웃을 이용해 구간을 좁히는 이점은 관찰되지 않았다. [보정 방법별 비교](experiment/conformal_uncertainty/coverage_summary.csv) · [표준편차 하한 민감도](experiment/conformal_uncertainty/floor_sensitivity.csv) · [MC 드롭아웃 원논문](https://proceedings.mlr.press/v48/gal16.html)

**원래 시험 46개 전부를 평가하는 별도 검산**에서는 원래 학습 213개에서 보정용 20개 골격·72개 분자를 먼저 떼어 두고, 나머지 141개로 두 모델을 재학습했다. 기존 검증 46개는 Chemprop 조기 종료에만 사용했다. 분자별 절대오차로 보정한 구간은 원래 시험 실측값을 RF **42/46개(91.3%)**, Chemprop **41/46개(89.1%)** 포함했다. 위 후보표의 중심값과 구간은 고정 모델에서 얻었다. [재학습 분할](experiment/conformal_uncertainty/refit_protocol.json) · [46개 시험 분자의 검산 결과](experiment/conformal_uncertainty/refit_coverage.csv)

![세 후보의 두 모델별 명목 90% 예측구간과 활성 기준 6.5, 최근접 학습 구조와의 유사도에 따른 평가 분자 구간 폭](experiment/conformal_uncertainty/intervals.png)

## E-1 · REINVENT4는 시드 주변에서 어떤 구조를 추가로 찾았는가?

ChEMBL 전수 탐색 1위 **CHEMBL1314552**의 전체 SMILES를 REINVENT4 4.9의 사전학습 Mol2Mol 유사도 모델에 입력했다. 한 시드와 고정 난수로 **2,048회** 샘플링했고 생성이 끝난 뒤 기존 모델로 점수를 계산했다. 생성에 CPU 4스레드로 260초가 걸렸다. [공식 모델과 생성 방식](https://github.com/MolecularAI/REINVENT4/blob/0f075b349ed22015e0406350c6f426701bb0815d/reinvent/utils/prior_registry.py) · [가중치·시드·실행 기록](experiment/generative/generation.json) · [2,048회 원출력](experiment/generative/draws.csv)

| 단계 | 결과 | 단위 |
|---|---:|---|
| RDKit이 유효한 구조로 읽고 표준화 | 1,986 / 2,048 (97.0%) | 생성 시도 |
| 입체화학을 보존해 중복 제거 | 1,514 | 모구조 |
| 입체·동위원소 표기를 제거해 중복 제거 | 1,490 | 고유 연결구조 |
| 전체 선발 조건 통과 | 482 / 1,490 (32.3%) | 고유 연결구조 |
| 통과한 구조에 포함된 서로 다른 골격 | 231 | Murcko 골격 |

무효 출력은 62회였다. 유효 출력 중 472회는 이미 생성한 표준화 구조와 같았고, 24개는 같은 연결구조의 추가 이성질체였다. 시드 자체도 42회 생성됐다. 1,490개 모두 RF 활성 기준 pIC₅₀ 6.5를 통과했지만, 기존 학습 구조와의 유사도 조건에서 531개, 이어서 물성 조건에서 477개가 탈락했다. [생성 시도별 판정](experiment/generative/draw_audit.csv) · [단계별 분모](experiment/generative/flow.csv)

**탐색 범위는 시드 주변에서 넓어졌다.** ChEMBL 37의 2,921,148개 ID 중 표준화 구조를 비교할 수 있는 **2,897,798개 ID 전체**와 대조했다. 생성한 연결구조 1,490개 중 **1,482개**, 골격 782개 중 **742개**에서 일치 항목이 없었다. 선발 조건까지 통과한 482개 중에서는 **476개 연결구조가 미등재**였고, 298개 분자가 **미등재 골격 217개**에 분포했다. 다만 통과 생성물 482개의 골격은 총 231개로, 기존 ChEMBL 통과 후보에서 482개씩 200회 뽑은 골격 수 중앙값 423.5개(중앙 95% 범위 약 408~436개)보다 적었다. 가장 가까운 기존 통과 후보와의 지문 유사도 중앙값은 0.710이었다. 여기서 미등재의 기준은 해당 릴리스에서 대조한 구조이며, 원래 구조식이 없는 23,329개 ID와 처리에 실패한 21개 ID는 판정할 수 없다. [단계별 신규성](experiment/generative/novelty_by_stage.csv) · [동일 개수 비교](experiment/generative/diversity_equal_n.csv) · [구조별 일치 ID와 최근접 후보](experiment/generative/novelty.csv)

![학습 분자 213개, ChEMBL 통과 모구조 24,962개, 생성 모구조 1,490개를 함께 투영한 t-SNE. 별은 생성 시드다.](experiment/generative/chemical_space.png)

아래 세 생성물은 기존 선발 규칙의 RF 순서로 골격당 한 개씩 선발한 결과다. ChEMBL 37 미등재 연결구조로 한정해도 같은 세 개가 남았다. 모든 생성 모구조에 GlyT2 단일·다중작업 모델과 ADMET-AI 41개 항목을 적용했다. 표에서 Δ는 두 표적의 RF 예측 pIC₅₀ 차이(GlyT1 − GlyT2)다. SA는 1에 가까울수록 합성이 쉬울 것으로 추정하는 점수다. [기존 세 후보와 생성 세 후보의 비교](experiment/generative/lead_profiles.csv) · [1,490개 전체 선택성·ADMET 예측](experiment/generative/profiles.csv.gz) · [SA 점수 원논문](https://doi.org/10.1186/1758-2946-1-8)

| 분자 | GlyT1 RF / Chemprop | RF Δ | hERG 차단 / CYP3A4 억제 점수 | SA | ChEMBL 37 골격 |
|---|---:|---:|---:|---:|---|
| CHEMBL1314552 (시드) | 8.23 / 7.44 | 1.85 | 0.638 / 0.808 | 2.54 | 등재 |
| GEN001336 | 8.43 / 7.38 | 1.84 | 0.504 / 0.622 | 3.03 | 미등재 |
| GEN000014 | 8.41 / 7.51 | 1.82 | 0.247 / 0.388 | 2.92 | 등재 |
| GEN000254 | 8.38 / 7.51 | 1.80 | 0.703 / 0.888 | 3.91 | 미등재 |

**시드와 한 쌍으로 검증할 생성물은 GEN000014다.** 시드의 중원자 33개를 모두 유지하면서 피페리딘 고리에 카복실기를 추가해, 한 구조 변화의 영향을 비교할 수 있다. 두 GlyT1 모델의 점수가 모두 시드보다 높고, hERG·CYP3A4 억제 점수는 낮았다. 반면 예측 Caco-2 투과성은 −4.95에서 −5.56으로 낮아졌다. 새 골격 자체를 비교하려면 GEN001336이 후보지만, 이 분자는 RF에서 시드보다 0.21 높고 Chemprop에서는 0.06 낮았다. 원래 모델의 시험 MAE가 각각 0.98과 1.06 pIC₅₀였으므로 이 차이로 실제 억제력이 개선됐다고 판단하기 어렵다. SA 중앙값도 생성 통과군이 2.70으로 기존 ChEMBL 통과군의 2.33보다 높았다. 실제 활성·투과성·합성 가능성은 미측정이다. [구조 대응](experiment/generative/shared_substructures.csv) · [물성·선택성 원점수](experiment/generative/lead_profiles.csv) · [두 후보군의 점수 분포](experiment/generative/score_distributions.csv)

![시드와 생성 후보 세 개의 구조. 생성물에서 녹색은 시드와 대응시킨 연속된 공통 부분, 주황색은 그 대응 밖의 원자다.](experiment/generative/generated_structures.png)

## F-1 · 8WFJ는 실측 억제력 차이를 구별하는가?

**8WFJ 도킹은 강·약활성 비교 4개 중 2개를 맞혔다(AUROC 0.50).** 미리 지정한 두 짝에서는 1쌍만 맞혀 기준인 AUROC 0.75와 2쌍 적중에 미달했다. 대조군 4개에서 각 10개씩 총 40개 자세를 얻었고, 이 단계의 후보 도킹은 **0건**으로 종료했다. 이 결과는 기존 대표 후보의 실험 우선순위를 바꿀 근거를 주지 않는다. [판정 결과](experiment/docking_8wfj/summary.json) · [분자별 1위 자세](experiment/docking_8wfj/control_top_poses.csv)

| 사전 지정 짝 | 강활성 분자 · 실측 IC₅₀ | 약활성 분자 · 실측 IC₅₀ | 1위 자세 CNNaffinity (강 / 약) | 실제 순서 적중 |
|---|---|---|---:|---|
| 1 | CHEMBL2324158 · 15.1 nM | CHEMBL2324481 · 2,445 nM | 7.204 / 6.772 | 적중 |
| 2 | CHEMBL2324167 · 22.7 nM | CHEMBL2324484 · 661 nM | 7.119 / 7.346 | 역전 |

약활성 분자 **CHEMBL2324484**가 네 분자 중 가장 높은 점수를 받아 강활성 분자 두 개를 모두 앞섰다. 같은 계열의 네 분자에서 나온 결과이므로 다른 화학 계열의 정확도까지 추정할 수는 없다. [네 강·약 교차 비교](experiment/docking_8wfj/control_comparisons.csv) · [모든 자세의 원점수](experiment/docking_8wfj/pose_scores.csv)

![8WFJ에서 실측 IC₅₀와 1위 자세의 도킹 점수 및 강활성·약활성 분자 사이의 네 점수 차이](experiment/docking_8wfj/validation.png)

8WFJ를 선택한 근거는 사람 GlyT1에 결합한 ALX-5407의 1위 자세를 **1.520 Å** 오차로 재현한 이전 결과다. F-1에서는 이 결과를 알고 수용체를 선택했다. 새로 검증하는 항목은 그 구조에서 GNINA 점수가 실측 억제력의 순서를 맞히는지다. [8WFJ 실험 구조](https://www.rcsb.org/structure/8WFJ) · [수용체 선정 당시의 두 구조 비교](experiment/docking_validation_followup/structural_summary.csv)

같은 사람 JAR 세포의 GlyT1a 억제 실험에서 가져온 대조군 네 개를 사용했다. 두 짝의 강·약활성 분자는 실측 IC₅₀가 각각 약 **162배**, **29배** 차이 난다. 이전 단계에서 선정해 보관한 분자, 짝, 전하 상태(+1), 시작 구조를 그대로 사용했다. 논문과 ChEMBL에 기록된 네 IC₅₀는 일치하며, 표지 glycine의 동위원소는 논문에 ¹⁴C, ChEMBL에 ³H로 기재돼 있다. [대조군 원자료 대조](experiment/docking_8wfj/panel_audit.json) · [Cioffi 등 원논문](https://doi.org/10.1016/j.bmcl.2013.01.006)

ALX-5407 재도킹의 탐색 조건을 그대로 쓰고, 대조군 점수를 읽는 규칙을 도킹 전에 고정했다. 분자마다 GNINA가 `CNNscore`로 정한 1위 자세에서 `CNNaffinity`를 읽고, 강활성 쪽이 높으면 적중으로 셌다. 모든 강·약 조합 4개에서 AUROC가 0.75 이상이고 원래 지정한 두 짝에서 모두 적중해야 비교 후보 3개로 넘어간다. 후보는 공통 1위 CHEMBL1314552, 두 활성 예측 모델이 모두 지지한 CHEMBL2355069, 두 모델의 판단이 갈린 CHEMBL3438200이다. [실행 전에 고정한 규칙·입력·후보 목록](experiment/docking_8wfj/protocol.json)

**점수 역전이 일어난 두 자세는 어디에 있는가?** 실험 구조에서 ALX-5407의 중원자와 4 Å 이내에 있는 단백질 잔기는 17개다. 역전된 둘째 짝의 1위 자세는 그중 각각 10개(강활성), 12개(약활성)와 접촉했다. 두 분자 모두 알려진 결합 부위에 놓인다는 점은 확인했지만, 이 분자들의 실제 결합 자세를 측정한 자료는 없다. [실험 리간드와 대조군의 접촉 잔기](experiment/docking_8wfj/site_contacts.csv)

네 분자를 CPU로 병렬 실행하는 데 52분 38초가 걸렸다. 이 시간에는 가상머신에서 기록된 약 17분의 지연이 포함된다. 네 로그에 Open Babel의 방향족 결합 할당 경고가 있다. 출력 40개의 중원자 연결·결합 차수·형식전하는 입체화학을 제외한 RDKit 비교에서 각각의 입력과 일치했다. 경고가 점수에 끼친 영향은 이 대조로 판단할 수 없다. [실행 시각과 체크섬](experiment/docking_8wfj/gnina_runs.json) · [원본 로그](experiment/docking_8wfj/logs) · [입출력 구조 대조](experiment/docking_8wfj/site_contacts.csv)

## B-2 / B-3 · 추가 모델이 GlyT1 활성과 후보 순위를 더 잘 예측했는가?

**같은 213개 분자로 학습했을 때 검증·시험 MAE는 모두 기존 랜덤 포레스트(RF)가 가장 낮았다.** ChemBERTa-2는 PubChem에서 사전학습한 SMILES 인코더에 회귀 출력을 붙여 인코더 전체를 함께 미세조정했다. AttentiveFP는 원자와 결합을 그래프로 입력받아 처음부터 학습했다. 각 모델은 검증 MAE가 가장 낮은 시점의 가중치로 시험 골격 17개를 예측했다. 시험 실험의 측정 문헌은 학습에도 있었고 같은 시험 결과를 이전 분석에서도 사용했다. [ChemBERTa-2 원논문](https://arxiv.org/abs/2209.01712) · [사용한 사전학습 가중치](https://huggingface.co/DeepChem/ChemBERTa-77M-MLM/tree/ed8a5374f2024ec8da53760af91a33fb8f6a15ff) · [AttentiveFP 원논문](https://doi.org/10.1021/acs.jmedchem.9b00959) · [평가 규칙](experiment/model_comparison/evaluation_protocol.json)

| 모델 | 검증 MAE (46개) | 시험 MAE (46개) | 시험 Spearman ρ |
|---|---:|---:|---:|
| 학습 중앙값 | 0.840 | 1.590 | — |
| RF | **0.781** | **0.981** | 0.881 |
| Chemprop | 0.786 | 1.063 | 0.730 |
| ChemBERTa-2 | 0.802 | 1.147 | 0.827 |
| AttentiveFP | 0.822 | 1.490 | 0.710 |

오차 단위는 pIC₅₀다. 같은 시험 골격을 짝지어 10,000번 재표집했을 때 RF 대비 MAE 차이의 95% 구간은 ChemBERTa-2가 **−0.011~+0.287**, AttentiveFP가 **+0.172~+0.753**이었다. ChemBERTa-2와 RF의 차이는 이 분할에서 방향까지 확정하기 어렵다. 전체 시험 분자에서 RF의 순위 상관은 높았지만, 같은 실험 안에서 상위 3개를 검사할 수 있었던 유일한 시험군에서는 **네 모델 모두 15개 중 유일한 활성 분자를 놓쳤다.** [전체 오차·상관](experiment/model_comparison/metrics.csv) · [골격별 재표집](experiment/model_comparison/paired_mae.csv) · [실제 상위 3개 적중](experiment/model_comparison/top3_results.csv)

![네 모델과 중앙값 기준의 검증·시험 오차 및 시험 골격 재표집으로 얻은 RF 대비 오차 차이](experiment/model_comparison/comparison.png)

**분자 표기에서 사라진 정보.** 배포된 ChemBERTa-2 토크나이저는 305개 SMILES 중 206개에서 일부 문자를 빠뜨렸다. 서로 다른 28개 구조가 다른 구조와 같은 토큰열로 바뀌어, 전체에 고유 토큰열이 288개만 남았다. 예를 들어 같은 실험의 CHEMBL182162와 CHEMBL182916은 입체배치가 다르고 실측 pIC₅₀는 6.796과 4.276이지만 모델에 들어가는 토큰열은 같다. 학습과 시험 사이에 같은 토큰열이 걸친 사례는 없었다. [동일 토큰열을 받은 구조와 실측값](experiment/model_comparison/token_collisions.csv) · [배포 토크나이저 진단](experiment/model_comparison/b2/token_audit.csv)

이 손실을 확인한 뒤, 학습 전에 원자·입체 표기를 보존하는 별도 토크나이저도 정했다. 같은 초기 가중치와 학습 설정으로 다시 학습하자 305개 구조가 모두 다른 입력으로 표현됐다. 검증 MAE는 0.802로 배포판과 거의 같았고 시험 MAE는 **1.147에서 0.960**으로 줄었다. 시험 골격을 재표집한 MAE 차이의 95% 구간은 배포판 대비 **−0.261~−0.046**, RF 대비 **−0.129~+0.073**이었다. 후속 A-4의 새 분할에서는 개선 방향이 10회 중 8회 유지됐고 개선폭은 작아졌다. 아래 특허와 후보 순위에는 주 비교에 정한 배포판을 사용했다. [원래 토크나이저 비교](experiment/model_comparison/tokenizer_sensitivity.csv) · [A-4 분할별 재학습 결과](experiment/repeated_cv/tokenizer/paired_metrics.csv)

**외부 특허에서 기준 미달 분자를 구별했는가?** 서로 다른 두 특허에서 실측 한계값으로 판정할 수 있는 49개에 원래 활성 기준 pIC₅₀ ≥ 6.5를 적용했다. ChemBERTa-2와 AttentiveFP는 RF처럼 49개 모두를 활성으로 예측했다. 활성 46개를 모두 잡았고 기준 미달 3개도 전부 활성으로 잘못 분류해 균형정확도는 **0.50**이었다. Chemprop은 활성 37/46개와 기준 미달 3/3개를 맞혀 **0.902**였다. 기준 미달 분자는 한 특허에만 3개 있어, 다른 계열에서의 특이도는 추가 검증이 필요하다. [특허·모델별 판정표](experiment/model_comparison/patent_metrics.csv) · [특허 원문과 49개 분자의 대조](experiment/week2_validation/source_review.csv)

**기존 세 후보 중 누가 모델을 바꿔도 상위에 남는가?** ChEMBL 37 전체에서 기존 기준을 통과한 모구조 24,962개(11,891개 골격) 전부에 새 두 모델을 적용했다. 아래 순위의 분모는 이 24,962개다. 원래 RF 1위인 **CHEMBL1314552**는 ChemBERTa-2에서 21위, AttentiveFP에서 92위로 두 모델 모두 상위 0.4%에 들었다. 나머지 두 후보는 모델에 따라 순위가 수천 자리 달라졌다. 세 후보 중 CHEMBL1314552를 먼저 측정할 근거가 하나 더 생겼으며, 실제 억제력은 실험으로 확인해야 한다. [전체 통과 모구조별 예측](experiment/model_comparison/qualified_predictions.csv.gz) · [세 후보 점수와 순위](experiment/model_comparison/lead_predictions.csv)

| 원래 대표 후보 | RF 순위 | Chemprop 순위 | ChemBERTa-2 순위 | AttentiveFP 순위 |
|---|---:|---:|---:|---:|
| CHEMBL1314552 | 1 | 2,000 | 21 | 92 |
| CHEMBL1336897 | 2 | 8,624 | 7,431 | 6,782 |
| CHEMBL1317922 | 3 | 10,763 | 640 | 6,753 |

통과 모구조 중 9,383개에서 배포 토크나이저가 문자를 빠뜨렸다. 위 세 후보 중 CHEMBL1317922의 염소 표기 `Cl`에서 `l`이 빠져 이 후보의 640위는 원소 표기가 일부 손실된 입력의 순위다. CHEMBL1314552와 CHEMBL1336897의 입력은 모든 문자가 보존됐다. [집단별 토큰 보존 점검](experiment/model_comparison/token_coverage.csv) · [분자별 입력 진단](experiment/model_comparison/b2/application_predictions.csv.gz)

AttentiveFP에서 원자의 이웃 정보를 분자 전체로 합치는 마지막 단계도 확인했다. 세 후보의 원자별 가중치는 분자 내 균등값(1/원자 수)에서 상대적으로 최대 0.028%만 벗어났다. 이 가중치로 특정 작용기를 활성의 원인으로 지목하기는 어렵다. [원자별 가중치 그림](experiment/model_comparison/b3/candidate_attention.png) · [가중치 원자료](experiment/model_comparison/b3/candidate_attention.csv)

## A-4 · 시험 골격을 바꿔도 모델 선택과 후보 순위가 유지되는가?

**원래 분할에서 RF를 선택하게 한 검증 MAE 차이 0.005 pIC₅₀는 골격을 바꾸면 방향이 뒤집혔다.** 새 분할 10개 중 검증 오차는 Chemprop이 7회 더 낮았고, 시험 오차는 RF가 7회 더 낮았다. 검증에서 고른 모델이 시험에서도 MAE가 낮은 쪽이었던 횟수는 6회였다. 원래의 RF 전수 순위는 보존하되, 단일 분할의 검증 오차만으로 RF의 우위를 일반화하기는 어렵다. [짝지은 분할별 오차와 승자](experiment/repeated_cv/paired_differences.csv) · [원래 분할 점수 재현](experiment/repeated_cv/primary/reference_replay.json)

| 모델 또는 선택 규칙 | 검증 MAE 중앙값 | 시험 MAE 중앙값 (사분위 범위) | 시험 AUROC 중앙값 |
|---|---:|---:|---:|
| 학습 중앙값 | 1.146 | 0.977 (0.871~1.080) | 0.500 |
| RF | 0.711 | 0.746 (0.633~0.838) | 0.784 |
| Chemprop | 0.727 | 0.753 (0.708~0.896) | 0.710 |
| 매 분할에서 검증 MAE로 선택 | 0.697 | 0.744 (0.697~0.873) | 0.739 |

같은 분할에서 계산한 검증 MAE 차이(Chemprop − RF)는 **−0.338~+0.251**이었고, 시험에서의 차이는 **−0.097~+0.320**이었다. 시험 AUROC는 10회 중 9회 RF가 더 높았다. 그림의 선 하나는 같은 분할에서 학습한 두 모델을 연결하며, 빈 마름모는 원래 분할이다. [분할별 MAE·RMSE·AUROC](experiment/repeated_cv/metrics.csv) · [중앙값·사분위 범위·최솟값과 최댓값](experiment/repeated_cv/metric_summary.csv)

![골격 분할 10개에서 RF와 Chemprop의 검증·시험 MAE와 AUROC를 짝지어 비교한 박스플롯](experiment/repeated_cv/repeated_performance.png)

원래 시험 세트에서 RF는 새 분할 열 번보다 **절대오차도 컸고 순위 판별력도 높았다**. 원래 시험 MAE는 0.981, 새 분할의 최댓값은 0.912였다. 원래 시험 AUROC는 0.922, 새 분할의 최댓값은 0.877이었다. 활성 분자를 기준 미달 분자보다 앞에 놓는 능력과 실제 pIC₅₀를 맞히는 능력은 따로 평가해야 한다. [원래 분할의 두 지표](experiment/repeated_cv/reference_metrics.csv) · [반복 분할의 분포](experiment/repeated_cv/metric_summary.csv)

시험 분자의 실험 조건을 맞춘 탐색적 점검에서는 판별력이 더 낮았다. 같은 문헌의 같은 실험 안에서 실측 활성·기준 미달 분자를 짝지어, 활성을 더 높게 예측한 비율을 계산했다(동점 0.5). 이때 시험 AUROC 중앙값은 RF **0.539**, Chemprop **0.465**였다. 비교 가능한 짝은 분할당 30~92개였다. 여러 실험을 합친 AUROC가 실제 한 실험에서의 후보 선발 성능을 과대평가할 수 있음을 보여 준다. [전체 비교와 동일 실험 내 비교](experiment/repeated_cv/test_assay_comparisons.csv)

**어떤 분자를 먼저 측정할까?** 각 분할의 검증에서 선택한 모델로 기존 세 후보를 비교하면 CHEMBL1314552가 **7회**, CHEMBL1336897이 **3회** 1위였다. CHEMBL1317922가 1위인 분할이나 공동 1위는 없었다. CHEMBL1314552와 CHEMBL1336897의 예측 활성 차이는 중앙값 0.050 pIC₅₀였다. 측정 순서는 CHEMBL1314552를 우선하되, 두 후보의 억제력을 같은 실험에서 비교할 이유가 있다. 이 순위의 분모는 기존 세 후보다. [분자별 1~3위 횟수](experiment/repeated_cv/lead_summary.csv) · [분할별 후보 예측](experiment/repeated_cv/primary/lead_predictions.csv)

**같은 305개 분자를 열 번 다시 나눴다.** 기존 분할 함수는 큰 골격부터 배정하고 크기가 같은 골격의 순서만 시드로 바꾼다. 이 함수에 새 시드 10개를 넣으면 15개 분자가 매번 시험에 남는다. A-4에서는 활성을 보지 않고 113개 골격을 무작위 배정해 원래의 학습·검증·시험 크기(분자 213/46/46개, 골격 79/17/17개)를 정확히 만족하는 첫 분할을 각 시드에서 채택했다. 모델 초기화와 학습 시드는 고정했다. 원래 분할의 성적은 별도로 표시했다. [학습 전 고정한 설계](experiment/repeated_cv/protocol.json) · [분자별 배정](experiment/repeated_cv/splits.csv) · [원래 분할 방식과 비교](experiment/repeated_cv/split_audit.json)

열 번의 시험 세트에 등장한 고유 분자는 **256개**, 골격은 **92개**다. 시험 세트 두 개가 공유한 분자는 중앙값 4개(범위 1~20개)였다. 매번 시험 분자는 46개였지만 활성 기준 pIC₅₀ ≥ 6.5를 충족한 분자는 20~37개였다. 표에 제시한 사분위 범위는 같은 데이터에서 시험 골격을 바꿨을 때의 변동을 보여 준다. [분할별 활성·실험 구성](experiment/repeated_cv/split_context.csv) · [시험 세트끼리의 중복](experiment/repeated_cv/split_overlap.csv)

**원자와 입체 표기를 보존한 효과도 반복되는가?** 같은 10개 분할에서 ChemBERTa-2 두 방식을 각각 다시 학습했다. 원자 표기 보존 방식은 검증 MAE가 9회, 시험 MAE가 **8회** 더 낮았다. 배포판과 같은 분할끼리 비교한 시험 MAE 개선폭의 중앙값은 **0.017 pIC₅₀**였다. 원래 분할의 개선폭 **0.187**은 새 분할에서 관찰한 최대 개선폭 0.101보다 컸다. 원자 표기 보존 모델이 RF보다 시험 오차가 낮은 분할은 3개였다. 두 토크나이저 모두 세 후보 안에서는 CHEMBL1314552를 **10회 모두** 1위로 평가했다. [토크나이저별 반복 오차](experiment/repeated_cv/tokenizer/paired_metrics.csv) · [같은 시험 분자로 RF와 대조](experiment/repeated_cv/test_assay_comparisons.csv) · [세 후보의 토크나이저별 예측](experiment/repeated_cv/tokenizer/lead_predictions.csv)

새 분할에서 학습한 모델은 RF·Chemprop 20개와 ChemBERTa-2 20개로 총 **40개**다. CPU 병렬 실행에서 첫 반복 학습 시작부터 마지막 학습 종료까지 **21분 52초**가 걸렸다. 저장한 가중치로 검증·시험 분자별 예측을 모두 다시 계산해 원출력과 일치하는지 확인했다. 원래 분할의 RF·Chemprop도 별도로 다시 학습해 기존 검증·시험 예측 92개를 그대로 재현했다. [RF·Chemprop 가중치 재검산](experiment/repeated_cv/primary/checkpoint_replay.csv) · [ChemBERTa-2 재검산](experiment/repeated_cv/tokenizer/summary.json)

## A-2 / A-5 · 어떤 측정값을 추가했을 때 예측이 나아졌는가?

사람 GlyT1의 **글리신 흡수 IC₅₀를 실제로 측정한 구조 186개**를 추가했다. 기존 학습 구조는 213개에서 **399개**, 서로 다른 골격은 79개에서 **133개**로 늘었다. 새 구조에는 활성 기준 pIC₅₀ ≥ 6.5인 분자가 148개, 기준 미달 분자가 38개 있었다. 원래 시험 분자 46개와 외부 특허 분자 49개는 그대로 보존했다. 외부 검증에 사용한 두 특허의 ChEMBL 측정 672건 전체와 대조해, 추가한 구조가 어느 문헌·실험·분자 ID·모구조·골격과도 겹치지 않는지 검산했다. [추가된 186개 구조와 실측값](experiment/data_expansion/original_uptake_additions.csv) · [평가 설계](experiment/data_expansion/protocol.json) · [독립 검산](experiment/data_expansion/uptake_verification.json)

| 별도로 실행한 비교 | 원래 분할의 학습 구조 | 원래 시험 46개에서 관찰한 변화 |
|---|---:|---|
| 부등호로 활성을 판정할 수 있는 분자 추가 | 213 → 218 | 분류 AUROC는 RF 0.840 → 0.859, Chemprop 0.869 → 0.924. 확률 0.5 기준에서 두 모델의 균형 정확도는 각각 0.837, 0.500으로 같았다. |
| 정확한 흡수 IC₅₀ 추가 | 213 → 399 | 회귀 MAE는 RF 0.981 → 0.924, Chemprop 1.063 → 1.177 pIC₅₀. |
| 흡수 EC₅₀와 결합 Ki를 별도 출력으로 학습 | 213 → 517 | Chemprop의 흡수 IC₅₀ 시험 MAE는 1.063 → 1.485, AUROC는 0.829 → 0.733. 시험 46개 모두를 활성으로 예측했다. |

![학습 구조 수와 반복 분할에서 측정한 시험 성능 변화](experiment/data_expansion/expansion_results.png)

**골격을 바꾸면 개선이 반복되는가?** 기존 A-4의 10개 분할에 같은 186개 구조를 추가했다. 매번 같은 시험 분자끼리 비교했을 때 RF는 **8/10회**, Chemprop은 **6/10회** MAE가 낮아졌다. 분할별 오차 감소량의 중앙값은 각각 **0.017**, **0.023 pIC₅₀**였다. 각 분할의 검증 MAE로 모델을 고른 경우에는 7/10회 시험 오차가 줄었다. 시험 AUROC가 오른 횟수는 모델별로 각각 4/10회였다. 기존 외부 특허 49개에서는 RF의 활성 적중이 46/46 → 27/46, 기준 미달 적중이 0/3 → 1/3이었다. Chemprop의 기준 미달 적중은 3/3 → 0/3이었다. 정량 오차가 일부 줄어도 새 특허에서 활성 분자를 안정적으로 가려낸다고 보기 어렵다. [반복 분할의 짝지은 결과](experiment/data_expansion/uptake_repeated_summary.csv) · [전체 분할별 성능](experiment/data_expansion/uptake_metrics.csv) · [외부 특허 판정](experiment/data_expansion/uptake_external.csv)

**186개는 어디서 왔는가?** Boehringer Ingelheim 특허의 사람 SK-N-MC 세포 흡수 측정에서 137개, ChEMBL에서 다른 표적 ID로 연결되어 원 실험을 재검토한 두 흡수 실험에서 48개(38개·10개), PubChem이 연결한 독립 문헌에서 SSR-103800 한 개를 확보했다. BI의 미국·국제 공개본과 PubChem에는 같은 실시예 161개의 수치가 실려 있어 한 번씩만 집계했다. 미국 원문의 용해도 경고, 확인되지 않은 절대 입체배치, 한 구조 ID에 연결된 서로 다른 실시예 값 때문에 24개를 제외했다. Roche 특허에서 추출한 65개는 마우스 GlyT1b 측정이었다. 독립 문헌의 SSR-103800은 사람 SK-N-MC 흡수 실험 결과 본문의 2.0 ± 0.4 nM를 사용했다. [측정별 포함·제외 근거](experiment/data_expansion/uptake_audit.csv) · [BI 특허 측정 표](https://patents.google.com/patent/US9233953B2/en#TABLE-US-00003) · [동일 실시예 대조](experiment/data_expansion/pubchem/bi_mirror_examples.csv) · [Roche 특허](https://patents.google.com/patent/EP2470498B1/en) · [SSR-103800 원논문](https://doi.org/10.1016/j.pbb.2008.06.009)

**부등호와 보조 측정은 얼마나 도움이 됐는가?** 기존 부등호 측정 193건 중 138건은 판정 불가, 49건은 외부 검증용이었다. 남은 기준 미달 6개 중 1개가 시험 골격과 겹쳐 5개를 분류 학습에 추가했다. 반복 분할에서 AUROC가 오른 횟수는 RF 5회, Chemprop 4회였고, 원래 외부 검증의 기준 미달 3개는 분류기 두 개 모두 추가 전후에 틀렸다. 별도의 다중작업 학습에서는 ChEMBL 37의 Ki·Kd·EC₅₀·억제율 1,117건을 검토해 흡수 pEC₅₀ 228개와 결합 pKi 76개를 추가했다. 시험 성능은 위 표와 같았다. PubChem의 사람 표적 검색으로 찾은 실험 102개도 원 출처와 대조했다. [부등호 193건 판정](experiment/censored_training/bounds_audit.csv) · [분류기 반복 성능 변화](experiment/censored_training/repeated_deltas.csv) · [보조 측정 정제](experiment/data_expansion/chembl/curation_summary.json) · [다중작업 성능표](experiment/data_expansion/chembl/metrics.csv) · [PubChem 실험 102개 판정](experiment/data_expansion/pubchem/assay_audit.csv)

**실험 우선순위.** 추가 자료를 정제할 때 검토한 흡수 측정 구조와 기존 필터 통과 후보 24,962개의 모구조가 일치한 경우는 0개였다. 정확한 흡수 IC₅₀를 추가해 학습하고 검증 MAE로 모델을 고르면 기존 세 후보 중 **CHEMBL1314552가 9회**, **CHEMBL1317922가 1회** 1위였다. 기존 학습의 7/10회와 비교해 CHEMBL1314552를 먼저 실험할 근거가 늘었다. 외부 특허에서의 오판을 고려해 전수 스크리닝 순위를 교체하지 않고, 이 결과를 세 후보의 우선순위를 뒷받침하는 근거로 쓴다. [세 후보의 분할별 예측](experiment/data_expansion/uptake_leads.csv) · [모구조 중복 집계](experiment/data_expansion/uptake_summary.json)

## C-2 · 어떤 선발 조건이 후보 수와 활성 회수를 결정했는가?

ChEMBL 37의 **2,921,148개 ID**를 출발점으로 삼았다. 기존 절차에서 기측정 구조·기준약·화학 범위 제외와 모구조 중복 제거를 거친 **2,595,427개 외부 모구조(843,630개 골격)** 전부에 활성·비토퍼틴 유사성·학습 구조 유사도·물성 조건을 각각 적용했다. 한 조건씩 해제하면서 통과 구조 수와 RF 상위 세 후보를 다시 구했다. 활성 회수는 C-1과 같은 실측 활성 70개에 무작위 배경 30,000개 또는 물성 매칭 배경 3,500개를 더해 평가했다. 배경 분자의 실제 활성은 미확인이다. [비교 규칙](experiment/filter_ablation/protocol.json) · [전수 결과](experiment/filter_ablation/library/summary.csv) · [회수율과 농축계수](experiment/filter_ablation/recovery/operations.csv)

| 해제한 조건 | 통과 모구조 | 서로 다른 통과 골격 | 기존 세 후보 중 유지 | 상위 1% 활성 회수, 무작위 / 매칭 |
|---|---:|---:|---:|---:|
| 기존 규칙 | 24,962 | 11,891 | 3/3 | 2 / 2 |
| 활성 점수 하한 | 26,078 | 12,430 | 3/3 | 2 / 3 |
| 비토퍼틴 유사성 제한 | 24,968 | 11,892 | 3/3 | 2 / 2 |
| 학습 구조 유사도 하한 | 1,065,152 | 360,783 | 3/3 | 2 / 2 |
| 물성 4종 | 51,247 | 24,479 | 1/3 | 10 / 10 |
| 골격당 1개 제한 | 24,962 | 11,891 | 3/3 | 2 / 2 |
| 두 유사도 조건 | 1,065,217 | 360,784 | 3/3 | 2 / 2 |
| 예측 용해도만 (탐색) | 41,850 | 20,023 | 1/3 | 10 / 10 |

학습 구조 유사도 하한(Tanimoto ≥ 0.30)을 해제하면 통과 모구조가 **24,962개에서 1,065,152개**로 늘었지만 RF 상위 세 분자와 순서는 같았다. 반대로 물성 네 가지를 풀면 통과 모구조는 51,247개이고 원래 세 후보 중 한 개가 남았다.

표의 통과 수는 골격당 대표를 고르기 전이며, 활성 회수는 대표를 고른 뒤 실제로 채울 수 있는 자리에서 센 값이다. 두 패널의 상위 1% 예산은 각각 301자리와 36자리다. 예측 용해도(ESOL)만 해제한 행은 물성 탈락 원인을 확인한 뒤 수행한 탐색 분석이다. 앞선 A-5에서 실측값을 확인한 SSR-103800과 모구조가 같은 CHEMBL3182861은 물성 네 가지를 모두 해제한 비교에만 들어왔고, 그 비교의 상위 세 자리 밖이었다. [조건별 세 후보](experiment/filter_ablation/library/top_three.csv) · [ESOL 단독 비교](experiment/filter_ablation/esol_top_three.csv) · [후속 실측 자료와 겹친 구조](experiment/filter_ablation/library/later_measurement_matches.csv)

![규칙별 통과 모구조 수, 기존 후보 유지 수, 두 배경에서 세 자리 및 상위 1·5%의 실제 활성 회수 건수](experiment/filter_ablation/filter_ablation.png)

**물성 중 무엇이 활성을 놓쳤나?** 다른 분자 조건을 통과한 실측 활성은 28개였다. 물성 단계에서 탈락한 **26개 모두**가 예측 용해도 기준(logS ≥ −5)에 미달했고, 그중 **18개는 다른 물성 기준을 모두 통과**했다. 전수 자료에서도 물성 탈락 26,285개 중 16,888개가 용해도 하나만 미달했다. 이 기준 하나를 풀면 두 검증 패널 모두 상위 1%에서 **2 → 10/70개**, 상위 5%에서 **2 → 15/70개**를 회수했다. 상위 1%의 실제 선발 기준 농축계수(EF)는 무작위 배경 2.85 → 14.27배, 매칭 배경 2.83 → 14.17배였다. 실제 세 자리만 쓰면 적중은 무작위 배경 1 → 1개, 매칭 배경 2 → 3개였다. 골격 선발 전 실측 기준 미달 23개의 통과 수도 2 → 3개로 늘었다. 이 비교는 예측 용해도가 활성 구조를 얼마나 걸러냈는지 보여 준다. 후보의 용해도와 흡수 억제력은 각각 직접 측정해야 한다. [물성별 탈락 내역](experiment/filter_ablation/properties_by_source.csv) · [용해도 조건과 예산별 적중](experiment/filter_ablation/recovery/esol_sensitivity.csv) · [실측 기준 미달 대조군](experiment/filter_ablation/recovery/measured_gate_controls.csv)

**필터 순서의 영향.** 개별 분자에 적용하는 네 가지 조건은 24개 순서 모두 최종 24,962개가 같았다. 반면 외부 특허 활성 46개 중 39개는 학습 구조 유사도와 물성에 **동시에** 미달했다. 유사도만 미달한 것은 2개, 물성만 미달한 것은 5개였다. 원래 순서에서 유사도로 먼저 탈락한 41개를 모두 유사도 단독 효과로 집계하면 기여도를 과대평가한다. 골격 대표를 물성 검사보다 먼저 고르면 실제 후보도 달라졌다. CHEMBL1336897보다 RF 점수가 조금 높은 같은 골격의 CHEMBL1874124가 먼저 선택된 뒤 예측 logS −5.19로 탈락했다. 이때 최종 세 자리는 CHEMBL1314552, CHEMBL1317922, CHEMBL1808634였다. [24개 순서별 탈락 수](experiment/filter_ablation/order_summary.csv) · [골격 대표를 앞당긴 결과](experiment/filter_ablation/library/order_summary.csv) · [동일 골격에서 앞선 구조](experiment/filter_ablation/library/early_lead_decisions.csv)

**최종 세 자리는 무엇에 민감한가?** 물성 네 가지를 모두 해제해 RF로 고르면 CHEMBL450639, CHEMBL5858828, CHEMBL1314552 순이었다. 예측 용해도만 해제하면 **CHEMBL1314552가 1위**이고, 2·3위에는 CHEMBL2361029와 CHEMBL2208403이 들어왔다. 원래 통과한 24,962개를 고정한 채 Chemprop으로 순위를 정하면 세 자리는 CHEMBL4991028, CHEMBL2218159, CHEMBL1497425로 모두 바뀌었다. 최근접 학습 유사도만으로 순위를 매긴 경우에도 기존 세 후보와의 중복은 0개였다. 유사도 기준은 탐색 공간의 크기를, 물성 기준과 점수 순서는 상위 후보의 구성까지 바꿨다. 기존 세 후보의 실험 우선순위와 별도로 용해도 조건에 따른 대안 후보 두 개를 비교용으로 기록했다. [순위 방식별 세 후보와 점수](experiment/filter_ablation/rank_top_three.csv) · [기존 세 후보의 조건별 순위](experiment/filter_ablation/library/original_lead_ranks.csv)

## E-2 / E-3 · 외부 라이브러리에서 어떤 골격을 더 찾았는가?

**외부 라이브러리 4곳의 입력 32,845건에서, 기존 탐색에 없던 골격 102개가 원래 선발 기준을 통과했다.** 자료 간 중복을 제거하면 선발 전에는 모구조 31,678개·골격 21,373개였고, 그중 14,076개 골격은 ChEMBL 37 및 REINVENT 생성물에서 찾지 못했다. 선발 후에는 모구조 238개·골격 202개가 남았다. 이 중 기존에 없던 **모구조는 186개, 골격은 102개**였다. 여기서 ‘기존’은 표준화해 비교할 수 있었던 ChEMBL 37의 2,897,798개 ID와 E-1의 생성 모구조 1,490개다. [중복 제거 전후 집계](experiment/external_libraries/added_coverage.csv) · [자료 간 구조 중복](experiment/external_libraries/overlap.csv) · [추가 골격 102개의 대표 구조와 예측값](experiment/external_libraries/new_scaffold_leaders.csv)

| 자료 | 선발 전 모구조 | 선발 전 골격 | 통과 모구조 | 통과 골격 | 통과 골격 중 ChEMBL 미등재 | 모구조 1,000개당 기대 골격 |
|---|---:|---:|---:|---:|---:|---:|
| ChEMBL 37 전수 | 2,595,427 | 843,630 | 24,962 | 11,891 | 기준 자료 | 954.7 |
| REINVENT 생성물 | 1,490 | 782 | 482 | 231 | 217 (93.9%) | 560.3 |
| DrugBank 승인약물 | 2,428 | 1,345 | 33 | 20 | 0 (0.0%) | 639.4 |
| COCONUT 표본 | 9,558 | 6,023 | 24 | 20 | 8 (40.0%) | 783.5 |
| Enamine E10M 표본 | 10,000 | 9,467 | 85 | 85 | 67 (78.8%) | 978.9 |
| ZINC20 재고 표본 | 9,783 | 5,140 | 98 | 84 | 27 (32.1%) | 780.9 |

‘선발 전’은 같은 모구조를 한 번만 세고, 사람 GlyT1 기측정 구조·참조물질·모델 적용 범위 밖의 구조를 제외한 단계다. 마지막 열은 각 자료에서 모구조 1,000개를 무작위로 비복원 추출할 때 얻을 고유 골격 수의 기댓값이다. Enamine 표본은 **978.9개**로 가장 높았고, 단일 시드 주변을 탐색한 REINVENT는 **560.3개**였다. 반면 REINVENT의 통과 골격 231개 중 **217개(93.9%)**가 ChEMBL에서 발견되지 않았다. 같은 수로 얼마나 다른 골격을 탐색했는지와, 선발한 골격이 기존 자료와 얼마나 겹치는지는 별개의 결과다. [동일 크기 표본 비교](experiment/external_libraries/rarefaction.csv) · [두 모델의 단계별 예측 분포](experiment/external_libraries/comparison.csv)

![라이브러리 6종의 선발 전후 골격 수, ChEMBL 미등재 비율, 모구조 1,000개당 기대 골격 수, GlyT1 RF 예측 활성 분포](experiment/external_libraries/library_comparison.png)

**비교한 범위.** ChEMBL 37은 최초의 2,921,148개 ID 전수 결과, REINVENT는 CHEMBL1314552 한 분자를 시드로 한 생성 결과다. DrugBank는 ADMET-AI v2가 공개한 DrugBank 5.1.14 승인약물 참조표 중 구조가 있는 2,845행 전체를 사용했다. 승인 분류는 해당 버전의 기록이다. [ChEMBL 전수 기록](experiment/full_library/selection/selection_audit.json) · [REINVENT 생성 기록](experiment/generative/generation.json) · [DrugBank 참조표의 배포 이력](https://zenodo.org/records/18673143)

외부 대형 자료 세 곳에서는 각각 **원본 구조 10,000건**을 골랐다. 선발 점수 계산 전에 공급처 ID 또는 원본 SMILES 식별자의 고정 해시로 표집했다. COCONUT는 2026년 11월 천연물 목록 738,793행을 사용했다. Enamine은 2024년 REAL Diversity Set에서 연구진이 물성과 입체중심 수를 제한한 뒤 공개한 E10M 자료를 사용했다. ZINC20은 2024~2025년 파일의 재고 구분 A·B와 반응성 구분 C에 해당하는 226,985개 ID에서 추출했다. 표에는 실제 평가한 표본의 관측값을 제시한다. [COCONUT 배포처](https://coconut.naturalproducts.net/download) · [Enamine 표본의 원 논문](https://doi.org/10.1021/acsomega.5c00829) · [ZINC20 구간 정의](https://cache.docking.org/2D/) · [표집 범위와 파일 해시](experiment/external_libraries/sources/sources_manifest.json)

Enamine은 공개 첨부 파일의 실제 범위가 논문 설명보다 작았다. PLANTS 파일의 7,706,508개 데이터 행 중 처음 **5,354,410행**만 구조를 포함하는 온전한 11열 기록이었다. 다음 한 행은 두 형식이 섞였고 나머지 2,352,097행은 모두 다른 형식이었다. 온전한 구조 행 전체에서 표집했으며 파일 순서에 따른 편향은 남는다. 분자 ID가 제공되지 않아 원본 SMILES의 해시로 식별했고, 그 논문의 도킹 점수는 선발에 사용하지 않았다. [저자 공개 자료](https://github.com/santiromoli/ml_score_benchmark_set/tree/2de2411827972efc34dcf397cecb17953d940ee2) · [행 구조와 표본 추출 검증 코드](experiment/external_libraries/sources/acquire_sources.py)

**추가 골격에서 먼저 볼 구조.** 외부 자료가 더한 통과 골격은 Enamine 67개, ZINC20 27개, COCONUT 8개였다. 이 102개 골격의 대표 중 RF 예측이 가장 높았던 구조는 Enamine 표본 `E10M-525ef3f2…`였다. RF 7.69와 Chemprop 7.62로 두 모델이 비슷한 값을 냈지만, 최근접 학습 구조와의 Tanimoto 유사도는 0.301로 선발 하한 0.30에 가까웠다. 이 분자는 모델이 간신히 포괄하는 새 골격에서 예측을 시험할 후보이며, 실제 GlyT1 억제력은 측정해야 한다. [전체 식별자·구조·모델 점수](experiment/external_libraries/new_scaffold_leaders.csv) · [고정한 유사도 하한](experiment/screening/protocol.json)

**통과 수와 실험 해석.** COCONUT 천연물은 9,558개 모구조 중 9,510개가 RF 활성 기준을 넘었지만 학습 구조와의 최소 유사도까지 충족한 것은 45개였고, 물성 조건까지 통과한 것은 24개였다. 이 낮은 통과율에는 학습 자료가 포괄한 구조 범위가 영향을 줬다. DrugBank 통과 모구조 33개는 모두 ChEMBL 37에도 있었다. 승인약물 내 1위인 올로파타딘(DB00768)은 RF 7.53, Chemprop 7.28이었고, 같은 구조 CHEMBL1719는 원래 ChEMBL 통과 모구조 24,962개 중 990위였다. 이 순위는 GlyT1 억제력을 실측할 비교 후보를 고르는 근거다. [천연물 선발 과정](experiment/external_libraries/scored/coconut/flow.csv) · [승인약물 대표 구조와 점수](experiment/external_libraries/scored/drugbank/representatives.csv) · [ChEMBL 통과 모구조 순위](experiment/full_library/selection/qualified.csv.gz)

## B-6 · 분자의 물리화학적 성질로 GlyT1 활성과 후보 순위를 더 잘 예측할 수 있는가?

**LightGBM은 검증 분자와 한 정량 특허에서 평균 절대 오차가 가장 작았고, 원래 시험 골격에서는 RF가 앞섰다.** 분자량, 지용성, 극성 표면적, 고리와 입체중심 수 등을 포함한 RDKit 2차원 기술자 38개를 사용했다. 원래 학습 구조 213개로 모델을 학습하고 검증 46개의 MAE로 여섯 설정 중 나무당 최대 잎 3개·150라운드를 선택했다. 세 후보의 점수와 순위는 이때 고정한 모델로 계산했다. [학습 규칙](experiment/model_comparison/b6/protocol.json) · [여섯 설정의 검증 오차](experiment/model_comparison/b6/validation_grid.csv) · [기술자 목록](experiment/model_comparison/b6/features.csv) · [LightGBM 원논문](https://proceedings.neurips.cc/paper/2017/hash/6449f44a102fde848669bdd9eb6b76fa-Abstract.html)

| 평가 자료 | 학습 중앙값 | RF | Chemprop | LightGBM |
|---|---:|---:|---:|---:|
| 검증 MAE · 46개, 17개 골격 | 0.840 | 0.781 | 0.786 | **0.676** |
| 시험 MAE · 46개, 17개 골격 | 1.590 | **0.981** | 1.063 | 1.160 |
| 별도 특허 정량 IC₅₀의 MAE · 137개, 38개 골격 | 0.616 | 0.579 | 0.561 | **0.473** |
| 부등호 특허 2건 · 활성 46개 중 적중 | 46 | 46 | 37 | 32 |
| 같은 특허 · 기준 미달 3개 중 적중 | 0 | 0 | 3 | 0 |

MAE의 단위는 pIC₅₀다. 시험에서 LightGBM과 RF의 MAE 차이는 +0.178이었다. 두 모델의 같은 시험 골격을 짝지어 10,000번 재표집한 95% 구간은 −0.135~+0.432로, 어느 모델이 다른 골격에서도 앞설지는 이 분할만으로 정하기 어렵다. 검증·시험 분자는 앞선 모델 비교에도 쓰였다. [분할별 오차·상관](experiment/model_comparison/b6/metrics.csv) · [짝지은 골격 재표집](experiment/model_comparison/b6/paired_mae.csv)

부등호 특허 49개는 pIC₅₀ 6.5 기준의 활성 여부만 평가했다. 별도 정량 검증에서는 A-5에서 원문과 대조한 동일 특허군(US9233953B2)의 **사람 GlyT1 흡수 IC₅₀ 137개**를 활용했다. 이 비교의 모델들은 모두 최초 213개로 학습했으며, 정량 특허의 38개 골격 중 학습과 겹친 골격은 0개였다. 이 특허는 137개 중 133개가 활성 기준을 넘는 한 계열이고, LightGBM의 실측값과 예측값 간 순위 상관은 0.332였다. 특허 내 MAE가 낮아도 분자별 억제력 순서를 정확하게 정하는 데는 한계가 있다. [49개 판정](experiment/model_comparison/b6/patent_paired.csv) · [137개 분자의 실측값과 예측](experiment/model_comparison/b6/patent_exact_predictions.csv) · [특허 IC₅₀ 원표](https://patents.google.com/patent/US9233953B2/en#TABLE-US-00003)

**원래 세 후보 중에서는 CHEMBL1314552가 LightGBM에서도 가장 높았다.** ChEMBL 전수 선발에서 통과한 모구조 24,962개 전부를 다시 점수화한 결과다. 동점은 원래 선발 규칙대로 최근접 학습 구조와의 유사도가 높은 순, ChEMBL 번호가 작은 순으로 풀었다. [24,962개 전체 순위](experiment/model_comparison/b6/qualified_ranks.csv.gz) · [세 후보 점수](experiment/model_comparison/b6/lead_ranks.csv)

| 원래 후보 | 기존 RF 순위 | LightGBM 예측 pIC₅₀ | LightGBM 순위 |
|---|---:|---:|---:|
| CHEMBL1314552 | 1 | 7.683 | **810** |
| CHEMBL1336897 | 2 | 6.590 | 13,665 |
| CHEMBL1317922 | 3 | 6.562 | 14,061 |

LightGBM으로 골격별 대표 세 자리를 다시 고르면 CHEMBL3459451, CHEMBL1888459, CHEMBL4911647 순이었다. 세 분자의 최근접 학습 유사도는 0.300~0.304로 기존 선발 하한 0.30에 가깝다. 통과 모구조 24,962개의 기술자 벡터는 모두 달랐지만 모델이 낸 고유 점수는 7,207개로, 20,322개 분자가 다른 분자와 동점이었다. 학습 자료에서는 같은 실험의 CHEMBL182916과 CHEMBL182162가 38개 입력값 모두 같아 예측이 5.622로 같았는데, 실측 pIC₅₀는 4.276과 6.796이었다. 후보 간 작은 점수 차이와 동점 순위는 이 분해능을 감안해 해석한다. [대안 대표 세 구조](experiment/model_comparison/b6/scaffold_top3.csv) · [점수 동률 집계](experiment/model_comparison/b6/representation_summary.csv) · [같은 입력에 다른 실측값이 대응한 사례](experiment/model_comparison/b6/same_assay_descriptor_matches.csv)

![LightGBM과 기존 모델의 검증·시험 오차, 두 특허의 활성 분류, 기존 후보 순위, 별도 특허의 정량 예측 오차](experiment/model_comparison/b6/comparison.png)

## B-5 · 합성 접근성을 고려하면 어느 후보를 먼저 검증할까?

**GlyT1 활성을 먼저 측정할 후보는 CHEMBL1314552이고, 세 후보 중 합성 복잡도가 가장 낮다고 두 지표가 함께 평가한 것은 CHEMBL1317922다.** ChEMBL 37의 2,921,148개 ID 전수 선발에서 통과한 24,962개 모구조에 접근성 조건을 추가해 세 자리를 다시 골랐다. AiZynthFinder의 경로 탐색 결과를 예측하는 RAscore를 0.50 이상으로 제한했을 때 **24,351개(97.6%)**, 0.90 이상에서는 **23,752개(95.2%)**가 남았다. 두 조건 모두 원래 상위 세 분자와 순서를 그대로 선발했다. [선발 조건별 집계](experiment/synthetic_accessibility/gate_summary.csv) · [다시 선발한 구조와 원래 RF 순위](experiment/synthetic_accessibility/gate_picks.csv)

| 후보 | 기존 RF 예측 pIC₅₀ | RAscore ↑ | SCScore ↓ | SAscore ↓ |
|---|---:|---:|---:|---:|
| CHEMBL1314552 | 8.225 | 0.9999996 | 4.424 | 2.537 |
| CHEMBL1336897 | 8.157 | 0.9999210 | 4.284 | 2.441 |
| CHEMBL1317922 | 8.146 | 0.9999560 | **4.101** | **2.241** |
| 비토퍼틴 (참조) | — | 0.999998 | 4.307 | 3.169 |

RAscore(0~1)는 저자 설정의 합성 계획 프로그램이 경로를 찾았는지 학습한 분류 점수다. SCScore(1~5)는 공개 반응에서 학습한 구조의 합성 복잡도이고, RDKit SAscore(1~10)는 분자 조각의 빈도와 복잡도에 근거한다. ChEMBL 통과군에서 RAscore 중앙값은 0.999992였고 **3,623개**가 정확히 1.0으로 동점이었다. 세 후보의 1에 가까운 값으로 실험실 합성 성공률이나 비용의 차이를 추정하기 어렵다. 세 분자 각각에 NCGC 시료 식별자와 과거 다른 표적의 실험 기록이 있어, 새 합성을 계획하기 전 확인할 물질 이력이 있다. 현재 시료 확보 여부와 제조 수율은 별도의 확인 대상이다. [후보별 점수·백분위](experiment/synthetic_accessibility/representatives.csv) · [RAscore 원논문](https://doi.org/10.1039/D0SC05401A) · [SCScore 원논문](https://doi.org/10.1021/acs.jcim.7b00622) · [SAscore 원논문](https://doi.org/10.1186/1758-2946-1-8) · [NCGC 시료 등록](https://pubchem.ncbi.nlm.nih.gov/rest/pug/substance/sid/24406482,24406532,24406436/record/JSON) · [기존 실험 기록](experiment/full_library/selection/representative_provenance.json)

**복잡도까지 제한하면 세 자리는 모두 바뀐다.** 민감도 분석에서 RAscore ≥ 0.50에 ChEMBL 통과군 SCScore의 제75백분위(3.9023) 이하 조건을 추가했다. 남은 18,366개 중 RF 순서로 골격을 하나씩 고르면 **CHEMBL1866612, CHEMBL1717906, CHEMBL1897472**였다(원래 통과군 6·9·11위). 기존 세 후보와 참조물질 비토퍼틴도 이 복잡도 상한을 넘었다. 따라서 이 상한은 더 단순한 대안 구조를 고르는 시나리오로 해석한다. [비교 규칙](experiment/synthetic_accessibility/protocol.json) · [대안 구조·점수](experiment/synthetic_accessibility/gate_picks.csv)

REINVENT 생성물은 RAscore ≥ 0.50만 적용하면 482개 중 478개가 남지만 복잡도 조건까지 적용하면 **15개(3.1%)**가 남았다. 반면 E-2에서 ChEMBL과 생성물 양쪽에 없던 외부 골격 102개는 두 조건에서 각각 **97개, 40개**가 남았다. DrugBank 승인약물 내 활성 예측 1위였던 올로파타딘은 표준화 모구조의 RAscore가 0.0224였고, 실제 FDA 문서에는 그 염산염 제제가 기록돼 있다. 낮은 경로 탐색 점수의 해석에 참고할 사례다. [자료별 분포](experiment/synthetic_accessibility/summary.csv) · [외부 신규 골격 집계](experiment/synthetic_accessibility/external_coverage.csv) · [올로파타딘 제제 기록](https://www.accessdata.fda.gov/drugsatfda_docs/nda/98/020688_S003_PATANOL.pdf)

**공개 자료에서 경로 탐색 결과를 얼마나 잘 구별했는가?** 저자가 보관한 ChEMBL 시험 구조 19,935개에서 고정 모델은 경로 발견 14,994개 중 14,254개, 미발견 4,941개 중 3,647개를 맞혔다. 같은 가중치를 별도 GDB-ChEMBL 10,001개와 GDB-MedChem 9,978개에 적용하면 RAscore의 연속 점수 AUROC는 **0.942 → 0.752·0.747**, 미발견 구조를 맞히는 비율은 **73.8% → 39.5%·46.9%**였다. 두 GDB 자료에서는 단순한 SAscore도 각각 0.895와 0.875의 AUROC를 보였다. 프로젝트의 ChEMBL 통과 모구조 24,962개 중 1,639개가 RAscore 저자의 학습 구조, 185개가 시험 구조와 일치했다. 원래 대표 세 분자는 두 목록 모두와 일치 건수가 0개였다. [저자 자료와 입체구조 대조](experiment/synthetic_accessibility/benchmark/project_overlap.csv)

이 비교의 정답은 저자 프로그램의 경로 발견 기록이다. 외부 구조나 생성물에서 높은 점수를 얻은 경우까지 같은 신뢰도로 해석하기 어렵다. [세 시험 집합의 분자별 예측](experiment/synthetic_accessibility/benchmark/test_predictions.csv.gz) · [성능과 정오분류 수](experiment/synthetic_accessibility/benchmark/metrics.csv) · [저자 공개 데이터](https://github.com/reymond-group/RAscore/tree/cb77db503ee5cbf0e8bb8963df6e5b76b3a94f06/data)

![원래 세 후보와 비토퍼틴의 합성 접근성 점수, 여섯 자료의 RAscore 분포와 조건별 통과율](experiment/synthetic_accessibility/accessibility.png)

## F-2 · 두 도킹 엔진은 같은 분자를 1위로 골랐는가?

**AutoDock Vina와 GNINA는 네 대조군을 똑같이 줄 세웠고, 둘 다 약활성 CHEMBL2324484를 1위로 골랐다.** 이 분자의 실측 IC₅₀는 661 nM로, 15.1 nM와 22.7 nM인 두 분자보다 억제력이 약했다. 강·약 네 조합 중 두 개, 사전에 짝지은 두 비교 중 한 개만 맞혔다. 두 방법과 합의 순위 모두 사전 기준인 AUROC ≥ 0.75와 지정 짝 2/2 적중에 미달했다. 이번 단계에서 미측정 후보의 도킹은 0건이며, 기존 대표 세 분자의 실험 순위를 변경할 근거를 얻지 못했다. [도킹 전 판정 기준](experiment/docking_engine_comparison/protocol.json) · [강·약 비교 12건](experiment/docking_engine_comparison/comparisons.csv)

| 대조군 | 실측 IC₅₀ (nM) ↓ | Vina 1위 자세 (kcal/mol) ↓ | GNINA 1위 자세 CNNaffinity ↑ | 합의 순위 |
|---|---:|---:|---:|---:|
| CHEMBL2324158 | 15.1 | −9.168 | 7.204 | 2 |
| CHEMBL2324167 | 22.7 | −9.035 | 7.119 | 3 |
| CHEMBL2324484 | 661 | −9.220 | 7.346 | 1 |
| CHEMBL2324481 | 2,445 | −8.519 | 6.772 | 4 |

화살표는 더 강한 억제에 해당하는 방향이다. 같은 사람 GlyT1 흡수 실험의 IC₅₀와 비교했다. Vina에서는 가장 낮은 에너지의 자세를, GNINA에서는 CNNscore가 가장 높은 자세를 택했다. 각 방법에서 1위가 가장 강하도록 매긴 순위의 평균을 합의 점수로 썼다. 두 방법 사이의 Spearman 순위 상관은 **1.00**, 실측 억제력과의 순위 상관은 각각 **0.40**이었다. 네 분자 모두 같은 화학 계열이어서 다른 골격에서의 성능은 별도로 검증해야 한다. [분자별 점수·순위](experiment/docking_engine_comparison/control_scores.csv) · [방법별 지표](experiment/docking_engine_comparison/metrics.csv)

**결합 자세 재현은 두 엔진 모두 통과했다.** 8WFJ의 실험 리간드 ALX-5407을 독립 초기 구조에서 재도킹했을 때, 실험 좌표에 대한 1위 자세의 중원자 RMSD는 Vina **1.449 Å**, 기존 GNINA **1.520 Å**였다(기준 ≤ 2.0 Å). Vina 1.2.7로 이 리간드와 대조군 4개를 병렬 도킹하는 데 **109.83초**가 걸렸고, 각 10개씩 총 50개 자세를 얻었다. GNINA 비교값은 F-1과 선행 재도킹의 원본 로그·자세에서 다시 읽었다. 두 실행은 Vina 계열의 탐색 방식을 공유한다. [실행 기록·도킹 조건](experiment/docking_engine_comparison/engine_manifest.json) · [모드별 RMSD](experiment/docking_engine_comparison/pose_validation.csv) · [8WFJ 실험 구조](https://www.rcsb.org/structure/8WFJ) · [GNINA 소프트웨어](https://github.com/gnina/gnina)

![ALX-5407의 엔진별 자세 오차와 네 대조군의 실측·예측 순위](experiment/docking_engine_comparison/comparison.png)

두 엔진이 1위로 고른 CHEMBL2324484에서는 리간드 중원자 4 Å 이내의 단백질 잔기가 두 자세를 합쳐 23개였고, 공통 잔기는 10개였다(43%). 다른 세 대조군은 84~94%를 공유했다. 따라서 같은 1위 점수 순서를 얻어도 이 분자가 실제로 어떤 자세로 결합하는지는 열려 있다. 기존 GNINA의 동일한 1위 자세에서 경험적 에너지(`minimizedAffinity`)만 읽으면 네 분자의 실측 순서가 모두 맞았다. 실행 전부터 알려진 이 보조 비교는 점수 선택에 따른 차이를 보여준다. F-2의 사전 판정은 위 표의 세 방법을 따른다. [엔진별 접촉 잔기·경험적 에너지](experiment/docking_engine_comparison/pose_comparison.csv)

두 엔진에 같은 수용체 중원자 4,119개와 같은 리간드 초기 구조를 사용했다. Vina 입력을 준비할 때 곁사슬 일부만 관측된 네 잔기는 관측된 원자에 알라닌 템플릿을 적용해 수소와 원자 유형을 배정했다. 이 중 실험 리간드에 가장 가까운 잔기까지는 8.47 Å였다. 원자 유형과 수소 배정 방식은 엔진 간 차이에 영향을 줄 수 있다. [입력 준비·재현 기록](experiment/docking_engine_comparison/preparation_manifest.json)

## F-3 · 두 GlyT1 구조를 함께 사용해 후보를 평가할 수 있는가?

**9J8D에서 Vina는 iclepertin의 실험 자세를 1.165 Å 오차로 재현했지만, 그 자세를 2위로 매겼다.** Vina가 1위로 고른 자세의 오차는 **5.985 Å**였다. 사전에 정한 통과 기준은 1위 자세의 중원자 RMSD ≤ 2.0 Å였다. 이에 따라 9J8D에서 대조군 4개와 미측정 후보의 추가 도킹은 각각 0건으로 종료했고, 두 구조를 합친 활성 순위는 평가할 수 없었다. [실행 전 판정 기준](experiment/docking_ensemble/protocol.json) · [대조군별 실행 여부](experiment/docking_ensemble/control_decisions.csv)

| 수용체 · 실험 리간드 | 엔진 | 1위 자세 RMSD | 실험에 가장 가까운 자세 | 2.0 Å 이내 자세 수 |
|---|---|---:|---:|---:|
| 9J8D · iclepertin | Vina (이번 실행) | **5.985 Å** | 2위 · 1.165 Å | 2/10 |
| 9J8D · iclepertin | GNINA | 3.767 Å | 2위 · 2.006 Å | 0/10 |
| 8WFJ · ALX-5407 | Vina | **1.449 Å** | 1위 · 1.449 Å | 1/10 |
| 8WFJ · ALX-5407 | GNINA | 1.520 Å | 2위 · 1.333 Å | 3/10 |

9J8D에서 독립 초기 구조로 Vina 탐색 1건을 실행하는 데 **77.6초**가 걸렸다. 나머지 세 비교는 기존 자세 파일에서 재계산했다. 9J8D Vina의 1·2위 에너지는 각각 −9.741과 −9.724 kcal/mol로, **0.017 kcal/mol 차이**로 실험 자세에서 먼 쪽이 선택됐다. 9위도 실험 자세의 1.613 Å 이내였다. 순위는 Vina가 출력한 순서로 고정했고, 오차는 단백질 좌표계를 유지한 채 리간드 중원자 34개로 계산했다. [엔진 실행·입력·로그 기록](experiment/docking_ensemble/native_engine_manifest.json) · [40개 자세별 점수와 RMSD](experiment/docking_ensemble/structural_modes.csv)

![두 GlyT1 실험 구조에서 도킹 순위별 리간드 자세 오차와 2 Å 기준을 비교한 그림](experiment/docking_ensemble/comparison.png)

**9J8D에서는 1위 자세의 어느 부분이 어긋났는가?** 실험 구조의 페닐 고리와 비교하면 1위 자세의 오차는 0.561 Å였지만, 이속사졸 고리에 달린 말단 트리플루오로메틸기(CF₃)의 오차는 **13.265 Å**였다. 2위 자세에서는 같은 말단기의 오차가 **1.386 Å**로 줄었다. 1위 자세도 실험 리간드에서 4 Å 이내인 단백질 잔기 16개 중 12개에 접촉했다. 결합 부위 안에 놓였더라도 분자 말단의 방향까지 맞았는지는 따로 확인해야 한다. 이 부위별 비교는 도킹 후 해석이며, 72가지 대칭 원자 대응을 고려해 실험 원자 좌표에서 다시 계산했다. [부위별 오차·접촉 잔기·이온 거리](experiment/docking_ensemble/pocket_geometry.csv)

두 구조는 모두 세포 안쪽을 향한 사람 GlyT1이다. 9J8D는 iclepertin과 함께 관측된 구조로, 도킹 입력에 나트륨 이온 2개와 염화 이온 1개를 보존했다. 8WFJ는 ALX-5407과 함께 관측됐고 모델에 이온이 없다. Vina는 이온을 원자 유형으로 처리하며 별도의 점전하 쿨롱 항을 쓰지 않는다. 이 비교에서 확인한 차이는 각 수용체·리간드 조합의 **자세 재현성**이다. 수용체 구조만 바꿨을 때 같은 분자의 활성 순위가 어떻게 변하는지는 이번 자료로 판단할 수 없다. [9J8D 실험 구조](https://www.rcsb.org/structure/9J8D) · [8WFJ 실험 구조](https://www.rcsb.org/structure/8WFJ) · [이온 및 좌표 처리 기록](experiment/docking_ensemble/preparation_manifest.json) · [Vina 점수 함수 설명](https://autodock-vina.readthedocs.io/en/latest/faq.html)
