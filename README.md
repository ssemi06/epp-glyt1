# 비토퍼틴과 다른 골격에서 사람 GlyT1 억제 후보 찾기

적혈구생성 프로토포르피린증(EPP)을 연구 배경으로, ChEMBL 37에서 비토퍼틴과 다른 골격의 사람 GlyT1 억제 후보를 찾았다. **랜덤 포레스트(RF)로 실험 순서를 정하면 첫 측정 후보는 CHEMBL4575765다.** RF와 Chemprop 가운데 어느 모델로 처음 선별해도 RF 최종 순위는 두 ADMET 기준에서 1~2위였다. Chemprop으로 처음부터 선별하고 최종 순서도 정하면 고정 기준 245/668위, 해당 후보군의 중앙값 기준 421/930위였다. 세 선택성 모델은 GlyT1 우세를 예측했다. 사람 GlyT1과 GlyT2에서 글리신 흡수 억제 농도를 함께 측정해 이 예측을 검증할 수 있다. [두 선별 모델과 두 정렬 모델의 순위 비교](experiment/selection_audit/whole_library_model_comparison/README.md)

| | |
|---|---|
| 표적 · 질환 | 사람 GlyT1 (SLC6A9) · FECH 결핍형 적혈구생성 프로토포르피린증. [대안 표적 FECH와 비교](experiment/target_selection/README.md) |
| 탐색 모집단 | ChEMBL 37 고유 화합물 ID **2,921,148개 전체** · REINVENT4 단일·네 출발 구조 실험 · 외부 라이브러리 4종 |
| 활성 예측 | 랜덤 포레스트(순위 결정) · Chemprop D-MPNN(교차 확인) |
| 고정 ADMET 기준 상위 3종 | CHEMBL4931612 · **CHEMBL4575765** · CHEMBL3717903 |
| 최종 보고서 | [PDF](report/EPP_GlyT1_가상스크리닝_보고서.pdf) · [Word](report/EPP_GlyT1_가상스크리닝_보고서.docx) (17쪽, 본문 11pt, 10개 절, `solar-pro4-260806` 작성) |
| 실행 환경 | Python 3.14.6, **CPU 전용** |

## 핵심 결론과 반례

| 보고서 도표 | 원자료에서 확인한 결론 | 기준선·반례를 적용한 결과와 해석 |
|---|---|---|
| 표 1 · 표적 | 환자 유래 세포와 AURORA 위약 대조시험에서 **비토퍼틴**이 PPIX를 낮췄다. 사람 GlyT1을 선별 표적으로 정할 근거다. [표적별 원자료와 논문](experiment/target_selection/README.md) | FECH 발현 회복도 환자 세포에서 연구됐다. GlyT1 후보 CHEMBL4575765의 PPIX 감소나 임상 효능은 실측 전이다. |
| 그림 1·2 · 모델 | 골격을 나눈 시험에서 RF·Chemprop·학습 중앙값의 MAE는 0.981·1.063·1.590이었다. 검증 오차 차이(Chemprop−RF) +0.005의 짝지은 95% 구간은 −0.068~+0.141이었다. [분자별 예측](experiment/model_results/predictions.csv) · [짝지은 비교](experiment/model_comparison/paired_mae.csv) | 시험 문헌 9편 모두 학습에도 있다. 개발 문헌 15편을 하나씩 보류하면 259분자 전체 MAE는 중앙값 0.907, RF 0.932, Chemprop 1.009였다. RF를 택한 결정은 재현되며, 새 문헌에서도 더 정확하다는 결론은 유보한다. [분할 문헌](experiment/model_results/split_context.csv) · [문헌 보류 예측](experiment/feedback/document_predictions.csv) |
| 그림 3 · 선별 | 2,921,148개 ID 중 2,897,798개에 두 모델 점수가 있다. 물성·Ro5 통과 24,962개에서 고정 ADMET 통과 1,571개, 골격당 최대 3개 적용 후 996개였다. [단계별 원자료](experiment/scaffold_quota/screening_funnel.csv) · [기준별 집계](experiment/selection_audit/admet_scenario_counts.csv) | 별도 표본의 알려진 활성 70개와 활성 미상 배경 30,000개에서 RF 상위 1%(301개)는 활성 19개를 회수했다. 기존 활성 우선 필터와 **골격당 1개** 선발을 적용하면 2개가 남았다. 2/70은 이 별도 경로의 결과다. [분자별 점수·판정](experiment/retrospective_enrichment/replay_scores.csv.gz) · [회수율 집계](experiment/retrospective_enrichment/metrics_operational.csv) |
| 그림 4·표 2 · 골격 | REINVENT 단일 출발점 2,048회에서 통과 모분자 482개, 골격 231개 중 ChEMBL 37에 없는 골격은 217개였다. [단일 출발점 점수](experiment/generative/scores.csv) · [ChEMBL 대조](experiment/generative/novelty.csv) | 네 출발점 각 256회에서는 통과 골격 99개 중 42개가 ChEMBL과 기존 단일 출발점의 전체 생성물 양쪽에 없었다. 네 외부 표본에서도 202개 중 102개가 양쪽에 없었다. 비교 목록에서의 골격 확장은 유지된다. 화학 문헌 전체의 신규성과 실제 활성은 별도 질문이다. [네 출발점별 생성 행](experiment/generative/seed_sensitivity/draws.csv.gz) · [외부 표본 집계](experiment/external_libraries/added_coverage.csv) |
| 그림 5·6 · 첫 후보 | **CHEMBL4575765**는 RF 정렬에서 고정 2/996, 중앙값 1/1,048로 두 상위 3개 목록에 공통이다. 세 후보의 최대 예측 활성 차이 0.023 pIC₅₀는 RF 시험 MAE 0.981보다 작다. [후보별 판정](experiment/selection_audit/finalist_decisions.csv) · [ADMET 예측](experiment/admet_full/predictions.csv.gz) | RF가 선별한 24,962개를 Chemprop으로 정렬하면 243/996·309/1,048이다. Chemprop으로 선별과 정렬을 모두 하면 **245/668·421/930**이다. 학습 유사도 하한을 0.32로 높이면 후보(0.315)가 제외된다. [그림 6 원본](experiment/selection_audit/finalist_rank_comparison.png) · [전수 비교표](experiment/selection_audit/whole_library_model_comparison/comparison.csv) · [유사도 하한별 결과](experiment/selection_audit/priority_sensitivity.csv) |
| 그림 7 · 선택성 | CHEMBL4575765의 GlyT1−GlyT2 예측 차이는 RF +1.48, 단일작업 Chemprop +0.68, 다중작업 Chemprop +0.64 pIC₅₀다. [분자별 모델 예측](experiment/glyt2_selectivity/selectivity_scores.csv.gz) | 문헌 74쌍에서 기존 RF는 70쌍, 항상 GlyT1 우세로 답하면 69쌍을 맞혔다. 문헌을 한 편씩 보류한 RF는 69/74, GlyT2 우세는 **0/5**였다. 두 개발 자료와 모두 독립인 쌍은 0개이고, 양쪽 농도가 모두 확정된 쌍은 1개다. 후보의 실제 선택성은 미확인이다. [측정쌍·경계값](experiment/glyt2_selectivity/pair_checks.csv) · [문헌 보류 결과](experiment/glyt2_selectivity/pair_document_evaluation.csv) |
| 표 3 · 도킹 | 9J8D에서 GNINA의 기준 자세 RMSD 3.776 Å, 강약 대조군 AUROC 0.667(6개)이었다. 8WFJ에서 자세 오차는 1.520 Å로 목표 2 Å 이내였다. [9J8D 자세와 대조군](experiment/week3_docking/top_poses.csv) · [8WFJ 자세 검증](experiment/docking_8wfj/summary.json) | 8WFJ 대조군 4개에서 GNINA와 Vina 모두 AUROC 0.500, 짝 비교 1/2로 판별 기준 0.75에 미달했다. 9J8D 예비 후보는 5개, 8WFJ의 사전 검증 단계에서 추가한 후보는 0개였다. 이후 구조 대표성·선발 기준 비교·모델 순위 불일치를 위해 8WFJ 고유 후보 629개를 탐색했다. [629개 확대 근거](experiment/docking_selection_design/docking_history.md) · [대조군 점수](experiment/docking_engine_comparison/control_scores.csv) · [판정 기준](experiment/docking_8wfj/protocol.json) |
| 표 4 · 학습 유사도 0.30 | 원래 모델 학습에 사용하지 않은 보관 자료 183개로 실측과 예측을 대조했다. 두 인접 구간의 RF MAE는 119개에서 0.592, 29개에서 0.710이었다. [구간별 원자료](experiment/independent_glyt1_boundary/by_source_and_band.csv) | 양쪽에 자료가 있는 두 시험에서는 RF 평균 오차가 모두 하한 위에서 더 작았다. 각 구간의 출처 구성과 표본 수가 달라 적정 하한을 정하기 어렵다. [같은 시험끼리 비교한 그림](experiment/independent_glyt1_boundary/boundary_comparison.png) |
| 최종 후보의 측정 근거 | 최종 3개와 ESOL만 미달한 기존 외부 활성체 5개에서 AqSolDB 실측값과 ChEMBL 활동 기록을 대조했다. [용해도 실측 대조](experiment/solubility_evidence/README.md) | 8개 모두 해당 출처에서 실측 수용해도는 확인되지 않았다. 비교 활성체 5개의 GlyT1 흡수 IC₅₀는 모두 100 nM 미만이었다. |
| 후속 계산 · 용해도 선별 | ChEMBL에서 ESOL만 미달한 16,888개를 ADMET-AI로 재평가해 54개가 고정 다섯 조건을 통과했다. [분자별 판정과 후보 구조](experiment/solubility_evidence/chembl_rescue/README.md) | 골격당 3개 제한 후 996→1,032개 분자, 749→772개 골격이었다. 최종 세 후보와 순서는 같고, 신규 분자의 최고 순위는 15위였다. |

**보고서 검산 범위.** 저장된 분자별 점수와 측정쌍에서 오차·활성 회수·골격 수·선택성 방향·대조군 AUROC를 다시 계산했다. 12개 민감도 조건은 분자별 RF·Chemprop·ADMET 예측을 결합해 새로 계산했다. 보고서의 전수 모델 추론, REINVENT 생성, ADMET 추론 및 도킹 탐색은 보존된 실험 기록을 사용했다. [원자료 재계산 결과](report/작성기록/핵심결론_원자료대조.json)

**그림 6의 전수 비교.** 두 모델의 저장된 활성 예측에서 선별을 다시 시작했다. Chemprop으로만 새로 선별된 445개의 ADMET을 직접 계산했다. Chemprop 활성 선별과 고정 ADMET 기준을 통과한 같은 1,028개에서 출발해 골격당 최대 3개를 남겼을 때, CHEMBL4575765는 RF 정렬에서 668개 중 2위, Chemprop 정렬에서 668개 중 245위였다. 두 최종 목록의 공통 분자는 622개였다. [조건별 결과표](experiment/selection_audit/whole_library_model_comparison/comparison.csv) · [입력 자료와 재실행 방법](experiment/selection_audit/whole_library_model_comparison/README.md)

두 모델이 각각 앞세운 CHEMBL4575765와 CHEMBL4545680의 사람 GlyT1 흡수 IC₅₀는 확인한 공개·과제 자료에서 미정이었다. 기존 시험 분자 중 같은 실험에서 두 모델이 반대로 정렬한 76쌍은 RF 40쌍, Chemprop 36쌍이 실측과 일치했다. [두 후보의 측정 기록과 실험별 대조](experiment/selection_audit/whole_library_model_comparison/paired_uptake/README.md)

**선택성 결론을 검증할 측정**은 CHEMBL4575765의 사람 GlyT1·GlyT2 글리신 흡수 IC₅₀를 같은 조건에서 비교하는 것이다. 두 농도가 있으면 세 모델이 일치한 방향이 실제로 유지되는지, 수송체 간 차이가 얼마나 되는지를 직접 판단할 수 있다.

2026년 12월 3일에 후보의 구조와 별칭까지 대조했다. ChEMBL과 PubChem에서 이 분자에 연결된 동일 실험 6건은 미생물 관련 백분율 결과였다. BindingDB가 사람 GlyT1·GlyT2에 대해 반환한 2,593개 측정 행과 과제의 문헌 대조 74쌍에서도 후보 구조가 발견되지 않았다. 후보의 두 흡수 IC₅₀와 실측 선택성 비율은 미정이다. [분자별 실측 대조와 입력표](experiment/glyt2_selectivity/lead_measurements/CHEMBL4575765_실측대조.xlsx) · [원자료별 구조 일치 집계](experiment/glyt2_selectivity/lead_measurements/measurement_review.json)

## 자료 찾기

| 찾는 자료 | 바로 열기 |
|---|---|
| 최종 후보 3개의 구조와 실험 우선순위 | [구조와 첫 측정 항목](experiment/selection_audit/finalist_decisions.png) · [후보별 활성·독성·선택성](experiment/selection_audit/finalist_decisions.csv) |
| 실험별 결과와 해석 | [실험 결과 기록](RESULTS.md) |
| 실험별 재실행·검산 명령 | [재현 방법](REPRODUCE.md) |
| ChEMBL 292만 개의 선별 과정과 실행 코드 | [전수 탐색 노트북](experiment/full_library/whole_release.ipynb) · [단계별 분자·골격 수](experiment/scaffold_quota/screening_funnel.csv) · [W13 과제 지침 대조](experiment/README.md#과제-지침-대조) |
| 보고서에 넣을 그림과 표 | [쪽별 자료 목록](report/README.md) · [그림 폴더](report/그림/) · [표 폴더](report/표/) |
| 완성된 보고서 | [PDF](report/EPP_GlyT1_가상스크리닝_보고서.pdf) · [Word](report/EPP_GlyT1_가상스크리닝_보고서.docx) (17쪽, 본문 11pt, `solar-pro4-260806` 작성) · [최종 원고 JSON](report/manuscript.json) · [최종 작성 기록](report/작성기록/최종제출본_SolarPro4_응답기록/) |
| 보고서를 새로 작성하거나 검산하는 방법 | [Solar Pro 4 보고서 작성 스킬](skill/epp-glyt1-report/SKILL.md) · [새 세션용 요청문과 Word 조판 방법](skill/epp-glyt1-report/references/production.md) |
| ADMET으로 후보를 줄인 결과 | [두 기준의 단계별 수](experiment/selection_audit/admet_scenario_counts.csv) · [기준별 상위 후보](experiment/selection_audit/admet_scenario_candidates.csv) · [단계별 감사 워크북](experiment/selection_audit/선별_단계_감사.xlsx) |
| 원자료·학습 모델·도킹·후속 실험 | [주제별 실험 폴더 안내](experiment/README.md) |
| 과제 항목별 진행 기록과 보고서 구성 | [로드맵](ROADMAP.md) |

## 선별 과정

![ChEMBL 37 전체 화합물 ID에서 최종 세 후보까지, 단계별 남은 화합물 수와 고유 골격 수](experiment/scaffold_quota/screening_funnel.png)

공식 구조 파일의 canonical SMILES 2,897,819개 중 **2,897,798개**에 두 모델이 모두 유한한 점수를 냈다(고유 Murcko 골격 863,127개). 기측정 구조와 중복을 제외한 외부 모분자는 2,595,427개(843,630개 골격)다.

**골격이 가장 많이 줄어든 조건은 학습 분자와의 유사도다.** 최근접 학습 분자와의 Tanimoto 유사도 ≥ 0.30을 적용하자 모분자는 2,528,290개 → 51,247개, 고유 골격은 817,679개 → 24,479개로 줄었다. 이어 분자량·지용성·극성·용해도 조건을 통과한 모분자 24,962개는 모두 Lipinski 위반이 1개 이하였다. 골격마다 최대 3개씩 보존하자 **16,697개 모분자와 11,891개 골격**이 남았고, 보존한 골격 중 11,882개는 학습 세트에 없었다. 이 안에서 사전에 정한 활성 순위로 세 후보를 골랐다. [골격별 상한 비교](experiment/scaffold_quota/counts.csv)

수업 지침처럼 전체 ID에서 Ro5와 골격 상한을 먼저 적용해도 결과를 확인했다. Ro5 통과 2,507,931개 ID 중 골격당 최대 3개를 남기면 1,160,257개 ID와 736,546개 골격이 보존된다. 그중 GlyT1 활성·유사도·물성 조건까지 통과한 대표 ID는 10,016개였고, 상위 3개는 본 분석과 일치했다. [선별 순서별 결과](experiment/scaffold_quota/README.md)

[단계별 집계표](experiment/scaffold_quota/screening_funnel.csv) · [전체 ID별 Lipinski 계산값·제외 이유](experiment/ro5_audit/id_ro5.csv.gz) · [전체 ID별 최종 판정](experiment/scaffold_quota/id_decisions.csv.gz) · [전체 ID 대조 기록](experiment/full_library/source_manifest.json)

## 왜 CHEMBL4575765를 먼저 검증하는가

![고정 ADMET 세 후보의 구조와 첫 측정 항목](experiment/selection_audit/finalist_decisions.png)

물성 통과 모분자 24,962개에 고정 ADMET 기준을 적용하자 1,571개가 남았다. 골격당 최대 세 개를 보존한 뒤 활성 예측값 순으로 세 후보를 골랐다. 이들의 최대 예측 활성 차이 0.023 pIC₅₀는 골격 단위 시험 오차 0.981보다 작았다. 실험 순서는 독성·용해도 기준을 바꿔도 후보가 유지되는지와 어떤 예측부터 확인해야 하는지를 고려해 정했다. [선별 수와 골격 수](experiment/selection_audit/admet_scenario_counts.csv) · [후보별 예측](experiment/selection_audit/admet_finalists.csv)

| 고정 기준 순위 | 후보 | 실험에서 확인할 점 |
|---|---|---|
| 2 | **CHEMBL4575765** | 중앙값 기준에서 1위에 올라 두 기준의 상위 세 목록에 모두 남았다. 사람 GlyT1·GlyT2에서 흡수 억제 IC₅₀를 같은 조건으로 비교한다. |
| 1 | CHEMBL4931612 | Ames 변이원성 예측 점수 0.497이 고정 기준 0.5에 가까워 변이원성을 확인할 필요가 있다. |
| 3 | CHEMBL3717903 | 중앙값 기준에서 CYP3A4 억제와 수용해도 조건을 벗어나 두 항목을 확인할 필요가 있다. |

같은 24,962개에서 활성 우선으로 고른 CHEMBL1314552, CHEMBL1336897, CHEMBL1317922는 서로 다른 골격으로 분류되지만 이미다졸-설포닐기와 피페리딘 고리를 공유한다. 세 분자의 약물유발 간손상 예측 점수가 모두 고정 기준 0.5를 넘었다. [활성 우선 후보별 원수치](experiment/candidate_comparison/candidates.csv) · [활성 우선 세 구조의 골격](experiment/scaffold_quota/scaffold_structures.pdf)

## 모델과 계산 범위

사람 GlyT1 측정값이 있는 구조 305개를 골격 단위로 학습 213 · 검증 46 · 시험 46개로 나눴다.

| 모델 | 역할 | 적용 범위 |
|---|---|---|
| 랜덤 포레스트 | **후보 순위 결정** (검증 MAE 0.781) | ChEMBL 2,897,798개 ID |
| Chemprop D-MPNN | 두 번째 활성 예측 (검증 MAE 0.786) | ChEMBL 2,897,798개 ID |
| ChemBERTa-2 · AttentiveFP · LightGBM | 같은 분할에서 표현 방식 비교 | 통과 모구조 24,962개 · 외부 특허 49개 |
| Chemprop 단일·다중작업 (GlyT2) | GlyT1/GlyT2 선택성 | 통과 모구조 24,962개 |
| ADMET-AI (41개 항목) | 약물성·독성 비교, 다섯 항목을 적용한 후속 후보 선발 | 통과 모구조 24,962개 + 비토퍼틴 |
| SCScore · RAscore | 합성 접근성 | ChEMBL·생성물·외부 라이브러리 25,685행 |
| REINVENT4 Mol2Mol | 시드 주변 구조 생성 | 2,048회 생성 → 고유 연결구조 1,490개 |
| GNINA · AutoDock Vina | 도킹 대조군 판별력 검증 | 초기 9J8D GNINA 후보 5개 · 8WFJ 후속 대조군 검증 후 추가 후보 0개 |

[표 1 · 모델 선택과 계산 범위 PDF](experiment/model_selection_summary/model_selection.pdf) · [평가 집단별 성능표](experiment/model_selection_summary/performance.csv) · [단계별 실행 기록](experiment/model_selection_summary/execution.csv)

## 탐색 범위를 넓힌 방법

- **REINVENT4** — CHEMBL1314552를 시드로 생성한 1,490개 중 482개가 원래 필터를 통과했고, 통과 골격 231개 중 **217개가 ChEMBL 37 미등재**였다. [대조표](experiment/generative/novelty_by_stage.csv) · [화학 공간](experiment/generative/chemical_space.png)
- **출발 구조에 따른 차이** — 같은 예산으로 최초 시드와 고정 ADMET 세 후보에서 각각 256회씩 생성했다. 중복을 제거한 합집합에서 선별을 통과한 골격은 99개였고, **42개는 ChEMBL 37과 기존 단일 시드 전체 생성물 양쪽에서 새로웠다.** [출발 구조별 집계](experiment/generative/seed_sensitivity/summary.csv)
- **외부 라이브러리 4종** — DrugBank 승인약물·COCONUT·Enamine·ZINC20에서 각각 33·24·85·98개 모구조가 통과했고, ChEMBL·생성물 양쪽에 없던 통과 골격 **102개**를 더했다. [비교 그림](experiment/external_libraries/library_comparison.png) · [추가 범위](experiment/external_libraries/added_coverage.csv)

## 한계

이 프로젝트에서 **작동하지 않은 것**도 그대로 기록한다.

- **회귀 성능.** 개발 세트의 문헌 15편을 한 편씩 제외해 평가하면 MAE가 학습 중앙값 0.907, RF 0.932, Chemprop 1.009다. 새 문헌의 pIC₅₀ 값을 맞히는 문제에서는 **상수 예측을 이기지 못했다.** 대신 상위 후보 선발 성능(농축계수·AUROC)으로 평가한다. [순위·분류 지표](experiment/metrics_ranking/ranking_summary.csv)
- **두 모델의 불일치.** 전체 2,897,798개 ID에서 RF와 Chemprop 예측값의 피어슨 상관은 **0.022**다. 순위는 사전에 정한 검증 MAE 기준으로 RF를 쓰고, Chemprop은 개별 후보 해석에만 쓴다.
- **도킹.** 8WFJ에서 실측 강·약 대조군 4개를 GNINA·Vina로 도킹한 결과 AUROC 0.50, 지정 짝 1/2 적중으로 사전 기준에 미달했다. 이 단계의 추가 후보 도킹은 0건이었다. 초기 9J8D에서는 후보 5개를 실제로 도킹했지만 자세 재현과 대조군 판별 기준을 충족하지 못해, 최종 선별에는 도킹 점수를 사용하지 않았다. [초기 9J8D 구조·점수](experiment/week3_docking/top_poses.csv) [사전 판정 기준](experiment/docking_8wfj/protocol.json) · [엔진 비교](experiment/docking_engine_comparison/comparison.png)
- **회수율.** 알려진 활성 70개를 ChEMBL 배경에 섞으면 RF 점수 상위 1%에서 19개(EF 27.12)를 회수하지만, 모든 필터와 골격 규칙까지 적용하면 실제 회수는 2개로 줄어든다. 선별 규칙이 활성 분자도 함께 떨어뜨린다. [농축 곡선](experiment/retrospective_enrichment/enrichment.png)

## 저장소 구조

제출 규격 핵심 3폴더는 다음과 같다.

```
experiment/   딥러닝·가상 스크리닝 계산 결과, 코드, 원자료 (주제별 안내: experiment/README.md)
skill/        Solar Pro 4 집필 지침(SKILL.md), 근거 자료(evidence.md), 검산·조판 스크립트
report/       최종 제출 보고서(PDF·DOCX, 17쪽·본문 11pt·solar-pro4-260806 작성), 도표 자산, 작성 기록
```

- **최종 제출 보고서**: [report/EPP_GlyT1_가상스크리닝_보고서.pdf](report/EPP_GlyT1_가상스크리닝_보고서.pdf) · [report/EPP_GlyT1_가상스크리닝_보고서.docx](report/EPP_GlyT1_가상스크리닝_보고서.docx) (17쪽, 본문 11pt, 10개 절, `solar-pro4-260806` 작성)
- 보조 등록본·문서: `.opencode/`·`.agents/`(에이전트 스킬 등록본, `skill/sync_registered.py` 동기화), `RESULTS.md`, `REPRODUCE.md`, `ROADMAP.md`

로컬 작업 폴더에서는 `기말과제/과제 설명/`에 과제 안내문 `딥러닝.txt`와 W13 실습 발표자료가 있고, `기말과제/`에 초기 인수인계 문서가 있다.

## 재현 빠른 시작

**보고서를 채점할 때**는 현재 17쪽 제출판(본문 11pt, `solar-pro4-260806` 작성)의 기록을 확인한 뒤 독립된 복제본에서 Solar Pro 4로 새 원고를 작성한다. 두 원고의 후보·단계별 수·도표를 원자료와 대조하는 절차는 [채점자 재현 안내](REPRODUCE.md#보고서-독립-재현)에 정리했다.

실험 노트북을 실행하려면 새 가상환경에서 아래 명령을 저장소 루트에 입력한다(설치에 Git 필요). 기본 설정은 저장된 집계표를 검산하고 그림을 다시 그린다. `rebuild=True`로 바꾸면 구조 파일 확인부터 점수화·선발·ADMET 예측까지 다시 실행한다.

```powershell
python -m pip install -r experiment/requirements.txt
python -m notebook experiment/full_library/whole_release.ipynb
```

실험별 재실행 명령과 환경 조건은 [재현 방법](REPRODUCE.md)에 정리했다.

## 데이터 출처

ChEMBL 원자료의 출처는 EMBL-EBI이며 이용 조건은 CC BY-SA 3.0이다. 가공 과정은 `experiment/`에 기록했다. [ChEMBL](https://www.ebi.ac.uk/chembl/) · [이용 조건](https://creativecommons.org/licenses/by-sa/3.0/)
