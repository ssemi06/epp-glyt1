# 절별 질문과 원자료

도판 번호는 제출판 순서다. 수치와 후보 순위는 실험 파일에서 확인한다.

| 절 | 도표 | 출처와 해석 |
|---|---|---|
| 1 | 표 1 | 표적과 대안 구조, 환자 세포와 임상 근거를 연결한다. 첫 문단에 첫 실험 후보와 고정 기준 2위·중앙값 기준 1위의 의미를 설명한다. |
| 2 | 그림 1·2 | `experiment/model_selection_summary/performance.csv`, `experiment/model_comparison/paired_mae.csv`, `execution.csv`, `unused.csv`. 서로 다른 분할의 오차, 실제 적용 범위 및 자원에 따른 결정을 구분한다. |
| 3 | 그림 3 | `experiment/scaffold_quota/screening_funnel.csv`와 `experiment/selection_audit/admet_scenario_counts.csv`. 분자·골격 수 및 두 선발 경로를 추적한다. |
| 4 | 그림 4·표 2 | 외부 라이브러리별 통과 골격과 기존 비교군 양쪽에 없는 골격, 선별 전 모분자 1,000개당 기대 골격. 표는 네 출발점의 동일 횟수 보조실험이다. |
| 5 | 그림 5·6 | 두 선발군의 전체 구조, 고정 ADMET 세 후보의 부분구조와 측정 우선순위. `experiment/selection_audit/finalist_decisions.csv`. |
| 6 | 그림 7 | `experiment/selection_audit/finalist_decisions.csv`와 `experiment/glyt2_selectivity/summary.json`. 선택성 그림의 개별 후보는 고정 ADMET 세 후보, 문헌 대조쌍은 별도 집단이다. |
| 7 | 표 3 | 두 수용체의 기준 자세와 강약 판별력을 구별한다. |

## 1. 왜 FECH 결핍형 EPP에서 GlyT1인가?

**이 연구가 무엇을 찾는지 1절에 반드시 쓴다: 비토퍼틴과 다른 골격의 사람 GlyT1 억제 후보다.** 기존 약과 골격이 달라야 하는 이유를 밝히지 않으면 3절의 비토퍼틴 비유사 조건이 근거 없이 보인다. 표적을 고른 인과도 끊지 않는다. 글리신이 헴 합성의 출발 물질이고 → GlyT1이 그 글리신을 세포로 들여보내며 → GlyT1을 억제하면 글리신 공급이 줄어 PPIX 축적이 줄어든다는 사슬을 한 문장 안에서 잇는다. 표에 FECH 구조를 함께 싣는다면 그것이 검토만 하고 쓰지 않은 대안 표적임을 같은 쪽에서 밝히고, 변이형 구조라면 변이명도 함께 적는다. FECH 기능 저하와 프로토포르피린 IX(PPIX) 축적에서 시작한다. 표적 후보는 글리신 흡수를 억제하는 GlyT1과 헴 합성 기능을 회복시키는 FECH다. 비토퍼틴의 환자 유래 적혈모세포 연구, 무작위 위약 대조 연구에서 평가한 전혈 유리 PPIX, 사용 가능한 사람 글리신 흡수 IC₅₀ 자료를 연결해 GlyT1 선택 이유를 쓴다. 비토퍼틴의 관찰 결과와 이번 연구가 예측한 후보별 활성을 별도 문장에 둔다. [표적 비교와 PDB](../../../experiment/target_selection/README.md) · [학습 자료 정제](../../../experiment/data/curation_summary.json) · [세포 연구](https://pubmed.ncbi.nlm.nih.gov/40663422/) · [AURORA 연구](https://pubmed.ncbi.nlm.nih.gov/41390126/)

## 2. 어떤 모델이 어떤 결정을 했는가?

모델 오차 그림을 인용해 RF를 선택한 사전 규칙과 불확실성을 설명한다. 같은 검증 세트의 골격을 단위로 짝지어 재표집한 95% 구간은 고정된 모델에 대한 탐색적 비교다. 검증에서 Chemprop−RF 오차 차이는 +0.005이고 구간은 −0.068~+0.141이다. 활성은 사람 GlyT1 글리신 흡수 억제 pIC₅₀(−log₁₀[IC₅₀/M])다. 305개 구조를 Murcko 골격 단위로 213/46/46개로 나눴다. RF와 Chemprop의 검증 MAE는 0.781/0.786, 시험 MAE는 0.981/1.063이다. 순위 모델은 검증 오차를 기준으로 확정했다. 문헌 제외 평가 15편·259개에서 전체 분자를 합산한 MAE는 학습 중앙값 0.907, RF 0.932, Chemprop 1.009다. `document_macro_mae`는 문헌별 동일 비중의 별도 값이므로 열 이름을 확인한다. [선택 규칙](../../../experiment/model_protocol.json) · [모델 오차](../../../experiment/model_selection_summary/performance.csv) · [분할 누출 점검](../../../experiment/model_results/leakage_checks.csv)

계산 범위를 설명할 때 RF·Chemprop 전수 적용, 물성 통과군과 기준물질의 ADMET-AI, 소규모 대조군의 GNINA, 추가 구조 생성의 REINVENT4를 구분한다. 버전과 환경은 실제 실행 기록이 가리키는 manifest와 패키지 버전을 확인한다. RF·Chemprop의 전수 CPU 시간은 표본에서 추정했다. 병렬 처리의 경과시간은 같은 표본에서 직접 측정한 값끼리 비교한다. [실행 범위·시간 종류·원본 경로](../../../experiment/model_selection_summary/execution.csv) · [분석 환경](../../../experiment/requirements.txt) · [병렬화 실측](../../../experiment/parallel_benchmark/runs.csv)

## 3. 292만 개 중 어디서 골격을 가장 많이 잃었는가?

등록 ID 2,921,148개에서 점수를 받은 2,897,798개로 줄어든 이유(구조식 없음 23,329개, 구조 해석·표준화 실패 21개)를 처음 그 수가 나올 때 한 번 밝힌다. 설명 없이 수가 바뀌면 독자가 따라가지 못한다. `screening_funnel.csv`의 `stage`, `unit`, `count`, `scaffold_groups`를 함께 읽는다. 전체 2,921,148개 ID 중 구조 보유 2,897,819개, 두 모델 점수 보유 2,897,798개(골격 863,127개)다. 중복 등을 제거한 외부 모분자 2,595,427개부터 집계 단위가 바뀐다. 학습 분자 최근접 유사도 ≥0.30에서 모분자 2,528,290→51,247개, 골격 817,679→24,479개로 줄었다. 물성과 Lipinski 규칙을 통과한 모분자 24,962개에는 골격 11,891개가 있다. 11,882개는 **학습 세트 기준** 신규 골격이다. [단계별 수](../../../experiment/scaffold_quota/screening_funnel.csv) · [전수 모집단 출처](../../../experiment/full_library/source_manifest.json) · [원래 선별 기준](../../../experiment/full_library/selection_protocol.json)

여기서 두 갈래를 그린다. 활성 우선 선발의 초기 기록(`archived_cap1`)은 골격마다 한 개씩 모분자 11,891개를 보존했다. W13 재분석(`ro5_cap3`)에서는 골격당 최대 3개로 늘려 16,697개를 보존했고 상위 세 ID가 같았다. 후속 고정 ADMET 분석은 모분자 24,962개에 다섯 조건을 먼저 적용해 1,571개를 통과시킨 뒤 골격당 최대 3개를 남겼다(996개 모분자·749개 골격). 마지막 세 자리의 순서는 동결한 RF 예측을 따른다. 기존 전수 선별 그림은 W13 활성 우선 갈래다. ADMET 경로를 함께 설명할 때에는 별도 표나 캡션을 붙인다. [골격 상한별 실측](../../../experiment/scaffold_quota/counts.csv) · [W13 상한 적용 코드](../../../experiment/scaffold_quota/compare.py) · [ADMET 시나리오 집계](../../../experiment/selection_audit/admet_scenario_counts.csv) · [선별 결정 워크북](../../../experiment/selection_audit/선별_단계_감사.xlsx)

## 4. ChEMBL 밖에서 어떤 골격을 추가했는가?

REINVENT4가 생성한 고유 모분자 1,490개 중 482개가 통과했고, 통과 골격 231개 중 217개는 ChEMBL 37에 없었다. DrugBank·COCONUT·Enamine·ZINC의 실제 사용 범위를 밝힌 뒤 `external_union/qualified` 행으로 합산한다. 통과한 고유 모분자 238개·골격 202개 중 102개 골격이 ChEMBL과 생성물 양쪽에 추가됐다. 라이브러리별 개수는 서로 중복될 수 있다. 외부 표집에 전체 ChEMBL의 ‘전수’ 표현을 옮기지 않는다. [생성 단계별 비교](../../../experiment/generative/novelty_by_stage.csv) · [출처·표집](../../../experiment/external_libraries/sources/sources_manifest.json) · [중복 제거 합집합](../../../experiment/external_libraries/added_coverage.csv)

[네 출발점 실험](../../../experiment/generative/seed_sensitivity/summary.csv)에서는 기존 활성 1위와 고정 ADMET 세 후보에서 각각 같은 시드와 규칙으로 256회씩 생성했다. 각 행에서 통과한 고유 골격을 센 다음 합집합의 중복도 제거했다. 마지막 열은 ChEMBL 37과 원래 2,048회 생성 전체 양쪽에 없던 통과 골격이다. 원래 단일 출발점의 217개나 외부 라이브러리의 102개와 단순 합산하지 않는다. 출발점에 따라 확장 폭이 달라짐을 설명한다.

## 5. 어느 세 분자를 왜 먼저 확인하는가?

원래 활성 우선 세 후보는 `scenario=ro5_cap3`에서 **CHEMBL1314552, CHEMBL1336897, CHEMBL1317922**다. 이 세 후보는 공통 부분구조를 가지며 고정 DILI 기준을 모두 벗어났다. 이 갈래의 구조, 선택성 및 분자별 검증 목적은 해당 후보 표에서 읽는다. [활성 순위](../../../experiment/scaffold_quota/representatives.csv) · [후보별 구조·측정 목적](../../../experiment/candidate_comparison/candidates.csv) · [단계별 ADMET 판정](../../../experiment/selection_audit/admet_scenario_decisions.csv.gz)

후속 우선 검증 제안에는 고정 기준 후보 구조 그림을 쓴다. hERG·AMES·DILI·CYP3A4 예측 점수는 각각 <0.5, 예측 수용해도 logS는 ≥−5다. [임계값과 사후 분석 정의](../../../experiment/selection_audit/admet_gate.json) · [구조 그림](../../../experiment/selection_audit/admet_finalists.png) · [구조·항목값·중앙값 판정](../../../experiment/selection_audit/admet_finalists.csv)

| 고정 기준 순위 | 그림에서 볼 구조와 항목 | 후속 측정에서 답할 질문 |
|---|---|---|
| 1 · CHEMBL4931612 | 두 고리를 포함하는 골격과 트리플루오로메틸 치환기. AMES 예측 0.497로 고정 경계에 가깝다. | 글리신 흡수 억제 활성과 함께 변이원성 예측을 확인할 수 있는가? |
| 2 · CHEMBL4575765 | 산소가 있는 융합 고리와 N-메틸피페리딘. 다섯 기준을 모두 모집단 중앙값으로 바꿔도 1위다. | 두 기준에서 공통으로 남은 후보가 실제 흡수 억제 활성을 보이는가? |
| 3 · CHEMBL3717903 | 산소가 있는 융합 고리와 가지 달린 알킬 사슬. 중앙값 적용 시 CYP3A4·수용해도에서 제외된다. | 수용해도와 대사효소 억제 측정이 예측상 약점을 확인하는가? |

**중앙값 기준을 처음 언급하기 전에 정의한다.** 고정 기준은 모든 항목에 0.5(용해도 −5)를 쓰고, 중앙값 기준은 같은 항목의 임계값을 통과 모분자 24,962개의 항목별 중앙값으로 바꾼 민감도 분석이다. 정의 없이 '중앙값 ADMET 1위'라고 쓰면 읽는 사람이 무엇과 비교한 순위인지 알 수 없다. 중앙값 기준에서는 1,785개 통과 후 1,048개 모분자·776개 골격을 보존했다. 고정 기준과 공통인 상위 후보는 CHEMBL4575765 하나다. 비교 시 반올림 전 값을 사용한다. 워크북의 ‘최종후보’ 시트는 활성 우선 세 후보, ‘ADMET_기준’ 시트는 고정·중앙값 선별 결과다. 구조 특징은 구조식에서, 값은 후보별 행에서 확인하고, 구조와 독성의 인과관계는 추론하지 않는다. [기준별 상위 후보](../../../experiment/selection_audit/admet_scenario_candidates.csv)

## 6–7. 선택성과 도킹으로 무엇을 말할 수 있는가?

9J8D의 기준 리간드 재도킹 오차는 3.776 Å로 허용치 2 Å를 넘었다. 이 구조로 계산한 탐색 분자 5개의 점수는 최종 순위에서 제외했다. 8WFJ에서 극저온 전자현미경 구조에 결합한 ALX-5407의 자세는 1.520 Å로 재현했지만, 강·약 활성 대조군 4개의 AUROC는 0.50이고 지정한 두 쌍 중 한 쌍을 맞혔다. 8WFJ 검증 단계(F-1)의 후속 후보는 0건이다. GNINA는 CNNscore로 대표 자세를 고르고 그 자세의 CNNaffinity로 대조군을 비교했다. [9J8D 결과](../../../experiment/week3_docking/summary.json) · [8WFJ 도킹 기준](../../../experiment/docking_8wfj/protocol.json) · [8WFJ 검증 결과](../../../experiment/docking_8wfj/summary.json)

별도 구조 탐색에서는 8WFJ로 67개를 도킹했다. 같은 모분자 24,962개에서 골격 다양성을 기준으로 고른 추가 512개를 합친 계획 규모가 579개다. 579개 중 고정 ADMET 기준 통과는 30개, 위반은 549개이며 고정 ADMET 최종 3개와의 교집합은 0개다. 집필 시 검산을 마친 실행 수와 계획 수를 따로 읽고, 표와 문장에서 0건의 범위를 F-1로 한정한다. 대표율은 가까운 구조가 있는 미선정 모분자의 비율이다. 실험 활성 회수율이나 미선정 분자의 예상 도킹 점수로 해석할 수 없다. [기존 탐색 67개](../../../experiment/docking_8wfj_67/README.md) · [확장 입력·실행 이력](../../../experiment/docking_8wfj_expanded/README.md) · [579개 ID별 ADMET 대조](../../../experiment/docking_8wfj_expanded/도킹_ADMET_대조.xlsx)

두 수용체를 다시 비교한 별도 실행에서 기록한 9J8D 값은 3.767 Å다. 9J8D 초기 후보 5개를 설명하는 문장에는 초기 실행의 3.776 Å를 쓴다.

**선택성은 이미 계산했으므로 결과를 본문에 보인다.** Δ는 pIC₅₀(GlyT1) − pIC₅₀(GlyT2)이고 양수가 GlyT1 쪽 우세를 뜻한다. 선택성 Δ를 낸 세 모델의 이름(단일작업 RF, 단일작업 Chemprop, 다중작업 Chemprop)을 본문에서 밝힌다. 그림 범례에만 두고 본문에 '3개 모델'이라고만 쓰지 않는다. 통과 구조 24,962개 중 단일작업 RF·단일작업 Chemprop·다중작업 Chemprop 세 예측의 Δ가 모두 양수인 구조는 20,473개, 모두 음수인 구조는 1개다. 첫 측정 대상 CHEMBL4575765의 RF·단일 Chemprop·다중 Chemprop Δ는 각각 +1.48, +0.68, +0.64이다. 이 후보의 최근접 학습 유사도는 0.315이고 선별 하한은 0.30이다. 모분자 전체에서 세 모델의 Δ 순위 간 Spearman 상관은 0.05~0.68이다. 방향이 일치해도 선택성의 크기를 확정할 수 없다.

실측 대조는 두 표적 IC₅₀ 쌍 74개(문헌 4편)이며 두 값이 모두 확정된 쌍은 1개, 나머지는 한쪽 한계값이다. 방향별 RF 적중은 GlyT1 우세 68/69, GlyT2 우세 2/5다. 전체로 합치면 70/74로 ‘항상 GlyT1 우세’ 69/74와 한 쌍 차이다. 우선 후보의 두 수송체 IC₅₀를 같은 조건에서 측정해 방향을 판단한다. [후보별 결과](../../../experiment/selection_audit/finalist_decisions.csv) · [실측 대조](../../../experiment/glyt2_selectivity/summary.json)

## 반례를 재현할 원자료

- 그림 1의 골격 시험에 포함된 문헌과 학습 문헌의 겹침은 `experiment/model_results/split_context.csv`의 test 행에 있다. 문헌을 하나씩 제외한 15편의 결과는 `experiment/feedback/document_predictions.csv`에서 분자별로 확인한다.
- 그림 3 하단은 `experiment/retrospective_enrichment/metrics_operational.csv`의 random/all/top_1pct를 사용한다. rf_score의 active_hits(19)와 scaffold_rf의 eligible_active(2)는 분모가 알려진 활성 70개로 같다. 배경 30,000개의 활성은 미상이다. 이 별도 시험은 골격당 대표 1개를 보존했다. 제출용 W13 선발은 골격당 최대 3개다.
- 그림 6의 순위표는 활성 선별 모델과 정렬 모델을 교차한다. pIC₅₀ 하한은 6.5, 최근접 학습 유사도 하한은 0.30이다. RF 선별의 24,962개와 Chemprop 선별의 20,603개에서 각각 골격당 3개 상한을 정렬 후 적용한다. 같은 고정 ADMET 기준을 통과한 Chemprop 선별 1,028개에서 두 최종 목록은 각각 668개이며 622개가 겹친다. 첫 후보는 RF 정렬 2위, Chemprop 정렬 245위다. Chemprop 선별군에서 중앙값을 다시 구하면 각각 1위와 421위(930개)다. RF 중앙값을 고정한 Chemprop 선별·정렬은 310/772다. 별도 사후 유사도 하한 0.32에서 첫 후보가 탈락한 근거는 기존 민감도 표에 있다. [전수 선별·정렬표](../../../experiment/selection_audit/whole_library_model_comparison/comparison.csv) · [대상군 교집합](../../../experiment/selection_audit/whole_library_model_comparison/audit.json) · [유사도 하한별 순위](../../../experiment/selection_audit/priority_sensitivity.csv)
- 그림 6 맨 아래의 183쌍은 시험 분자끼리 같은 사람 GlyT1 흡수 실험 ID에서 만든 쌍이다. 예측 순서가 반대인 76쌍에서 실측과 일치한 쪽은 RF 40쌍, Chemprop 36쌍이다. 한 실험이 54쌍을 차지하며 분자가 반복된다. CHEMBL4575765와 CHEMBL4545680의 예측 차이만큼 두 모델이 크게 엇갈린 대조쌍은 0개였다. 두 후보의 사람 GlyT1 글리신 흡수 IC₅₀는 확인한 공개·과제 자료에서 모두 미확인이다. [측정행별 실험 ID와 두 예측](../../../experiment/selection_audit/whole_library_model_comparison/paired_uptake/same_assay_pairs.csv) · [두 후보의 실측 대조](../../../experiment/selection_audit/whole_library_model_comparison/paired_uptake/measurement_review.json)
- 그림 7 하단은 `experiment/glyt2_selectivity/pair_checks.csv`와 `pair_document_evaluation.csv`에서 계산한다. 전체 74쌍 중 GlyT2 우세는 5쌍이다. 두 개발 자료에 모두 포함되지 않은 독립 쌍은 0개다.
