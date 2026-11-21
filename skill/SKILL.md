---
name: report-glyt1-screen
description: Solar Pro4가 이 저장소의 사람 GlyT1 가상 스크리닝 결과와 원자료를 대조하여 기말과제용 한국어 DOCX 보고서를 작성하거나 다시 생성할 때 사용한다.
---

# 사람 GlyT1 가상 스크리닝 보고서 작성

독자는 신약 탐색을 배우는 학생과 실험을 재현할 교수다. 비토퍼틴과 구조가 다른 분자를 왜 골랐고 그 분자의 예측을 어디까지 믿을 수 있는지 설명한다. 최종 제목·본문·그림 설명은 Solar Pro4가 작성한다. 아래에서 `experiment/`로 시작하는 경로는 저장소 루트 기준이다. `model_results/`는 `experiment/model_results/`를 뜻하고, 파일명만 쓴 경우에는 같은 행에서 마지막으로 명시한 파일의 폴더를 따른다. 생성 스크립트를 쓰면 표의 입력값과 작성 지침이 함께 전달된다.

## 질환과 연구 질문

EPP에서는 프로토포르피린 IX(PPIX)가 축적되어 햇빛 노출 뒤 심한 광독성 통증이 생길 수 있다. GlyT1(SLC6A9)은 적혈구 전구세포에 헴 합성 기질인 글리신을 공급한다. 비토퍼틴이 적혈구계 모델에서 PPIX 생성을 줄인 전임상 근거와, EPP/XLP 환자를 포함한 공개 2상 BEACON에서 PPIX 변화를 조사한 근거를 구별한다. 이 프로젝트가 예측한 값은 사람 GlyT1의 세포 글리신 흡수 억제 pIC₅₀다. 환자 효능·통증 감소·안전성은 별도 검증이 필요하다. [표적 ChEMBL2337](https://www.ebi.ac.uk/chembl/explore/target/CHEMBL2337) · [Ducamp 등, 전임상 연구](https://doi.org/10.1172/JCI181875) · [Ross 등, BEACON](https://doi.org/10.1093/ced/llag002)

## 실험 근거를 읽는 순서

| 보고서에서 답할 질문 | 결과 파일과 사용할 열 |
|---|---|
| 측정 건수가 왜 줄었는가? | `experiment/data/curation_flow.csv`의 `stage, unit, count`와 `curation_summary.json`의 릴리스·조회일을 사용한다. `exclusions.csv`의 `first_exclusion_records`는 사유가 배타적이고 `all_flagged_records`는 한 행이 중복될 수 있다. `measurement_audit.csv`, `assay_audit.csv`에서 개별 기록을 확인한다. |
| 한 분자는 어떤 활성을 갖는가? | `experiment/data/curated.csv`의 `smiles, pIC50, scaffold, assay_id, document_id, n_measurements`를 확인한다. pIC₅₀ = 9 − log₁₀(IC₅₀[nM]). 서로 다른 assay·문헌에 걸친 동일 구조를 제외하고, 같은 조건의 반복에서는 pIC₅₀ 중앙값을 썼다. |
| 왜 이 모델로 순위를 정했는가? | `experiment/model_protocol.json`, `model_results/selection.json`, `model_results/metrics.csv`의 `split, model, n, MAE, RMSE`를 쓴다. 분자 국소 환경을 표현하는 Morgan 지문과 랜덤 포레스트, 방향성 결합을 따라 표현을 학습하는 Chemprop, 학습 중앙값 기준을 같은 분할에서 비교한다. 작은 학습 규모와 CPU 예산에서 두 모델을 실행한 이유를 한 문장으로 설명한다. [Chemprop 모델 문서](https://chemprop.readthedocs.io/en/latest/tutorial/python/models/message_passing.html) |
| 평가의 범위는 어디까지인가? | `experiment/model_results/split_counts.csv`와 `leakage_checks.csv`로 분자·골격 수와 중복을 확인한다. `split_context.csv`의 `largest_scaffold_molecules, documents, documents_also_in_train`을 읽는다. 골격 분리 후에도 시험 문헌이 학습과 겹친다. 모델 선택은 검증 MAE로만 했고 시험 MAE는 선택 후 성능이다. |
| 어떤 단계에서 후보가 가장 많이 줄었는가? | `experiment/screening/protocol.json`의 사전 규칙과 `flow.csv`의 `stage, count, unit`을 사용한다. 출발 목록은 ChEMBL의 max_phase=4 저분자와 사람 GlyT2에 기록된 구조의 합집합이다. GlyT2 쪽은 유사 표적의 화학 공간을 탐색하기 위한 입력이므로 선택성을 주장할 근거가 없다. `library_audit.csv`의 `disposition`과 `scored.csv`의 `decision, failed_property_rules`로 탈락 사유를 확인한다. |
| 비토퍼틴과 무엇이 다르고 얼마나 믿을 만한가? | `experiment/screening/representatives.csv`의 `rank, molecule_id, predicted_pIC50, bitopertin_similarity, nearest_train_similarity, nearest_train_id, scaffold, logP, esol_logS`와 `reference.csv`를 쓴다. 첫 유사도는 비토퍼틴과의 구조 차이, 둘째는 학습 화학 공간의 근접도를 나타낸다. 예측 오차에 비해 작은 순위 차이에 우열의 의미를 부여하지 않는다. |
| 어떤 구조 차이가 실제로 보이는가? | `experiment/figures/structure_features.csv`의 분자식·방향족 고리 수·아마이드·에터 등 작용기 수와 구조 그림을 대조한다. 대표마다 확인되는 구조 차이를 하나씩 고른다. 가장 가까운 학습 분자와의 유사도에 한계를 한 문장 덧붙인다. 구조가 다르다는 사실에서 신규성·약효·결합 자세를 추론하지 않는다. |
| 물성·흡수는 어떻게 해석하는가? | `logP`는 RDKit 계산값, `esol_logS`는 Walters의 RDKit ESOL 재적합식으로 구한 log₁₀(mol/L) 추정치다. `experiment/screening/admet_profile.csv`의 `Caco2_Wang`은 비토퍼틴·대표 후보에 대한 ADMET-AI의 Caco-2 투과성 예측이다. `admet_metadata.json`의 원래 로그 척도로 상대적 경향만 기술한다. 이 값은 선발 후 보완 지표다. [ESOL 구현](https://github.com/PatWalters/solubility/blob/master/esol.py) · [ADMET-AI 모델](https://github.com/swansonk14/admet_ai) |

## 지면과 표기

- 본문은 한국어 11pt로 작성한다. 최대 20쪽이며 제목만 담은 표지와 목차는 생략한다. 3~5쪽 안에서 질환·표적과 데이터 정제, 모델 비교, 외부 탐색과 대표 구조, 해석의 한계 순서로 이어간다.
- 모델 비교 표 가까이에 `experiment/figures/heldout_predictions.png`를 놓고 대각선과 시험 표본 수의 의미를 설명한다. 그림의 원자료는 `experiment/model_results/predictions.csv`의 시험 행이다.
- ChEMBL 37 결과에서 활성 기준은 외부 구조 대부분을 통과시켰다. 어느 조건이 실제로 후보를 좁혔는지 단계별 수로 보여준다. 산점도 범례는 학습 유사도 단독 통과 수를 표시하고, 흐름표는 앞 단계까지 통과한 누적 수를 표시한다.
- `experiment/figures/external_screen.png`에서는 가로축의 비토퍼틴 유사도, 세로축의 예측 활성, 색이 나타내는 최근접 학습 구조 기준을 구별한다. 원자료는 `experiment/screening/scored.csv`다. 후보 표에 대표 ID와 두 유사도를 함께 둔다.
- `experiment/figures/structures.png`는 비토퍼틴과 최종 대표를 비교하는 데 쓴다. 0개가 통과하면 탈락 단계와 기준을 설명하고 기준 약물만 표시한다.
- MAE는 검증 모델 선택의 작은 차이가 보이게 소수점 셋째 자리, 후보의 예측 pIC₅₀·유사도·logP·logS·Caco-2 값은 둘째 자리까지 표기한다. 기준 적용과 순위는 원래 정밀도를 따른다. ChEMBL ID는 원문 대문자와 숫자를 그대로 쓴다. 도킹·구조 생성 등 실행되지 않은 방법은 결과 목록에서 제외한다.
- 독립 시험 화합물의 오차와 외부 후보의 미확인 활성을 구분한다. 예측 결과를 확인할 다음 실험을 한 문장으로 제시할 수 있다. 표의 모든 수치를 본문에서 반복하지 않는다.
- 각 후보의 근거를 비교할 때에는 흡수 예측보다 학습 근접도를 먼저 본다. CHEMBL4522455의 `nearest_train_id`를 `experiment/data/curated.csv`에서 찾아 SMILES를 나란히 읽으면 에틸설포닐기와 프로필설포닐기의 탄소 하나 차이를 확인할 수 있다. CHEMBL1719는 염산염 원천 ID이고 계산과 그림에 사용한 구조는 표준화한 모분자다. 선발에 쓴 용해도 하한은 기준 약물의 ESOL 추정치도 배제할 정도의 작업 가정이다.
- 최종 DOCX 또는 PDF는 `report/`에 둔다. 그림·표·본문의 ID와 수치가 같은 원본 행에 대응하는지 확인한다. 문체나 구성을 바꿀 때는 이 지침을 수정하고 Solar Pro4로 다시 생성한다.
