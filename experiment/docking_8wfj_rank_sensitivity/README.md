# 선발 기준에 따라 달라지는 GlyT1 후보의 도킹

**8WFJ에 새로 도킹한 7개 중 후속 기능시험에서 CHEMBL4575765와 함께 비교할 후보는 CHEMBL151463이다.** 두 ADMET 조건을 모두 통과했고, 고정 ADMET·Chemprop 선발 3위이면서 비교한 10개 중 CNNaffinity 2위였다. 도킹 1위 CHEMBL2356493은 예측 간손상 점수가 고정 문턱을 넘었다. [10개 후보의 선발 순위와 도킹 점수 그림](candidate_comparison.png) · [후보별 전체 수치](candidate_scores.csv)

ADMET 문턱이나 활성 예측 모델을 바꾸면 실험 우선순위에 어떤 분자가 새로 들어오는가? 기존 구조 탐색에서는 24,962개 모분자를 대표하는 579개를 도킹했다. 이번에는 같은 24,962개에서 네 가지 선발 조건 중 하나라도 3위 안에 든 분자를 모두 비교한다. 12개 순위 자리를 채운 분자는 10개였다. 579개 패널과 겹치는 분자는 없었고, 고정 ADMET·RF의 세 분자는 별도로 도킹한 원본 자세가 있었다. 나머지 7개를 새로 계산하기로 했다. [조건별 순위 원본](../selection_audit/priority_sensitivity.csv) · [12개 순위 자리와 도킹 출처](membership.csv)

| ADMET 조건 | 최종 순위를 정한 모델 | 1위 | 2위 | 3위 |
|---|---|---|---|---|
| 고정값 | RF | CHEMBL4931612 | CHEMBL4575765 | CHEMBL3717903 |
| 중앙값 | RF | CHEMBL4575765 | CHEMBL4520803 | CHEMBL2356493 |
| 고정값 | Chemprop | CHEMBL4545680 | CHEMBL4558027 | CHEMBL151463 |
| 중앙값 | Chemprop | CHEMBL4991028 | CHEMBL86546 | CHEMBL4545680 |

네 조건은 같은 RF 활성 예측 문턱을 통과한 모분자에서 출발한다. 학습 분자와의 최근접 지문 유사도 하한을 0.30으로 유지하고, 각 조건의 예측 pIC₅₀ 순으로 같은 Murcko 골격에서 최대 3개를 남겼다. 고정 ADMET 조건은 1,571개가 통과해 골격 상한 적용 후 996개가 남았다. 중앙값 조건에서는 각각 1,785개와 1,048개였다. '중앙값'은 약물유발 간손상(DILI) 등 각 ADMET 항목의 예측값을 24,962개 집단의 중앙값과 비교한다는 뜻이다. [ADMET 기준값](../selection_audit/admet_gate.json) · [두 모델의 분자별 순위](../selection_audit/whole_library_model_comparison/parents.csv.gz)

## 도킹 결과

2026년 12월 5일 19시 46분부터 20시 14분까지(한국시간) 4개 분자를 병렬로 계산했다. 7개가 첫 시도에 모두 완료되어 70개 자세를 얻었다. 기존 3개의 30개 자세와 합쳐 10개 분자, 5개 골격, 100개 자세를 로그와 대조했다. 탐색 상자를 0.01 Å 넘게 벗어난 자세는 0개였다. GNINA가 저장한 SDF의 차원 표기는 2D였지만 실제 좌표에는 Z값이 있어 RDKit이 3차원으로 읽었다. [신규 실행 기록](gnina_runs.json) · [기존 3개 실행 기록](../docking_8wfj_admet_finalists/gnina_runs.json) · [자세별 점수](pose_scores.csv) · [검산 결과](summary.json)

| CNNaffinity 순위 | 후보 | CNNaffinity | CNNscore | 고정 ADMET | 중앙값 ADMET |
|---:|---|---:|---:|---|---|
| 1 | CHEMBL2356493 | 6.374 | 0.700 | 간손상에서 탈락 | 통과 |
| 2 | CHEMBL151463 | 5.964 | 0.896 | 통과 | 통과 |
| 3 | CHEMBL4575765 | 5.776 | 0.854 | 통과 | 통과 |
| 4 | CHEMBL3717903 | 5.749 | 0.759 | 통과 | CYP3A4 억제·수용해도에서 탈락 |
| 5 | CHEMBL4520803 | 5.575 | 0.888 | 통과 | 통과 |
| 6 | CHEMBL4991028 | 5.523 | 0.799 | 간손상에서 탈락 | 통과 |
| 7 | CHEMBL4931612 | 5.387 | 0.585 | 통과 | Ames 변이원성에서 탈락 |
| 8 | CHEMBL4545680 | 5.325 | 0.869 | 통과 | 통과 |
| 9 | CHEMBL86546 | 5.202 | 0.851 | 간손상에서 탈락 | 통과 |
| 10 | CHEMBL4558027 | 4.418 | 0.755 | 통과 | 통과 |

CHEMBL2356493의 DILI 예측 점수는 0.6824였다. 고정 문턱 0.5000은 넘었고, 중앙값 문턱 0.6947은 통과했다. CHEMBL151463은 고정 ADMET 통과 그룹에서 도킹 점수가 가장 높았다. 이 분자의 CNNaffinity는 기존 첫 실험 후보 CHEMBL4575765보다 0.189 높다. CHEMBL4575765는 고정·중앙값 조건의 RF 선발에서 각각 2위와 1위였다. 두 분자의 실제 활성 순서와 점수 차이의 의미는 같은 사람 GlyT1 흡수 억제 시험에서 비교할 수 있다. [분자별 ADMET 원값](../selection_audit/admet_scenario_decisions.csv.gz) · [선발·도킹 점수](candidate_scores.csv)

## 도킹 조건과 점수 읽는 법

사람 GlyT1 구조 8WFJ에서 기준 리간드 ALX-5407이 결합한 위치를 중심으로 한 변 24 Å의 상자를 탐색했다. GNINA v1.1의 난수 시드 20261122, exhaustiveness 8, 단일 CNN 재채점과 CPU 2개를 분자마다 똑같이 적용했다. 각 분자에서 CNNscore가 가장 높은 자세를 한 개 고르고, 그 자세의 CNNaffinity를 비교한다. CNNscore는 자세에 대한 모델 점수이고 CNNaffinity는 해당 자세에서 예측한 친화도 점수다. [공통 도킹 설정](../docking_8wfj/protocol.json)

입력 구조는 RDKit 2026.03.6에서 ETKDGv3로 하나씩 생성하고 MMFF94s로 최적화했다. ChEMBL 원자료의 입체중심 하나가 미지정인 CHEMBL2356493, CHEMBL4520803, CHEMBL4545680은 이번 입력에서 각각 S, S, R로 구현됐다. 이 세 점수는 계산에 사용한 입체형에 해당한다. [원본·입력 입체형과 파일 해시](selection.json)

같은 수용체에서 기준 리간드를 재도킹한 자세는 실험 자세와 RMSD 1.52 Å로 겹쳤다. 강·약 활성 대조군 4개의 AUROC는 0.50이었고, 짝지은 두 쌍 중 한 쌍에서 강활성 분자에 더 높은 점수가 나왔다. 후보의 도킹 점수는 결합 자세를 비교하는 자료로 사용한다. 실제 억제 효능은 사람 GlyT1 기능시험에서 확인해야 한다. [기준 리간드와 기능 대조군 결과](../docking_8wfj/summary.json)

## 재현

저장소 루트에서 다음 명령을 실행한다. 입력 재생성에는 위 RDKit 버전이, 도킹에는 기존 8WFJ 실험에 사용한 Windows용 QEMU와 GNINA 실행 환경이 필요하다. 저장된 자세와 로그 검산은 `summarize.py`, 그림 재생성은 `figure_scores.py`로 실행한다.

```powershell
python experiment/docking_8wfj_rank_sensitivity/prepare_inputs.py
python experiment/docking_8wfj_rank_sensitivity/launch.py --foreground --workers 4 --ram-mb 2304
python experiment/docking_8wfj_rank_sensitivity/summarize.py
python experiment/docking_8wfj_rank_sensitivity/figure_scores.py
```
