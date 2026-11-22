# 비토퍼틴과 다른 골격에서 사람 GlyT1 억제 후보 찾기

적혈구생성 프로토포르피린증(EPP)을 연구 배경으로, 사람 GlyT1의 글리신 흡수 억제 pIC₅₀를 예측하고 골격이 다른 후보를 추린 기말과제다. 실험 결과와 체크포인트를 함께 제공한다.

탐색 모집단은 **ChEMBL 37의 고유 화합물 ID 2,921,148개 전체**다. 공식 구조 파일에는 2,897,819개 ID의 canonical SMILES가 있다. 구조식이 없는 23,329개도 개별 ID 목록으로 보관해 전체 수와 대조했다. 같은 골격을 공유하는 분자, 입체이성질체, 염 등이 있어 ChEMBL ID 수와 고유 모분자·골격 수는 다르다. [전체 ID 대조 기록](experiment/full_library/source_manifest.json)

사람 GlyT1 측정값이 있는 구조 305개를 골격 단위로 학습 213개·검증 46개·시험 46개로 나눴다. 검증 MAE는 랜덤 포레스트 0.781, Chemprop D-MPNN 0.786이고 시험 MAE는 각각 0.981, 1.063 pIC₅₀였다. 전체 스크리닝은 두 모델을 모두 적용한다. 순위는 사전에 정한 검증 MAE 기준에 따라 랜덤 포레스트 예측값을 쓴다. Chemprop의 예측값과 학습 구조와의 거리는 개별 후보 해석에 함께 쓴다.

두 모델 모두 2,897,798개 ID에 유한한 점수를 냈다. 구조식이 있는 나머지 21개는 구조 해석 또는 표준화 단계에서 실패했다. 점수를 얻은 구조의 고유 Murcko 골격 그룹은 863,127개다. 비고리형 구조는 한 그룹으로 센다. 기측정 구조와 중복을 제외하고 화학적 선별 기준을 적용한 외부 모분자는 2,595,427개(843,630개 골격)였다. 모든 선발 기준을 통과한 모분자 24,962개에는 골격 11,891개가 있었고, 이 중 11,882개는 학습 화합물 213개에서 관찰되지 않았다.

골격별 대표 3개는 CHEMBL1314552, CHEMBL1336897, CHEMBL1317922다. 세 화합물은 서로 다른 골격으로 분류되고 모두 학습 세트에 없던 골격을 갖지만, 이미다졸-설포닐기와 피페리딘 고리를 공유한다. 랜덤 포레스트의 세 예측값 차이는 최대 0.08 pIC₅₀로, 시험 오차에 비해 작다. 전체 2,897,798개 ID에서 두 모델 예측값 간의 피어슨 상관계수는 0.022였다. [분자 간 지문 유사도](experiment/full_library/selection/representative_similarity.csv) · [두 모델의 예측 비교](experiment/full_library/selection/model_coverage.json)

| 확인할 내용 | 파일 |
|---|---|
| 전체 ChEMBL 노트북 | [전수 탐색 재실행과 결과 확인](experiment/full_library/whole_release.ipynb) |
| 데이터 정제와 제외 사유 | [측정 → 화합물 → 골격](experiment/data/curation_flow.csv) · [실험별 판정](experiment/data/assay_audit.csv) · [측정별 판정](experiment/data/measurement_audit.csv) |
| 검증·시험 성능과 예측 원자료 | [성능표](experiment/model_results/metrics.csv) · [분할별 예측](experiment/model_results/predictions.csv) · [문헌 중복과 골격 수](experiment/model_results/split_context.csv) |
| 전수 계산 기록 | [랜덤 포레스트 결과](experiment/full_library/results/score_manifest.json) · [Chemprop 결과](experiment/full_library/chemprop_results/chemprop_manifest.json) · [모델별 계산 범위](experiment/full_library/selection/model_coverage.json) |
| 구조 다양성과 선발 | [골격별 집계](experiment/full_library/selection/scaffold_coverage.csv) · [선발 단계](experiment/full_library/selection/flow.csv) · [탈락 사유별 ID 수](experiment/full_library/selection/decision_counts.csv) |
| 개별 화합물 추적 | [전체 ID별 최종 판정](experiment/full_library/selection/id_decisions.csv.gz) · [공식 구조 목록과 점수 행 순서 대조](experiment/full_library/score_id_audit.json) · [원본 SMILES에서 두 모델 예측 재계산](experiment/full_library/selection/replay_audit.json) |
| 기측정 화합물 확인 | [실험 설명 검토](experiment/full_library/assay_review/reviewed_assays.csv) · [추가 제외 집계](experiment/full_library/selection/exclusion_review.json) · [최종 대표의 출처](experiment/full_library/selection/representative_provenance.json) |
| 후보 우선순위 | [대표 후보와 두 모델의 예측값](experiment/full_library/selection/representatives_all_models.csv) · [기준을 모두 통과한 구조](experiment/full_library/selection/qualified.csv.gz) |
| 구조·물성·시각화 | [구조 비교](experiment/full_library/figures/structures.png) · [구조 유사도와 예측 활성 분포](experiment/full_library/figures/external_screen.png) · [Caco-2 투과성 예측](experiment/full_library/selection/admet_profile.csv) |

## 재현

최초 상위 3개를 원자료로 추적했을 때 ChEMBL의 표적 ID와 실험 설명이 일치하지 않았다. 세 구조가 나온 특허 실험은 사람 GlyT1c 결합을 측정했다. `experiment/full_library/initial_review/`에는 이 중간 결과와 정정 근거가 있다. 전체 ChEMBL에서 GlyT1 관련 실험 설명을 다시 검색해 기존 표적 ID 바깥의 사람 GlyT1 측정 실험 11개를 확인했다. 그 참여 ID와 동일 모구조를 기측정 목록에 반영해 후보를 재선발했다. 모델·활성·유사도·물성 및 순위 기준은 처음 고정한 설정을 사용했다. 종이나 표적을 판정할 수 없는 기록은 검토표에서 구분한다. [원 특허 US9656955B2](https://patents.google.com/patent/US9656955B2/en)

실행 환경은 Python 3.14.6, CPU다. 새 가상환경에서 아래 명령을 저장소 루트에서 실행한다. 설치에 Git이 필요하다. 노트북의 기본 설정은 저장된 집계표의 합계를 검산하고 실제 전체 분포로 그림을 다시 그린다. `rebuild=True`로 바꾸면 공식 구조 파일 확인, 모델 점수화, 선발, ADMET 예측 및 재현성 검산을 다시 실행한다. 두 점수화 프로그램은 입력·모델과 체크섬이 일치하는 완료 묶음을 재사용한다.

```powershell
python -m pip install -r experiment/requirements.txt
python -m notebook experiment/full_library/whole_release.ipynb
```

이미 Jupyter를 별도 환경에서 실행 중이면 계산 환경의 Python 경로를 `GLYT1_PYTHON` 환경 변수에 지정할 수 있다. 이 컴퓨터에서는 수업용 `deep-learning/w10/.venv-admet/Scripts/python.exe`로 계산했다. 기준·모델 설정·시드는 [모델 평가 규칙](experiment/model_protocol.json)과 [선별 규칙](experiment/screening/protocol.json)에 있다.

전체 구조 파일을 내려받고 ID를 대조하는 명령은 `python experiment/full_library/fetch_source.py`다. 279 MiB의 원본 압축 파일은 공식 배포처에서 복원할 수 있다. [공식 구조 파일과 체크섬](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/) · [전체 탐색 규칙](experiment/full_library/selection_protocol.json)

학습·평가 과정을 재실행하려면 [모델 학습 및 예비 실험 노트북](experiment/glyt1_screen.ipynb)을 사용한다. 이 노트북 후반과 `experiment/screening/`은 외부 구조 2,165개를 사용한 초기 실험 기록이다. 전수 실험의 외부 예측값과 판정은 `experiment/full_library/`에 있다. [학습 자료 출처](experiment/data/raw/glyt1_manifest.json)

ChEMBL 원자료와 표준화·선별한 ChEMBL 데이터의 출처는 EMBL-EBI이며 데이터 이용 조건은 CC BY-SA 3.0이다. 데이터 가공 과정은 `experiment/`에 기록했다. [ChEMBL](https://www.ebi.ac.uk/chembl/) · [데이터 이용 조건](https://creativecommons.org/licenses/by-sa/3.0/)
