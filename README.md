# 비토퍼틴과 다른 골격에서 사람 GlyT1 억제 후보 찾기

적혈구생성 프로토포르피린증(EPP)을 연구 배경으로, 사람 GlyT1의 글리신 흡수 억제 pIC₅₀를 예측하고 골격이 다른 후보를 추린 기말과제다. 실험 결과와 체크포인트를 함께 제공한다.

ChEMBL 37의 사람 GlyT1 표적에서 정확한 nM 단위 IC₅₀ 700건을 정제해 모델 학습·검증·시험용 화합물 305개와 골격 113개를 확보했다. 외부 탐색 범위는 전체 2,921,148개 중 ChEMBL의 최고 개발 단계가 4인 저분자와 사람 GlyT2 측정 기록에 등장한 화합물로 한정했다. 이 두 조회에서 고유 ID 4,103개를 모았고, 표준화·중복 제거·기존 GlyT1 기록 제외 등을 거쳐 2,165개 구조에 활성을 예측했다.

딥러닝 모델 Chemprop과 랜덤 포레스트를 같은 골격 분할에서 비교했다. 검증 MAE가 근소하게 낮았던 랜덤 포레스트로 외부 구조의 순위를 정했다. 활성·구조·물성 조건을 모두 통과한 38개 구조에서 서로 다른 골격의 대표 3개를 선별했다. 랜덤 포레스트의 시험 MAE는 0.981 pIC₅₀였다.

| 확인할 내용 | 파일 |
|---|---|
| 계산 전체 재실행 | [Jupyter 노트북](experiment/glyt1_screen.ipynb) |
| 데이터 정제와 제외 사유 | [측정 → 화합물 → 골격](experiment/data/curation_flow.csv) · [실험별 판정](experiment/data/assay_audit.csv) · [측정별 판정](experiment/data/measurement_audit.csv) |
| 검증·시험 성능과 예측 원자료 | [성능표](experiment/model_results/metrics.csv) · [분할별 예측](experiment/model_results/predictions.csv) · [문헌 중복과 골격 수](experiment/model_results/split_context.csv) |
| 외부 후보와 선발 과정 | [대표 후보](experiment/screening/representatives.csv) · [모든 예측과 탈락 사유](experiment/screening/scored.csv) · [단계별 선발 수](experiment/screening/flow.csv) |
| 구조·물성·시각화 | [구조 비교](experiment/figures/structures.png) · [유사도와 예측 활성](experiment/figures/external_screen.png) · [Caco-2 보완 지표](experiment/screening/admet_profile.csv) |

## 재현

실행 환경은 Python 3.14.6, CPU다. 새 가상환경에서 아래 명령을 저장소 루트에서 실행한다. 설치에 Git이 필요하다. 노트북을 위에서 아래로 실행하면 동봉된 ChEMBL 스냅샷으로 정제, 학습·평가, 선발, ADMET 예측, 그림 생성이 이어진다. `retrain=False`로 바꾸면 동봉된 모델과 평가표를 사용한다.

```powershell
python -m pip install -r experiment/requirements.txt
python -m notebook experiment/glyt1_screen.ipynb
```

이미 Jupyter를 별도 환경에서 실행 중이면 계산 환경의 Python 경로를 `GLYT1_PYTHON` 환경 변수에 지정할 수 있다. 이 컴퓨터에서는 수업용 `deep-learning/w10/.venv-admet/Scripts/python.exe`로 계산했다. 기준·모델 설정·시드는 [모델 평가 규칙](experiment/model_protocol.json)과 [선별 규칙](experiment/screening/protocol.json)에 있다.

원천 자료를 다시 내려받는 명령은 `python experiment/fetch_glyt1.py --refresh`와 `python experiment/fetch_library.py --refresh`다. 기존 스냅샷의 릴리스·조회 URL·체크섬은 [표적 자료](experiment/data/raw/glyt1_manifest.json)와 [외부 후보 자료](experiment/screening/source_manifest.json)에 기록했다. ChEMBL 릴리스가 바뀌면 새 버전 사본에서 assay 설명을 다시 판정해야 한다.

ChEMBL 원자료와 표준화·선별한 ChEMBL 데이터의 출처는 EMBL-EBI이며 데이터 이용 조건은 CC BY-SA 3.0이다. 데이터 가공 과정은 `experiment/`에 기록했다. [ChEMBL](https://www.ebi.ac.uk/chembl/) · [데이터 이용 조건](https://creativecommons.org/licenses/by-sa/3.0/)
