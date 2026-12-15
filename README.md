# EPP·GlyT1 가상 스크리닝 및 말초 표적 목적 지향 설계

적혈구생성 프로토포르피린증(EPP)을 연구 배경으로, ChEMBL 37 전수 화합물(**2,921,148개 ID**)에서 비토퍼틴과 다른 골격의 사람 글리신 수송체 1(GlyT1, SLC6A9) 억제 후보를 선별하고 말초 표적 목적 지향 설계를 수행한 최종 과제 저장소다.

## 최종 제출 보고서

- **보고서 PDF / Word**: [report/EPP_GlyT1_가상스크리닝_보고서.pdf](report/EPP_GlyT1_가상스크리닝_보고서.pdf) · [report/EPP_GlyT1_가상스크리닝_보고서.docx](report/EPP_GlyT1_가상스크리닝_보고서.docx)
- **사양**: A4 **17쪽**, 본문 **11pt** (`맑은 고딕`), 10개 절, 그림 11개·표 4개, `authoring_model: solar-pro4-260806` (100% Solar Pro 4 작성)
- **최종 원고 및 응답 기록**: [report/manuscript.json](report/manuscript.json) · [report/작성기록/최종제출본_SolarPro4_응답기록/](report/작성기록/최종제출본_SolarPro4_응답기록/) · [report/작성기록/핵심결론_원자료대조.json](report/작성기록/핵심결론_원자료대조.json)

## 저장소 구조

제출 규격 3폴더(`experiment/`, `skill/`, `report/`)로 단순화해 구성했다.

```text
experiment/                         딥러닝·가상 스크리닝 계산 결과, 코드, 원자료 (세부 안내: experiment/README.md)
skill/epp-glyt1-report/             Solar Pro 4 집필 지침(SKILL.md), 근거 자료(references/evidence.md),
                                    근거 검산(scripts/check_evidence.py), DOCX 조판(scripts/render_docx.py)
report/                             최종 보고서(PDF·DOCX·manuscript.json), 도표 자산(그림/·표/),
                                    최종 응답 기록(작성기록/최종제출본_SolarPro4_응답기록/),
                                    자산·독립재현 검증 스크립트(collect_assets.py, generate_report.py,
                                    verify_submission.py, check_counterexamples.py, check_independent_run.py)
```

> **스크립트 위치 안내**: 근거 검산과 DOCX 조판 스크립트(`check_evidence.py`, `render_docx.py`)는 단일 스킬 폴더 `skill/epp-glyt1-report/scripts/`에 두었고, `report/` 하위의 자산 동기화·보고서 생성·제출 검증 스크립트(`collect_assets.py`, `generate_report.py`, `verify_submission.py`, `check_counterexamples.py`, `check_independent_run.py`)는 내부 상대경로 및 `SKILL.md` 호출 일관성을 유지하기 위해 `report/`에 그대로 유지했다.

## 핵심 결과 요약

| 항목 | 요약 |
|---|---|
| 표적 · 질환 | 사람 GlyT1 (SLC6A9) · FECH 결핍형 적혈구생성 프로토포르피린증 ([표적 비교](experiment/target_selection/README.md)) |
| 탐색 모집단 | ChEMBL 37 고유 ID **2,921,148개 전수** (두 모델 점수화 **2,897,798개**, 863,127 골격) · REINVENT4 생성 · 외부 라이브러리 4종 |
| 활성 예측 · 순위 | 랜덤 포레스트(순위 결정, 검증 MAE 0.781 · 시험 MAE 0.981) · Chemprop D-MPNN(교차 확인, 검증 MAE 0.786 · 시험 MAE 1.063) |
| 고정 ADMET 최종 3후보 | CHEMBL4931612(1위) · **CHEMBL4575765(2위, 최우선 검증 후보)** · CHEMBL3717903(3위) |
| 최우선 검증 후보 근거 | RF 정렬에서 고정 ADMET 2/996위 · 선별군 중앙값 ADMET 1/1,048위로 두 기준 상위 3개 교집합에 유일하게 잔존 ([후보 판정](experiment/selection_audit/finalist_decisions.csv)) |
| 실행 환경 | Python 3.14.6, **CPU 전용** |

### 절별 핵심 결론과 반례

| 도표 · 절 | 원자료에서 확인한 결론 | 기준선 · 반례 및 해석 |
|---|---|---|
| 표 1 · 1절 표적 | 환자 유래 세포와 AURORA 위약 대조시험에서 비토퍼틴이 PPIX를 낮춰 사람 GlyT1 표적 근거를 확인했다. | 후보 CHEMBL4575765의 PPIX 감소·임상 효능은 실측 전이다. |
| 그림 1·2 · 2절 모델 | 골격 분할 시험 MAE는 RF 0.981 · Chemprop 1.063 · 중앙값 1.590, 검증 차이(`Chemprop − RF`) +0.005 (95% CI −0.068~+0.141). | 문헌 15편 보류 평가 MAE는 중앙값 0.907, RF 0.932, Chemprop 1.009로 새 문헌 정확도 우위는 유보한다. |
| 그림 3 · 3절 전수 선별 | 2,897,798개 점수화 → 외부 모분자 2,595,427 → 물성·Ro5 통과 24,962 → 고정 ADMET 1,571 → 골격당 최대 3개 후 996개(749골격). | 유사도 하한(≥0.30)이 가장 많은 골격을 제거했고(97.97%), 활성 문턱 통과율은 97.4%(빈 지문 예측 6.798)였다. |
| 그림 4·표 2 · 4절 화학 공간 | REINVENT4 단일 시드 통과 골격 231개 중 217개, 4시드 99개 중 42개, 외부 4종 라이브러리 202개 중 102개가 추가 골격이었다. | 2차 확장 풀이며 1차 실측 패널은 전수 ADMET를 동일 조건으로 계산한 ChEMBL 통과군에서 선발했다. |
| 그림 5·6 · 5절 최종 후보 | **CHEMBL4575765**는 RF 선별·RF 정렬 2위, 중앙값 기준 1위. 세 후보 간 최대 활성 차 0.023 pIC₅₀ < 시험 MAE 0.981. | RF 선별·Chemprop 정렬 243/996위, Chemprop 선별·정렬 245/668위. 유사도 하한 0.32 상향 시 탈락(0.315). |
| 그림 7 · 6절 선택성 | CHEMBL4575765의 GlyT1−GlyT2 예측 차는 RF +1.48, 단일 Chemprop +0.68, 다중 Chemprop +0.64 pIC₅₀. | 문헌 74쌍에서 문헌 보류 RF의 GlyT2 우세 판별은 0/5이며 후보 실측 IC₅₀는 미확인이다. |
| 표 3 · 7절 도킹 | 8WFJ 기준 리간드 재도킹 RMSD는 GNINA 1.520 Å · Vina 1.45 Å로 기하 기준(≤2 Å) 충족. | 8WFJ 대조군 4개 AUROC 0.500(짝 비교 1/2)으로 판별 기준 0.75 미달. 629개 확대 도킹은 기하 관찰에 한정. |
| 그림 8·9·표 4 · 8절 자기 점검 | 라벨 500회 무작위화에서 시험 MAE는 두 모델 모두 치환 0/500(p = 0.002), 상위 1% 농축(EF 27.1×)은 RF만 유의(p = 0.006). | 90% 적합 예측구간 16개 전부 문턱 6.5를 가로지르며, Chemprop 순위상관(0.730)은 중원자수 기준선(0.776) 미만. |
| 그림 10 · 9절 질환 맥락 | 비토퍼틴(조현병, BBB 0.801)과 달리 EPP는 말초 표적 질환이다. BBB < 0.8 대안 풀 1위는 CHEMBL5005384(포기 활성 0.048 pIC₅₀). | 8·9절은 선언된 사후 분석으로 후보 순위를 재계산하지 않았다. 헴 경로 7효소 최종 후보 21행은 전부 등급 E(근거 부족). |
| 그림 11 · 10절 목적 지향 설계 | 3트랙 각 2,048회 생성에 사전 확정 6단계 엄격 기준 적용 결과 **0/2,048 세 번**(사후 완화 없음). | Track 1은 DILI(0.948), Track 2·3은 합성 복잡도 SCScore(>3.90)에서 병목 확인. 다목적 RL은 후속 과제. |

## 재현 및 검산 절차

### 1. 보고서 근거 · 도표 자산 · 최종 원고 검산 (API 키 불필요)

저장소 루트에서 아래 명령으로 원자료 집계, 도표 복사본 동기화, 최종 원고 JSON 감사를 즉시 검증한다.

```powershell
python -X utf8 skill/epp-glyt1-report/scripts/check_evidence.py
python -X utf8 report/collect_assets.py --check
python -X utf8 "report/작성기록/최종제출본_SolarPro4_응답기록/최종원고_검증.py"
```

### 2. Solar Pro 4 기반 보고서 독립 재현

`skill/epp-glyt1-report/SKILL.md`와 `references/evidence.md`를 기반으로 `solar-pro4-260806`으로 새 원고를 독립 생성할 수 있다. Upstage API 키를 환경 변수 `UPSTAGE_API_KEY`에 설정한 뒤 별도 출력 폴더를 지정해 실행한다(기존 최종 제출본 덮어쓰기 방지).

```powershell
python -m pip install requests python-docx==1.2.0 PyMuPDF
python -X utf8 report/generate_report.py generate --provider upstage --records report/재현기록 --docx report/재현원고.docx
```

세부 조판 규칙과 독립 재현 점검 절차는 [skill/epp-glyt1-report/references/production.md](skill/epp-glyt1-report/references/production.md)를 참고한다.

### 3. 실험 계산 재현

기본 설정은 저장된 집계표를 검산하고 도판을 재생성한다. 전체 재계산(`rebuild=True`) 시 공식 ChEMBL 37 원본 압축 파일(279 MB, `.gitignore` 제외, 체크섬은 [experiment/full_library/checksums.txt](experiment/full_library/checksums.txt))이 필요하다.

```powershell
python -m pip install -r experiment/requirements.txt
python -m notebook experiment/full_library/whole_release.ipynb
```

주요 개별 검산 스크립트:
- ADMET 순위·민감도: `python experiment/selection_audit/rank_admet.py --check`
- 전수 모델 비교·측정쌍 대조: `python experiment/selection_audit/whole_library_model_comparison/paired_uptake/review.py --check`
- 최우선 후보 실측 대조: `python experiment/glyt2_selectivity/lead_measurements/check.py --check experiment/glyt2_selectivity/lead_measurements/measurement_review.json`
- 핵심 결론 원자료 재계산: `python report/check_counterexamples.py`

## 데이터 출처

ChEMBL 원자료의 출처는 EMBL-EBI이며 이용 조건은 CC BY-SA 3.0이다. 가공 과정과 체크섬은 [experiment/README.md](experiment/README.md)에 기록했다. ([ChEMBL](https://www.ebi.ac.uk/chembl/) · [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/))
