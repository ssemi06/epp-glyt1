**ESOL 하나로 탈락한 16,888개를 다시 평가하자 골격 제한을 거친 후보가 996개에서 1,032개로, 골격이 749개에서 772개로 늘었다. 고정 RF 경로의 최종 3개와 순위는 모두 같았다.** [비교 도판](comparison.png) · [단계별 분자 수와 골격 수](stage_counts.csv)

### 어느 단계에서 차이가 생겼나

| 단계 | 원래 경로 | ESOL을 생략한 경로 | 이 단계에 남은 추가 집합 분자 | 대안에서 새로 포함한 골격¹ |
|---|---:|---:|---:|---:|
| 기초 물성·Ro5 통과, ADMET 적용 전 | 24,962 | 41,850 | 16,888 | 8,132 |
| ADMET-AI 용해도 ≥ 10 µM | 23,446 | 33,862 | 10,416 | 5,014 |
| 고정 ADMET 다섯 조건 모두 통과 | 1,571 | 1,625 | 54 | 23 |
| 골격당 최대 3개 적용 | 996 | 1,032 | 43 | 23 |
| 최종 RF 상위 3개 | 3 | 3 | 0 | 0 |

¹ 각 행에서 **같은 단계의 원래 경로**에 없던 골격을 셌다. ADMET-AI는 ESOL 단독 탈락 분자의 **61.7%(10,416/16,888)**에서 용해도 통과를 예측했다. 이 중 10,362개는 나머지 네 조건에서 적어도 하나 미달했다. 중복을 허용해 세면 hERG 8,370개, DILI 7,215개, CYP3A4 억제 5,899개, Ames 926개가 미달했다. 이는 위험 지표의 모델 점수다. [추가 집합의 예측값 84,440개](predictions.csv.gz) · [기준별 집계](ranking_summary.json)

다섯 조건을 통과한 추가 분자 54개 중 43개가 골격 제한 후에도 남았다. 같은 골격에서 RF 순서를 다시 적용하면서 기존에 남던 7개가 밀려 **분자는 순증 36개**, 골격은 **순증 23개**가 됐다. 상위 3개의 결정은 이 용해도 조건 변경에 견고했고, 그 아래에서 탐색하는 구조의 범위는 달라졌다. [추가 통과 분자 54개와 대안 순위](additional_shortlist.csv) · [전체 분자별 판정](ranking_decisions.csv.gz)

### 최종 후보와 신규 최고 순위

| ChEMBL ID | 원래 순위 / 996개 | 대안 순위 / 1,032개 | RF 예측 pIC₅₀ |
|---|---:|---:|---:|
| CHEMBL4931612 | 1 | 1 | 7.777 |
| CHEMBL4575765 | 2 | 2 | 7.770 |
| CHEMBL3717903 | 3 | 3 | 7.754 |
| CHEMBL3716606 | ESOL 미달 | 15 | 7.606 |

추가 분자 중 최고는 **CHEMBL3716606**이었다. ESOL은 약 9.71 µM, ADMET-AI는 약 15.0 µM로 예측해 10 µM 문턱의 양쪽에 놓였다. RF 활성 예측까지 반영한 대안 순위는 15위였다. 이 비교는 고정 RF 경로의 선별 결과가 용해도 모델에 얼마나 민감한지 보여준다. 최종 후보 자체의 활성·용해도는 예측값이다. [최종 세 후보의 순위·구조·원 점수](finalist_comparison.csv) · [추가 분자 54개](additional_shortlist.csv)

### 공개 측정값으로 확인할 수 있는 범위

추가 16,888개와 이전 Biogen pH 6.8 평가 자료 2,157개를 모분자 연결성으로 대조하니 4개가 겹쳤다. 이 중 **입체구조까지 같은 3개**는 모두 ESOL이 10 µM 미만으로 예측했고 Biogen은 10 µM 이상으로 보고했다. ADMET-AI는 3개 중 2개에서 용해도 기준 통과를 예측했다. 이 2개는 다른 고정 ADMET 조건에서 제외됐다. 3건으로 전체 16,888개의 실측 통과율을 추정할 수는 없다. [ChEMBL·Biogen 구조, 원자료 ID와 보고값](biogen_matches.csv) · [Biogen 원자료](https://github.com/molecularinformatics/Computational-ADME/blob/685c9c828b23d8672572c21f82bb7e0780dfba2f/ADME_public_set_3521.csv)

| 같은 입체구조의 ChEMBL ID | Biogen ID | ESOL 예측 (µM) | ADMET-AI 예측 (µM) | Biogen 보고값 (µM) |
|---|---|---:|---:|---:|
| CHEMBL3184132 | Mol79 | 3.36 | 11.5 | 11.3 |
| CHEMBL3338865 | Mol1242 | 1.30 | 50.6 | 22.0 |
| CHEMBL5077508 | Mol84 | 0.42 | 9.73 | 128.8 |

연결성만 같은 네 번째 분자 CHEMBL3890340은 입체중심이 S이고 Biogen Mol39는 R이다. Mol39의 80.2 µM는 Biogen에 등록된 R형에만 귀속했다. [구조 대조 코드](biogen_matches.py)

### 무엇을 바꿨나

원래 RF 경로에서는 ESOL 예측 수용해도가 10 µM 이상인 분자만 남기고, 이후 ADMET-AI의 용해도 예측에도 같은 하한을 적용했다. 대안 경로는 앞쪽 ESOL 조건을 생략한다. 두 경로 모두 ADMET-AI의 예측 log₁₀(mol/L) ≥ −5, hERG·Ames·DILI·CYP3A4 억제 점수 각각 < 0.5, 기존 Ro5 판정을 요구한다. RF 예측 pIC₅₀가 높은 순으로 정렬하고 동점은 최근접 학습 분자 유사도 내림차순, 숫자 ChEMBL ID 오름차순으로 정한다. 같은 골격에서 최대 3개를 남긴다. 이는 Biogen 공개 자료 검증을 계기로 진행한 사후 민감도 분석이다. [대조 규칙](comparison_protocol.json) · [기존 고정 ADMET 조건](../../selection_audit/admet_gate.json) · [외부 자료에서의 선별 효과](../external_gate/README.md)

ChEMBL 37 선별 원장에서 네 가지 기초 물성 중 ESOL 하나만 미달한 대표 ID를 복원했다. 16,888개 전부 Ro5를 통과했고 원래 RF 점수 파일 354개에서 입체 표기를 포함한 구조를 가져왔다. 기존 24,962개와 모분자 연결성의 중복은 0개다. 추가 집합 자체에는 골격 9,746개가 있었고, 기존 집합에 없던 골격은 ADMET 적용 전 8,132개였다. 이전의 ESOL 생략 분석은 활성 우선·골격당 1개 대표의 변화를 다뤘다. 이번 상위 3개 비교에는 고정 ADMET 다섯 조건과 골격당 3개가 모두 적용된다. [추가 분자의 구조와 원 점수](cohort.csv.gz) · [입력 체크섬과 Ro5 집계](cohort_manifest.json) · [이전 분석의 대상](../../filter_ablation/esol_summary.json)

### 재현 방법

프로젝트 루트에서 아래 순서로 실행한다. 첫 두 명령은 원래 선별 환경의 RDKit 2026.03.6과 ADMET-AI 2.0.1을 사용한다. 추론은 기존 분류·회귀 앙상블의 체크포인트와 패키지 버전을 대조하고, 비토퍼틴과 원래 후보 3개의 지표 20개가 보관 결과와 일치하는지 확인한다. 이미 계산한 출력은 입력·가중치와 파일 해시를 확인해 재사용한다. [가중치·실행 기록](inference_manifest.json) · [재선별 코드](rank_comparison.py)

```powershell
python -B -X utf8 experiment/solubility_evidence/chembl_rescue/build_cohort.py --check
python -B -X utf8 experiment/solubility_evidence/chembl_rescue/infer.py
python -B -X utf8 experiment/solubility_evidence/chembl_rescue/rank_comparison.py --check
python -B -X utf8 experiment/solubility_evidence/chembl_rescue/biogen_matches.py
python -B -X utf8 experiment/solubility_evidence/chembl_rescue/figure.py
```

입력표와 순위표를 처음부터 새로 생성할 때는 각각의 `--check`를 생략한다. 그림에는 Matplotlib와 RDKit을 사용했다. 분자별 원장에는 두 경로의 적격 순위, 골격 내 순위, 골격 제한 후 전체 순위와 탈락 사유가 있다. [분자별 전체 원장](ranking_decisions.csv.gz)
