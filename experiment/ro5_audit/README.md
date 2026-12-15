# ChEMBL 37의 Lipinski 위반 수

W13 실습 8~9장의 기준을 ChEMBL 37 전체 ID에 대조했다. 점수 계산에 사용한 표준화 모분자에서 RDKit으로 분자량, 계산 logP, 수소결합 주개(HBD) 수, 수소결합 받개(HBA) 수를 구했다. 분자량 500 Da, logP 5, HBD 5, HBA 10을 **초과한 항목당 1개**로 세고, 반올림 전 값에서 위반이 0~1개인 ID를 통과시켰다. Ro5는 경구 흡수와 투과 가능성을 살피는 경험칙이다. [Lipinski 등 원논문](https://www.sciencedirect.com/science/article/abs/pii/S0169409X96004231)

전체 2,921,148개 ID 중 2,897,798개에서 네 물성을 계산했다. **2,507,931개가 통과**했고 389,867개가 두 항목 이상을 초과했다. 나머지 23,350개는 구조식 미제공 23,329개, SMILES 해석 실패 15개, 모분자 표준화 실패 6개다. [위반 수와 사유별 집계](counts.csv)

| 확인할 내용 | 파일 |
|---|---|
| ChEMBL ID별 네 물성, 위반 수·항목, 판정, 계산 불가 사유 | [전체 ID별 결과](id_ro5.csv.gz) |
| 위반 수 및 계산 불가 사유별 전체 ID 수 | [집계표](counts.csv) |
| 기존 선별을 통과한 모분자 24,962개의 Ro5 결과 | [기존 통과 모분자](qualified.csv.gz) |
| 기존 대표 후보 3개의 네 물성 | [기존 대표 후보](representatives.csv) |
| 사용한 RDKit 버전과 입력·결과 SHA-256 | [계산 기록](audit.json) |

`ro5_status`의 `pass`는 위반 0~1개, `exclude`는 2~4개다. `violated_rules`에 초과 항목을 모두 적었다. `unassessable`은 구조식 누락 또는 모분자 생성 실패다. 이때 물성과 위반 수는 비워 두고 원인을 `unassessable_reason`에 적었다. 동일 모분자로 표준화되는 여러 ID도 전체 표에서는 ID별 한 행을 유지한다. 예측 활성이나 학습 화합물과의 유사도 등 기존 선별에서 제외된 이유는 같은 `molecule_id`로 대조할 수 있다. [기존 ID별 판정](../full_library/selection/id_decisions.csv.gz)

기존 선별을 통과한 모분자는 24,827개에서 위반 0개, 135개에서 분자량 한 항목을 초과했다. 이 단계의 모분자 24,962개 모두가 W13의 Ro5 조건을 충족했다. [기존 통과 모분자의 선별 기록](../full_library/selection/qualified.csv.gz)

## 재현

프로젝트 루트에서 [실험용 Python 환경](../../README.md#재현-및-검산-절차)으로 실행한다. 첫 명령은 결과를 다시 계산한다. 두 번째 명령은 저장된 결과의 행 수, 전체 고유 ID 목록, 네 기준에 따른 판정, 기존 통과 모분자와의 대응을 대조한다.

```powershell
python experiment/ro5_audit/calculate.py
python experiment/ro5_audit/calculate.py --verify
```
