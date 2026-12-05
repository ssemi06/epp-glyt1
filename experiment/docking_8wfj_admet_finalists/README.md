# 고정 ADMET 최종 후보 3개의 사람 GlyT1 도킹

2026년 12월 4일 14시 00분부터 14시 22분까지 세 분자를 병렬로 계산했다. 최초 실행에서 모두 성공했고, 분자당 10개씩 총 30개 자세를 검산했다. 아래 값은 각 분자의 CNNscore 1위 자세에서 읽었다.

| 고정 ADMET 선발 순위 | 후보 | CNNscore | CNNaffinity | GNINA 에너지 (kcal/mol) |
|---:|---|---:|---:|---:|
| 1 | CHEMBL4931612 | 0.5847 | 5.3866 | −7.206 |
| 2 | CHEMBL4575765 | 0.8540 | 5.7757 | −7.530 |
| 3 | CHEMBL3717903 | 0.7587 | 5.7493 | −7.216 |

첫 실험 후보 CHEMBL4575765의 CNNaffinity가 가장 높았고, CHEMBL3717903과의 차이는 0.0264였다. 기존 대조군의 활성 판별 성능을 고려해 이 차이로 두 분자의 실제 억제 효능 순위를 정할 수 없다. 결과 SDF의 차원 표기는 2D였지만 세 축에 좌표가 보존되어 있어 RDKit이 이를 3차원으로 읽었다. [후보별 점수 원본](candidate_scores.csv) · [전체 자세별 점수](pose_scores.csv) · [자세 SDF](poses/) · [검산 결과](summary.json)

고정 ADMET 기준과 골격당 최대 3개 조건을 통과한 996개 중 RF 예측 pIC₅₀ 상위 3개의 결합 자세를 비교한다. 이 세 분자는 579개 구조 다양성 패널 밖에서 별도로 선정했다. 고정 기준 2위인 CHEMBL4575765는 중앙값 기준 1위이기도 하며 두 기준의 상위 3개에 공통으로 포함된 유일한 분자다. [선발 원본](../selection_audit/finalist_decisions.csv) · [579개와의 ID 대조](../docking_8wfj_expanded/도킹_ADMET_대조.xlsx)

8WFJ의 실험 구조에서 ALX-5407이 결합한 위치에 한 변 24 Å의 탐색 상자를 놓았다. 기존 도킹과 같은 사람 GlyT1 수용체, GNINA v1.1, 난수 시드 20261122, exhaustiveness 8과 단일 CNN 재채점을 사용했다. RDKit 2026.03.6에서 선발 원본의 입체화학과 전하를 보존한 3차원 구조를 생성했다. [GNINA 설정](../docking_8wfj/protocol.json) · [분자 준비 기록](selection.json) · [분자별 입력](candidates.csv)

각 분자에서 GNINA의 CNNscore 1위 자세를 택하고 그 자세의 CNNaffinity를 비교한다. 같은 수용체에서 기준 리간드 재도킹 오차는 1.52 Å였고, 강·약 활성 대조군 4개의 AUROC는 0.50이었다. 후보별 점수는 예측 자세를 비교하는 보조 자료이며, 사람 GlyT1 글리신 흡수 억제와 GlyT2 선택성은 측정해야 한다. [대조군 원자료](../docking_8wfj/summary.json) · [기준 리간드 자세 겹침](../docking_8wfj/redocking_pose_overlay.png)

저장된 자세와 로그를 검산하려면 저장소 루트에서 `python experiment/docking_8wfj_admet_finalists/summarize.py`를 실행한다. 선발 ID와 입력 구조, 수용체와 실행 파일의 체크섬, GNINA가 기록한 명령과 자세별 로그·SDF 점수를 대조한다. 실행 중 검증이 끝난 분자 수는 [진행 기록](progress.json)에서 확인할 수 있다.
