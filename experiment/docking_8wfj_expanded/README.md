# GlyT1 8WFJ 확장 도킹

2026년 12월 4일 12시 32분(한국시간)에 GNINA 탐색을 시작했다. 도킹을 마친 67개는 기존 결과를 사용하고, 구조 대표율로 고른 추가 후보를 같은 조건에서 계산한다. 최초 선정 패널은 총 579개, 536개 Murcko 골격이다. [실행 현황](progress.json) · [원래 선정한 579개](../docking_selection_design/recommended_panel.csv) · [선정 근거와 분자별 보류 사유](../docking_selection_design/README.md)

## 예시 보고서와 이번 실험

교수님 예시 표 2에서 512개는 ChEMBL ID와 SMILES로부터 해시 순서로 추출한 시작 표본이다. Ro5 통과 453개, 골격 대표 442개, 예측 logS ≥ −4인 후보 121개를 단계별로 제시한다. 예시 5절은 EGFR 구조 1M17을 계산에 입력하지 않았고 결합·활성·도킹을 평가하지 않았다고 명시한다. 이번 GlyT1 실험은 24,962개 모분자에서 구조 대표율을 기준으로 추가 도킹 예산 512개를 도출했다. 후보 선정, 3차원 입력 검증과 실제 도킹 성공은 각 단계의 ID와 파일로 추적한다. [예시 DOCX](../../../과제%20설명/W13_학생실습_보고서예시포함/report/final.docx) · [도킹 후보 선정 규칙](../docking_selection_design/README.md)

## 실행 및 집계

최초 입력 검증에서 추가 후보 511개의 3차원 구조가 확정됐다. **CHEMBL195**는 ChEMBL에 등록된 두 위치의 입체배치를 유지하면 초기 구조를 생성하지 못했다. 같은 InChIKey의 PubChem 레코드에서도 3차원 구조를 얻지 못했다. 이 ID에는 도킹 점수를 부여하지 않는다. 기존 67개와 이 511개를 합한 578개는 535개 골격을 포함하며, 미선정 24,384개 중 12,188개(49.9836%)에 구조 유사도 0.50 이상인 대표가 있다. [입체배치·입력 실패 및 대표율 검산](preparation_resolution.json) · [ChEMBL195 원구조](https://www.ebi.ac.uk/chembl/api/data/molecule/CHEMBL195.json) · [동일 구조의 PubChem 레코드](https://pubchem.ncbi.nlm.nih.gov/compound/6321299)

빈자리 한 개에는 나머지 578개를 고정한 뒤 같은 기준으로 선정한 **CHEMBL1160156**을 사용한다. 아직 없는 골격에서 유사도 0.50 이상인 미대표 분자를 가장 많이 추가하는 후보였고, 9개를 새로 포괄했다. 대체 후 579개(536개 골격)는 미선정 24,383개 중 12,196개(50.0185%)를 대표한다. 기존 도킹 67개, 최초 목록에서 입력 검증을 통과한 511개, 대체 분자 1개의 실행 기록을 구분한다. 전체 처리 이력에는 실패한 CHEMBL195도 남겨 총 580개 ID를 추적한다. [대체 후보와 원래 패널의 전수 비교](backup_proposal.json)

### 과제의 최종 후보 선별과 연결되는 범위

579개는 물성·Ro5를 통과한 24,962개에서 구조 대표성을 기준으로 선정했다. 동일 ID에 고정 ADMET 다섯 기준을 대조하면 30개가 통과하고 549개가 하나 이상에서 탈락한다. 보고서의 고정 ADMET 선별 경로는 24,962개 → 1,571개 → 골격당 최대 3개 적용 후 996개 → RF 순위 상위 3개다. 이 세 분자(CHEMBL4931612, CHEMBL4575765, CHEMBL3717903)는 이번 579개에 포함되지 않는다. 이 실험에서 얻은 도킹 점수는 구조 다양성에 따른 자세·점수 비교에 사용한다. [고정 ADMET 개별 판정](../selection_audit/admet_scenario_decisions.csv.gz) · [최종 세 후보의 선정 근거](../selection_audit/finalist_decisions.csv)

사람 GlyT1 구조 8WFJ의 A 사슬을 사용한다. 극저온 전자현미경 구조의 기준 리간드 ALX-5407을 제거한 고정 수용체에서 중심 (95.907, 103.158, 103.078) Å인 24 × 24 × 24 Å 상자를 탐색한다. GNINA v1.1, exhaustiveness 8, 난수 시드 20261122, `crossdock_default2018`과 `rescore`로 분자당 최대 10개 결합 자세를 저장한다. 장비는 Intel Core Ultra 5 125H이며, Windows의 QEMU Linux에서 7개 분자를 병렬로 실행하고 분자 하나에 CPU 2개를 할당했다. 기존 실행에서 측정한 속도를 적용한 추가 512개 예상 경과 시간은 약 29시간이다. [공통 도킹 프로토콜](../docking_8wfj/protocol.json) · [기존 67개 실측](../docking_8wfj_67/README.md)

- `candidates.csv`와 `selection.json`은 준비에 성공한 구조, 원본 SMILES, 파일 체크섬과 입력 실패를 기록한다. `selection_batches/`에는 실행에 사용한 입력 목록을 보관한다.
- `progress.json`에 진행 상태를 표시하고, 검증이 끝난 분자의 SDF와 로그를 `poses/`, `logs/`에 저장한다. `gnina_runs.json`의 각 분자에 실행 증거와 체크섬이 기록된다.
- 기존 67개와 신규 511개, 대체 분자 1개의 실행이 끝나면 `summarize.py --with-replacement`로 원본 자세·로그와 수용체·입력 체크섬을 대조한다. 분자별 대표 자세는 CNNscore 1위 자세로 잡고, 이 자세의 CNNaffinity가 높은 순으로 `ranking.csv`를 작성한다. `pose_scores.csv`에는 모든 자세를, `docking_audit.csv`에는 후보별 성공 또는 입력 실패를 기록한다.
- [도킹·ADMET 대조 엑셀](도킹_ADMET_대조.xlsx)에 579개 후보의 기준별 위반 여부, 이 탐색에서 실제 제외했는지 여부, 원안 입력 실패와 최종 후보 3개를 기록했다. [생성 코드](build_admet_audit.py)

기존 8WFJ 대조군에서 극저온 전자현미경 구조의 기준 리간드 재도킹 RMSD는 1.52 Å, 강·약 활성 대조군 4개의 AUROC는 0.50이었다. 이 순위는 계산한 결합 자세와 점수를 비교하는 데 사용한다. GlyT1 억제 활성은 실험 측정이 필요하다. [8WFJ 대조군 검증 결과](../docking_8wfj/summary.json)

### 병렬 도킹 진행 확인과 재개

[통합 진행표](acceleration/integrated_progress.json)의 `total_verified_unique`는 기존 67개, 추가 입력 511개 두 작업 큐의 결과, 대체 입력 1개를 ChEMBL ID로 합친 값이다. 최종 목표는 579개다. 별도로 평가하는 고정 ADMET 최종 후보 3개는 자체 실행 기록에서 확인한다. [ADMET 후보 실행 기록](../docking_8wfj_admet_finalists/run_status.json)

추가 입력 목록에서 앞쪽 작업자는 순서대로 5개를 동시에 계산하고, 보조 작업자는 511번째부터 321번째까지 뒤에서 묶음 단위로 배정받는다. 첫 보조 분자 3개는 각각 16분 12초, 17분 48초, 26분 3초에 완료됐다. 두 번째 묶음은 앞쪽 5개와 보조 4개를 동시에 계산해 병렬도를 한 단계 높였을 때의 처리량을 시험한다. 계산 시간이 긴 분자가 마지막에 몰리는 것을 줄이려고 묶음 안에서 중원자 수가 많은 분자부터 실행한다. 사용한 수용체·리간드·GNINA 옵션은 이전 실험과 같다. [배정 목록](acceleration/queue.json) · [첫 보조 작업의 검증 기록](acceleration/tranche_0001/gnina_runs.json)

8개와 9개 동시 실행에서 어느 쪽이 더 빠른지는 실제 완료한 분자의 시작·종료 시각으로 비교한다. 후보마다 계산량이 다른 점을 고려해 기존 67개 실행에서 측정한 중원자 수·회전 가능 결합 수와 시간을 사용한다. 두 그룹이 동시에 일한 구간, 사용 가능 메모리와 디스크 페이징도 확인한다. AC 전원에서는 해당 GNINA 가상머신에만 Windows 성능 우선 설정을 적용한다. [처리량 비교 방법과 채택 조건](acceleration/assess_speed.py) · [자원 측정값](acceleration/resource_samples.csv)

앞쪽 작업자가 297번째에 도달하면 보조 큐에 새 배정을 중지하고, 늦어도 311번째 부근에서 앞쪽 VM을 넘겨받는다. 보조 작업이 먼저 191개를 모두 완료하면 최대 30분 동안 진행 중인 작업이 끝나는 시점을 살펴 인수한다. 전송·검증을 마친 자세와 로그를 원본 해시로 대조해 합친 뒤, 결과가 없는 ID만 계산한다. 인수 후 설정은 현재 동시 8개, VM 메모리 5,120 MiB다. 전송 전에 중단된 계산은 해당 분자부터 다시 시작한다. [인수 상태](acceleration/handoff_state.json) · [인수 후 실행 자원](acceleration/managed_resources.json)

Windows를 다시 시작한 뒤에는 프로젝트 루트에서 `python -B experiment/docking_8wfj_expanded/launch.py`를 실행한다. 감독 프로그램은 기존 실행을 식별하고 저장된 결과를 다시 검증한다. 사용자가 중단할 때는 `acceleration/USER_STOP`이라는 빈 파일을 만든다. 그러면 감독 프로그램이 새 배정과 자동 재시도를 멈추고 체크포인트를 보존한다. 다시 시작할 때는 직접 만든 `USER_STOP` 파일을 지운 다음 같은 명령을 실행한다. `DRAIN` 파일은 큐 인계용으로 감독 프로그램이 관리한다.

기준 리간드 ALX-5407의 중원자 29개를 원래 수용체 좌표계에서 겹쳐 보았다. 파란 실선은 8WFJ에서 관측한 구조, 주황 점선은 GNINA가 CNNscore 1위로 선택한 자세다. [두 자세 겹침 그림](../docking_8wfj/redocking_pose_overlay.png) · [그림 재생성 코드](../docking_8wfj/plot_redocking_overlay.py) · [8WFJ 구조 원문](https://www.rcsb.org/structure/8WFJ)
