# 실험 폴더 안내

첫 실험 후보 CHEMBL4575765와 함께 선정한 두 분자의 구조·측정 이유는 [최종 후보 도판](selection_audit/finalist_decisions.png)과 [후보별 수치](selection_audit/finalist_decisions.csv)에서 확인할 수 있다. [전수 선별](selection_audit/screening_branches.png)은 활성 우선과 고정 ADMET 선발을 함께 보여준다. 출발 분자에 따라 얼마나 다른 골격을 얻었는지는 [네 출발점 동일 횟수 실험](generative/seed_sensitivity/summary.csv)에 정리했다. [보고서](../report/README.md) · [실험 결과 기록](../RESULTS.md) · [재현 방법](../REPRODUCE.md)

**도킹 전 선별과 사후 도킹 확대.** ChEMBL 등록 ID 2,921,148개에서 통과 모분자 24,962개까지 각 조건이 제외한 수와 그 이유를 원자료·원논문에 연결했다. 아래 그림은 이 모집단에서 고정 ADMET 최종 3개와 구조 대표 도킹 579개를 각각 어떻게 골랐는지 보여준다. [선별·도킹 흐름 그림](selection_audit/screening_docking_path.png) · [단계별 문턱과 근거 논문](selection_audit/filter_rationale.md) · [가상 스크리닝 논문의 시각화 사례](gate_justification/README.md#5-논문에서-선별-과정을-어떻게-시각화했나) · [도킹 629개 선정 이력](docking_selection_design/docking_history.md)

## 과제 지침 대조

후속 점검에서는 고정한 모델로 사람 GlyT1 흡수 IC₅₀의 예측 오차를 학습 유사도 0.30 양쪽에서 비교했다. 최종 후보 3개와 ESOL만 미달한 외부 활성체 5개는 공개 수용해도 실측 자료에서 따로 대조했다. [유사도 경계 검증](independent_glyt1_boundary/README.md) · [용해도 실측 대조](solubility_evidence/README.md)

Biogen pH 6.8 공개 자료의 모분자 2,157개에 원래 10 µM 용해도 기준을 적용했다. ESOL과 ADMET-AI를 모두 요구하면 실측 미달 331개 중 233개를 제외하면서, 실제 기준을 충족한 1,826개 중 405개도 제외했다. 프로젝트 선별군과 같은 구조 4개에서 원 예측과 공개 측정 농도를 대조했다. [두 모델의 선별 효과와 분자별 결과](solubility_evidence/external_gate/README.md) · [비교 그림](solubility_evidence/external_gate/gate_comparison.png)

ChEMBL RF 경로에서 ESOL만 미달한 16,888개를 다시 계산했다. ADMET-AI 용해도 통과는 10,416개, 다섯 고정 ADMET 조건 통과는 54개였다. 골격당 3개를 적용한 뒤 고유 골격이 749개에서 772개로 늘었고 상위 3개와 순위는 모두 유지됐다. [ChEMBL 재평가와 순위 비교](solubility_evidence/chembl_rescue/README.md) · [추가 통과 54개의 예측값](solubility_evidence/chembl_rescue/additional_shortlist.csv)

사람 GlyT1 구조 8WFJ에서 구조 대표성으로 고른 579개와 ADMET·활성 모델의 네 선발 조건에서 상위 3위에 든 고유 후보 10개를 도킹했다. 두 집합의 중복은 0개다. 후자의 10개는 고정 ADMET·RF 후보 3개에 신규 후보 7개를 더한 것이다. 이 10개 중 두 ADMET 기준을 모두 통과한 후보로는 CHEMBL151463의 CNNaffinity가 가장 높았다. [10개 후보 비교와 해석](docking_8wfj_rank_sensitivity/README.md) · [기존 고정 ADMET 후보 3개](docking_8wfj_admet_finalists/README.md) · [579개 탐색 결과](docking_8wfj_expanded/README.md)

이후 RF와 Chemprop의 순위 차이가 큰 40개를 같은 8WFJ 구조에 추가 도킹했다. 35개의 대표 자세가 사전에 정한 결합 부위 기준을 충족했다. 29개 골격이 새로 추가돼 누적 고유 후보는 629개, 골격은 567개다. [모델 간 순위 불일치 후보의 판정표와 그림](docking_8wfj_disagreement/README.md)

장 번호는 W13 기말프로젝트 실습 발표자료를 따른다. 아래 표는 계산 단계와 제출 전 검산에 해당하는 증거를 연결한다. [단계별 감사 워크북](selection_audit/선별_단계_감사.xlsx) · [ADMET 적용 시 후보 비교](#admet을-선별-조건에-넣으면-어떤-후보가-남는가)

**지침대로 한 것**

| 장 | 요구 | 이 저장소의 근거 |
|---|---|---|
| 29 | 원자료 → 필터별 수 → 예측값 → 최종 판정을 한 ID로 역추적 | [W13 전체 ID별 최종 판정](scaffold_quota/id_decisions.csv.gz) · [원래 골격당 1개 적용 기록](full_library/selection/id_decisions.csv.gz) |
| 12·23 | 단계별 수 집계와 ID별 판정이 서로 일치 | [W13 단계별 구조·골격 수](scaffold_quota/screening_funnel.csv) · [W13 판정별 ID 수](scaffold_quota/decision_counts.csv) · [점수 행 순서 대조](full_library/score_id_audit.json) |
| 4 | 실패한 계산도 기록 | 구조 처리 실패 21개를 별도 판정으로 보존. 도킹은 사전 기준 미달 판정과 중단 근거를 기록 |
| 17 | 수용체의 원래 리간드를 재도킹해 알려진 자세와 비교한다 | 9J8D 예비 실험에서 후보 5개를 계산했다. 8WFJ에서 기준 리간드의 재도킹 RMSD는 1.52 Å였다. 강·약 활성 대조군 4개의 AUROC는 0.50이었다. 이후 구조 다양성 탐색에서 기존 67개와 추가 512개를 합해 579개 분자, 536개 골격, 5,790개 자세를 검산했다. [9J8D 자세](week3_docking/top_poses.csv) · [8WFJ 대조군](docking_8wfj/summary.json) · [579개 선정·결과](docking_8wfj_expanded/README.md) · [도킹·ADMET 분자별 대조 엑셀](docking_8wfj_expanded/도킹_ADMET_대조.xlsx) |
| 13 | 모델의 버전·학습 대상·단위·점수 방향 기록 | [모델별 적용 대상과 실행 기록](model_selection_summary/execution.csv) · [모델 선택표 PDF](model_selection_summary/model_selection.pdf) |
| 19 | worker별 파일에 저장 → ID로 합치기 → 입력 ID = 성공 + 실패, 중복 0 | 작업자 9개로 분할 계산했고 판정 합계가 정확히 맞는다. 점수화 2,897,798 + 구조식 오류 15 + 원자가 오류 5 + 방향족 처리 오류 1 = 공식 구조 2,897,819. [계산 기록](full_library/results/score_manifest.json) · [ID 대조 검산](full_library/score_id_audit.json) |
| 20 ①③ | 입력 = 성공 + 실패·중복 0, 동일 환경에서 예측값 재현 | 위 합계 검산과 [원본 SMILES에서 두 모델 예측 재계산](full_library/selection/replay_audit.json) |
| 7 | PDB 구조의 wild type·변이·공결정 리간드 확인 | [도킹 전 고정한 판정 규칙](docking_8wfj/protocol.json) |
| 17 | 공결정 리간드는 별도 저장 후 수용체에서 제거, 보조인자·물은 역할을 보고 처리 | [입력 준비 기록](docking_engine_comparison/preparation_manifest.json)에 8WFJ A 사슬의 W5F 29원자 제거와 "침착된 이온·물·지질 없음"을 명시 |
| 15·16 | GNINA 실행 | 실행함. Docker Desktop 대신 QEMU 가상머신 안의 Linux에서 공식 GNINA v1.1 바이너리를 실행했다. 아래 "Windows에서 GNINA를 실행한 방법" 참조. [실행 기록](docking_8wfj/gnina_runs.json) · [설정 결정 기록](week3_docking/feasibility/decision.json) |

참고로 실습 예제의 모집단은 ChEMBL 표본 512개다. 이 프로젝트는 2,921,148개 ID 전수를 대상으로 했다.

### 전체 ChEMBL에서 후보를 줄인 기준

ChEMBL 37에 등록된 고유 ID **2,921,148개 전체**를 출발점으로 삼았다. 개발 단계, 알려진 표적, 물성과 활성 기록으로 사전 표집하지 않았다. 구조를 처리할 수 있는 2,897,798개에 두 활성 모델을 모두 적용했다. 이후 같은 모분자 연결성에 해당하는 등록 ID는 숫자가 가장 작은 ID가 대표한다. [전수 적용 규칙](full_library/selection_protocol.json) · [릴리스 ID 대조](full_library/source_manifest.json) · [두 모델의 계산 범위](full_library/selection/model_coverage.json)

활성 우선 본 분석에서는 등록 ID마다 최종 판정 하나를 기록했다. 표의 합계는 **2,921,148개**다.

| 판정 사유 | ID 수 |
|---|---|
| 학습 구조와의 유사도 0.30 미만 | 2,477,043 |
| 모분자 연결성 중복 | 247,910 |
| 예측 pIC₅₀ 6.5 미만 | 67,051 |
| 중원자 수 범위 밖 | 43,619 |
| 물성 조건 미달 | 26,285 |
| 구조식 없음 | 23,329 |
| 골격 상한은 통과했으나 최종 3위 밖 | 16,694 |
| 골격당 3개 상한 초과 | 8,265 |
| 무기물·미지원 원소 | 8,092 |
| 기측정 사람 GlyT1 기록 | 2,748 |
| 비토퍼틴과 같은 골격이거나 지문 유사도 0.45 초과 | 86 |
| 비토퍼틴 참조물질 | 2 |
| 구조 해석·표준화 실패 | 21 |
| **선발** | **3** |
| **합계** | **2,921,148** |

[판정별 ID 수](scaffold_quota/decision_counts.csv) · [전체 ID별 최종 판정](scaffold_quota/id_decisions.csv.gz)

가장 많은 구조가 빠진 단계는 학습 분자와의 유사도였다. 이 단계에 들어온 **2,528,290개 모분자 중 2,477,043개(97.97%)**가 최근접 학습 구조와의 Tanimoto 유사도 0.30에 미달했다. 전체 등록 ID 대비로는 84.80%다. 비토퍼틴 비교에서 제외된 86개는 같은 골격 85개와 서로 다른 골격이지만 유사도가 0.45를 초과한 1개였다. [단계별 분자·골격 수](scaffold_quota/screening_funnel.csv) · [판정별 ID 수](scaffold_quota/decision_counts.csv) · [비토퍼틴 비교 규칙](screening/protocol.json)
 
기존 골격당 1개 조건에서 학습 유사도 하한만 해제한 별도 실험에서는 통과 모분자가 24,962개에서 1,065,152개로 늘었고 상위 세 후보는 같았다. 외부 특허의 알려진 활성 분자 46개는 5개만 이 조건을 통과했다. 학습 구조와 가까운 분자를 고르는 기준이 실제 활성이 있는 41개도 제외한 셈이다. [조건별 전수 비교](filter_ablation/library/summary.csv) · [단계별 활성 회수](retrospective_enrichment/replay_flow.csv)

### 수업 배포 입력 파일로 시작하기

실습 자료 장 5는 입력을 `chembl_37_id_smiles.txt`로 지정한다. 이 파일은 공식 아카이브 `chembl_37_chemreps.txt.gz`에서 `chembl_id`와 `canonical_smiles` 두 열만 뽑은 것이다. 두 입력이 같은지 전수로 대조했다.

| 대조 항목 | 결과 |
|---|---|
| 행 수 | 양쪽 2,897,819 |
| ID 집합 | 양방향 차이 0 |
| 행 순서 | 동일 |
| 전체 행의 SMILES | 바이트 단위로 다른 행 0개 |
| 두 열 스트림 SHA-256 | 양쪽 `e746043f44a982dd…` |
| 표준화 후 Lipinski 네 항목 (무작위 3,000개) | 3,000개 전부 일치 |

따라서 지금까지의 계산 결과는 배포 파일을 입력으로 삼은 것과 같다. 다만 [전수 점수화 코드](full_library/score_full.py)는 원래 네 열 아카이브만 받았고 EBI 원본의 파일 해시를 강제해서, 배포 파일로는 첫 단계에서 멈췄다. 두 가지를 넓혔다.

- 입력 파싱이 `chembl_id`·`canonical_smiles` 네 열과 `chembl_id`·`smiles` 두 열을 모두 받고, `.gz`와 `.txt`를 함께 연다.
- 파일 해시가 아카이브와 다르면 **점수화가 실제로 읽는 두 열 스트림의 SHA-256**을 검사한다. 그 값도 아니면 중단한다.

점수 계산 로직은 바꾸지 않았다. 같은 입력에서 조각 354개의 행 수와 조각별 해시가 모두 일치하는 것을 확인했다. 입력 파싱을 넓히기 전의 스크립트 해시는 `PREVIOUS_SCRIPT_SHA256` 상수로 남겨 두었고, [전수 계산 기록](full_library/results/score_manifest.json)에 적힌 해시는 보관된 결과를 만든 그 버전을 가리킨다.

```powershell
python experiment/full_library/score_full.py --source "<배포 폴더>/chembl_37_id_smiles.txt"
```

[score_id_audit.py](full_library/score_id_audit.py), [generative/novelty.py](generative/novelty.py), [feedback/benchmark.py](feedback/benchmark.py), [feedback/context.py](feedback/context.py)는 아직 아카이브만 읽는다. 모두 전수 점수화 이후의 검산·대조 단계라 후보 선발 결과에는 영향이 없다.

### Windows에서 GNINA를 실행한 방법

W13 15·16장은 Docker Desktop과 GNINA 이미지를 안내한다. 이 PC에서는 Windows 위의 QEMU TCG x86_64 Linux 게스트에서 공식 GNINA v1.1 실행 파일을 사용했다. 그래픽 장치는 Intel Arc였고, 이 버전의 GPU 계산에 필요한 NVIDIA CUDA를 사용할 수 없어 `--no_gpu --cpu 2`로 실행했다. [GNINA v1.1 문서](https://github.com/gnina/gnina/blob/v1.1/README.md) · [바이너리 SHA-256·실행 옵션](docking_8wfj/gnina_runs.json)
 
| 실험 | 실제 실행과 판정 |
|---|---|
| 초기 9J8D | 기준 리간드 1개, 실측 대조군 6개, 후보 5개를 도킹해 자세 55개를 얻었다. 후보 5개에는 현재 활성 순위 상위 세 후보가 모두 포함된다. 기준 리간드 1위 자세의 RMSD는 3.776 Å(기준 ≤ 2 Å), 대조군 AUROC는 0.667(기준 ≥ 0.75)이었다. 후보 점수는 탐색 기록으로 보관했다. [실행 요약](week3_docking/summary.json) · [ID별 대표 자세와 점수](week3_docking/top_poses.csv) |
| 후속 8WFJ | 기준 리간드 ALX-5407의 기존 재도킹 RMSD 1.520 Å를 확인하고 대조군 4개에서 자세 40개를 얻었다. AUROC 0.50, 사전 지정한 강·약 짝 1/2 적중으로 기준(0.75 이상, 2/2 적중)에 미달해 이 단계의 후보 추가 도킹은 0건이었다. [사전 기준](docking_8wfj/protocol.json) · [판정 기록](docking_8wfj/summary.json) |
 
초기 9J8D의 기본 CNN 앙상블 시도 3건은 스왑 없는 게스트에서 종료코드 137로 중단됐다. 고정된 iclepertin 자세 하나를 점수화한 별도 측정은 352초였다. 이후 9J8D에는 단일 CNN `crossdock_default2018`과 `--num_mc_saved 5`를 사용했다. [실패 시도 기록](week3_docking/retry_audit.csv) · [변경 근거](week3_docking/feasibility/decision.json)
 
후속 8WFJ는 같은 단일 CNN과 `--cnn_scoring rescore --num_mc_saved 12 --exhaustiveness 8 --num_modes 10 --seed 20261122`를 사용했다. 탐색 상자의 중심은 (95.907, 103.158, 103.078) Å, 크기는 24 × 24 × 24 Å였다. 네 대조군의 게스트 경과시간은 2,851·2,743·2,846·3,158초였고, 가장 이른 시작부터 마지막 종료까지 52분 38초가 걸렸다. [작업별 설정·시각](docking_8wfj/gnina_runs.json)

**지침과 대조해 추가로 실행한 항목**

| 장 | 요구 | 실행 결과와 근거 |
|---|---|---|
| 6 | 질환 하위유형에 맞는 단백질 2개, 조절 방향·근거 URL·구조 ID | FECH 결핍형 EPP에서 **GlyT1의 글리신 수송 억제**와 **FECH의 기능 회복**을 비교했다. 흡수 억제 실측 구조 305개가 있는 GlyT1을 선별 표적으로 삼았다. [근거·PDB 비교표](target_selection/README.md) |
| 9 | ID별 Lipinski 네 항목, 위반 수와 제외 이유 | 표준화한 구조에서 분자량 > 500, logP > 5, HBD > 5, HBA > 10을 각각 1회로 세고 1회 이하를 통과시켰다. 전체 2,921,148개 ID 중 **2,507,931개 통과**, **389,867개 제외**, **23,350개 평가 불가**였다. 평가 불가는 구조 미제공 23,329개와 파싱·표준화 실패 21개다. [전체 ID별 계산값·판정](ro5_audit/id_ro5.csv.gz) · [위반 수·실패 사유별 집계](ro5_audit/counts.csv) · [최종 세 후보](ro5_audit/representatives.csv) |
| 8·10·12 | Ro5 통과 후 골격당 최대 2개 또는 3개를 보존하고 제외 이유 기록 | 전체 ID에 Ro5를 먼저 적용하면 골격당 최대 2개는 1,004,825개 ID, 최대 3개는 1,160,257개 ID를 보존하며 골격은 모두 736,546개다. 두 목록과 GlyT1 통과 모분자 대표 ID의 교집합은 각각 8,420개와 10,016개였다. GlyT1 활성·유사도·물성 조건을 먼저 적용하면 통과 모분자 24,962개 모두가 Ro5를 통과했다. 이때 골격당 최대 2개면 **15,043개**, 최대 3개면 **16,697개**이며 두 경우 모두 **11,891개 골격**이 남았다. 더 많은 치환체를 비교할 수 있는 최대 3개를 본 분석에 적용했다. [전체 ID 기준 집계](scaffold_quota/release_coverage.csv) · [전체 ID 상한과 활성 조건을 모두 통과한 수](scaffold_quota/release_qualified_counts.csv) · [활성 기반 상한 비교](scaffold_quota/counts.csv) · [모분자별 판정](scaffold_quota/parent_decisions.csv.gz) |
| 11 | 대표 구조에 각자의 Murcko 골격을 강조하고 추출한 골격을 나란히 표시 | 세 후보가 공유하는 부분구조와 각 후보의 고유 골격을 따로 확인할 수 있다. [각 후보의 골격](scaffold_quota/scaffold_structures.png) · [원자·결합 일치 검산](scaffold_quota/structure_checks.csv) · [세 후보의 공통 부분구조](candidate_comparison/comparison.pdf) |
| 20 ② | 같은 입력을 직렬·2작업자로 처리해 전체 경과시간·최대 메모리·실패 수 비교 | 같은 RF 입력 2,048개를 조건별 3회 실행했다. 중앙 경과시간은 **11.46초 → 5.52초**, 프로세스 트리의 관측 최대 RSS 중앙값은 **230.7 → 421.4 MiB**였다. 매회 2,044개 성공·4개 실패로 ID·예측·실패 사유가 전수 계산 원본과 일치했다. [측정 범위](parallel_benchmark/README.md) · [6회 측정표](parallel_benchmark/runs.csv) |

최종 순위는 RF 예측 pIC₅₀, 최근접 학습 구조 유사도, 숫자 ChEMBL ID 순으로 결정했다. 상위 세 모분자가 이미 서로 다른 Murcko 골격에 있어 두 상한에서 모두 CHEMBL1314552, CHEMBL1336897, CHEMBL1317922 순이었다. 세 분자 모두 Ro5 위반이 0개이고, 공통 코어와 후보 간 지문 유사도(0.446~0.524)도 같다. 기존 선택성·ADMET·합성 접근성 결과는 같은 ID의 실험 우선순위를 해석하는 데 사용했다. [시나리오별 후보](scaffold_quota/representatives.csv) · [후보 쌍 유사도](scaffold_quota/pairwise.csv) · [후보 비교표](candidate_comparison/candidates.csv)

### 단계별 감사표 (엑셀)

[선별 단계 감사 워크북](selection_audit/선별_단계_감사.xlsx)에는 다음 8개 시트가 있다. 모분자 시트의 `제외` 열은 1이면 해당 기준에서 제외, 0이면 통과다. `본분석_최종선발` 열은 1인 세 행이 활성 우선 최종 후보다.
 
| 시트 | 확인할 수 있는 내용 |
|---|---|
| 단계별_집계 | 모집단 1행과 12개 선별 단계의 입력·통과·제외 수. 두 ADMET 시나리오는 각각 24,962개에서 출발한다. |
| 판정사유별_ID수 | 판정 16종의 합계와 등록 ID 2,921,148개의 차이가 0인지 검산 |
| Ro5_위반집계 | 전체 ID의 Lipinski 위반 수와 평가 불가 사유 |
| 계산_비용 | RF·Chemprop의 전수 CPU 시간 추정, ADMET 일괄 실행·GNINA 게스트 경과시간 실측 |
| ADMET_기준 | 다섯 항목의 고정·중앙값 기준, 항목별 제외 수, 각 조건을 적용한 뒤의 상위 3개와 RF 순위 |
| 모분자_단계판정 | 물성 통과 모분자 24,962개의 선별 플래그와 다섯 ADMET 예측값 |
| 최종후보 | 활성 우선 세 후보의 실제 예측값과 각 ADMET 조건의 위반 항목 |
| 데이터_출처 | 사용한 13개 데이터·도구의 주소와 로컬 근거 경로 |
 
워크북의 32개 수식에는 계산값이 함께 저장돼 있어 시트를 열 때 바로 확인할 수 있다. [워크북 생성 코드](selection_audit/build_workbook.py) · [ADMET 후보 재선발 코드](selection_audit/rank_admet.py) · [재현·검산 명령](../REPRODUCE.md#선별-단계-감사-워크북과-admet-비교)

### 모델별 적용 범위와 계산 비용
 
후보 순위에는 랜덤 포레스트(RF)의 사람 GlyT1 흡수 억제 예측을 사용하고, Chemprop 예측을 함께 기록했다. 활성 기준은 RF 예측 pIC₅₀ ≥ 6.5다. 이후 비토퍼틴과의 구조 차이, 학습 구조와의 유사도, 분자량·logP·극성·용해도, Ro5와 골격별 상한을 적용했다. [선별 순서와 단위](scaffold_quota/screening_funnel.csv) · [모델별 역할](model_selection_summary/execution.csv)
 
| 계산 | 실제 적용 범위 | 시간의 근거 |
|---|---|---|
| RF와 구조 처리 | 구조식 보유 입력 2,897,819개, 점수 산출 2,897,798개 | 49,152개 표본을 다시 처리한 CPU 시간 286.44초. 층별 입력 수로 환산한 전수 **추정 4.69 CPU시간**(입력당 5.83 ms). [표본 기록](feedback/cpu_benchmark.json) |
| Chemprop D-MPNN | 같은 입력 중 2,897,798개에 활성 점수 산출 | 같은 표본에서 107.52 CPU초. 전수 **추정 1.76 CPU시간**(입력당 2.19 ms). 두 전수 작업의 실제 시작~종료 시간은 미계측이다. [표본 기록](feedback/cpu_benchmark.json) |
| 선별 규칙과 골격 상한 | 외부 모분자 2,595,427개에서 활성·유사도·물성 통과 24,962개, 골격당 최대 3개 적용 후 16,697개 | 최종 선별에 걸린 시간은 위 모델 추정치의 집계 범위 밖이다. [선별 집계](scaffold_quota/screening_funnel.csv) |
| ADMET-AI | 통과 모분자 24,962개와 비토퍼틴 1개에 각각 41항목 예측 | 24,963개 일괄 실행의 **실측 경과시간 313.953초**(구조당 평균 12.58 ms). [실행 기록](admet_full/predict_manifest.json) |
| GNINA 8WFJ 후속 검증 | 대조군 4개 | 게스트 경과시간 평균 **2,899.5초/대조군**. 네 작업의 합은 11,598초이고 병렬 실행 구간은 **3,158초**다. [작업 기록](docking_8wfj/gnina_runs.json) |
 
8WFJ에서 측정한 대조군당 평균을 그대로 적용한 직렬 환산값은 모분자 24,962개에 약 2.3년, 점수화한 2,897,798개 ID에 약 266년이다. 같은 방식으로 ADMET을 전수에 적용하면 약 10.1시간이다. 이 수치는 현재 환경에서 계산 범위를 가늠하기 위한 외삽이다. [계산 전제와 단위](selection_audit/선별_단계_감사.xlsx)

이 PC에서 RF의 직렬·2작업자 경과시간은 같은 2,048개 입력으로 직접 비교했다. 각각 3회 중앙값이 11.46초와 5.52초였다. 점수를 후보 순위에 쓰는 도킹은 대조군이 실측 강·약을 구분하는지를 기준으로 종료했다. 이후 8WFJ 표본은 구조 대표성과 포켓 내 자세를 조사하기 위해 확대했다. [RF 병렬 실측](parallel_benchmark/runs.csv) · [도킹 판정](docking_8wfj/summary.json)
 
### ADMET을 선별 조건에 넣으면 어떤 후보가 남는가
 
활성 우선 본 분석의 세 후보는 선택성과 ADMET을 함께 비교할 측정 대상이다. 과제에서 요구하는 **ADMET으로 후보를 줄이는 경우**도 저장된 24,962개 모분자 예측으로 계산했다. 다섯 항목을 모두 통과한 분자에서 Ro5를 확인하고, 원래의 RF 순위·동점 규칙에 따라 골격별 최대 3개를 보존한 뒤 상위 3개를 골랐다. 아래 기준은 기존 예측을 이용한 후속 비교이며 독성·안전성의 실측 기준으로 검증된 값은 아니다. [적용 기준](selection_audit/admet_gate.json) · [ID별 예측값·제외 항목·최종 판정](selection_audit/admet_scenario_decisions.csv.gz)
 
| ADMET 적용 기준 | 다섯 항목 통과 | 골격 상한 통과 | 보존 골격 | 상위 3개 (RF 순서) |
|---|---:|---:|---:|---|
| 고정값 · hERG, AMES, DILI, CYP3A4 억제 점수 각각 < 0.5 및 수용해도 logS ≥ −5 | 1,571 | 996 | 749 | CHEMBL4931612 · CHEMBL4575765 · CHEMBL3717903 |
| 상대값 · 네 분류 점수는 각각 모집단 중앙값 미만, 수용해도는 중앙값 이상 | 1,785 | 1,048 | 776 | CHEMBL4575765 · CHEMBL4520803 · CHEMBL2356493 |
 
**CHEMBL4575765는 두 ADMET 기준에서 모두 상위 3개에 들었다.** 기존 활성 우선 후보 세 개는 고정 기준에서 모두 약물유발 간손상(DILI) 예측 점수 0.5 이상이었다. CHEMBL1314552는 hERG와 CYP3A4 억제, CHEMBL1317922는 hERG 예측 점수도 기준 이상이었다. CHEMBL1336897이 넘은 항목은 DILI 하나였다. [시나리오별 집계](selection_audit/admet_scenario_counts.csv) · [후보별 수치·구조·원래 순위](selection_audit/admet_scenario_candidates.csv)
 
**ID 하나로 계산을 확인하는 예.** CHEMBL1336897은 ChEMBL 원구조에서 RF 8.157, Chemprop 7.195 pIC₅₀로 예측됐고 Ro5 위반 0개로 활성 우선 2위에 들었다. 고정 ADMET 기준에서는 DILI 예측 점수 0.905로 이 한 항목에서 제외됐다. [ChEMBL 구조 파일의 출처·체크섬](full_library/source_manifest.json) · [RF 점수 원행](full_library/results/score_00120.csv.gz) · [Chemprop 점수 원행](full_library/chemprop_results/chemprop_00120.csv.gz) · [골격별 판정](scaffold_quota/parent_decisions.csv.gz) · [ADMET 판정](selection_audit/admet_scenario_decisions.csv.gz)

### GNINA 출력에서 자세와 대조군 순위를 읽는 법
 
| 값 | 8WFJ 검증에서의 해석 |
|---|---|
| `CNNscore` | 실험 자세와 가까운지를 추정하는 0~1 점수. 값이 가장 큰 자세를 대표로 썼고 동점은 원래 출력 순서를 따랐다. |
| `CNNaffinity` | 대표 자세에서 예측한 친화도(pK 척도). 클수록 강한 방향으로 대조군 순위를 매겨 사람 GlyT1 흡수 실험의 강·약 순서와 대조했다. |
| `minimizedAffinity` | GNINA 경험적 점수(kcal/mol). 자세별로 보관했다. 엔진 간 비교에는 GNINA의 CNNaffinity와 AutoDock Vina가 따로 계산한 점수를 사용했다. |
| `intramol` | 실행 로그에 기록한 리간드 내부 에너지. 대조군 순위에는 사용하지 않았다. |
 
8WFJ의 대표 자세 선택법과 대조군 통과 기준은 실행 전에 고정했다. 후보의 실제 결합력과 세포 흡수 억제력을 확인하려면 별도 측정이 필요하다. [사전 규칙](docking_8wfj/protocol.json) · [자세별 원점수](docking_8wfj/pose_scores.csv) · [두 엔진의 점수](docking_engine_comparison/control_scores.csv) · [GNINA 원논문](https://doi.org/10.1186/s13321-021-00522-2)

**W13 추가 계산 전 저장 용량 기록**

W13 추가 계산 전에 집계한 작업 폴더 용량은 `.git`을 제외하고 약 980 MB였다. 이미 제외 중인 ChEMBL 원본 압축 파일(292 MB)을 빼면 추적 대상은 약 690 MB다.

| 확장자 | 크기 | 비고 |
|---|---|---|
| `.gz` | 607 MB | 이 중 292 MB는 [full_library/.gitignore](full_library/.gitignore)로 제외됨 |
| `.pt` | 296 MB | 대부분 ChemBERTa-2 체크포인트. `repeated_cv/` 266 MB, `model_comparison/b2/` 일부 |
| `.ipynb` | 19.6 MB | [전수 탐색 노트북](full_library/whole_release.ipynb) 10 MB |

100 MB를 넘는 파일 두 개(`chembl_37_chemreps.txt.gz`, `.work/selection.sqlite`)는 이미 제외돼 있어 업로드를 막는 요인은 없다. 다만 690 MB는 clone이 느려 재생 시험(장 28)에 부담이므로, 코드와 manifest의 SHA-256으로 복원할 수 있는 `.pt` 체크포인트를 제외하면 추적 대상이 100 MB대로 줄어든다. 특히 `repeated_cv/tokenizer/runs/`(266 MB)는 보조 비교라 없어도 주 결과가 성립한다. 제외하면 `rebuild` 시 재학습 시간이 든다.

## ChEMBL 전수 선별과 최종 결과

| 폴더 | 무엇이 들어 있나 | 먼저 열 파일 |
|---|---|---|
| [full_library](full_library/) | ChEMBL 37 전체 2,921,148개 ID의 구조 유무 확인, 두 모델의 점수 계산, 골격별 대표 선발 | [전수 탐색 노트북](full_library/whole_release.ipynb) |
| [target_selection](target_selection/) | FECH 결핍형 EPP 표적 비교와 조절 방향, 문헌과 실험 구조 | [표적 비교표](target_selection/README.md) |
| [ro5_audit](ro5_audit/) | 전체 ChEMBL의 Lipinski 위반 수와 사유 | [전체 집계](ro5_audit/counts.csv) |
| [scaffold_quota](scaffold_quota/) | 골격별 최대 2·3개 선별에서 보존한 다양성과 세 후보의 구조 | [골격별 선별 결과](scaffold_quota/README.md) · [점수 없이 고른 ID별 골격 순번](scaffold_quota/release_scaffold_ranks.csv.gz) |
| [parallel_benchmark](parallel_benchmark/) | 같은 입력에서 직렬·2작업자 실행 비용과 결과 일치 비교 | [실측 보고](parallel_benchmark/README.md) |
| [selection_audit](selection_audit/) | 선별 단계 검산, ADMET 기준별 통과·제외와 후보 | [감사 워크북](selection_audit/선별_단계_감사.xlsx) · [기준별 후보 CSV](selection_audit/admet_scenario_candidates.csv) |
| [candidate_comparison](candidate_comparison/) | 활성 우선 경로 세 후보의 구조, 물성, 초기 측정 순위 | [후보별 수치](candidate_comparison/candidates.csv) |
| [model_selection_summary](model_selection_summary/) | 모델별 검증 오차, 순위 결정에 사용한 모델, 실제 적용 범위 | [모델 선택표 PDF](model_selection_summary/model_selection.pdf) |

**전수 결과를 추적할 때**

| 확인할 내용 | 위치 |
|---|---|
| 전체 ID와 모델별 점수화 범위 | [ChEMBL 원본 집계](full_library/source_manifest.json) · [랜덤 포레스트 계산 기록](full_library/results/score_manifest.json) · [Chemprop 계산 기록](full_library/chemprop_results/chemprop_manifest.json) |
| 최초 선발과 보정 경위 | [최초 후보 선발 기록](full_library/initial_review/README.md) · [기존 GlyT1 측정 기록을 추가로 확인한 과정](full_library/assay_review/README.md) |
| 보정 후 최종 선발 | [활성·물성 통과 모분자 24,962개](full_library/selection/qualified.csv.gz) · [W13 상한별 최종 세 후보](scaffold_quota/representatives.csv) · [보정 당시 골격당 1개 선발 기록](full_library/selection/) |
| 구조 다양성과 ID별 판정 | [W13 단계별 구조·골격 수](scaffold_quota/screening_funnel.csv) · [W13 전체 ID별 통과·제외 사유](scaffold_quota/id_decisions.csv.gz) · [전수 실험 그림](full_library/figures/) |

## 학습 데이터와 예비 실험

학습 자료 정제, 모델 학습·평가, 외부 구조 2,165개의 초기 선별은 [예비 실험 노트북](glyt1_screen.ipynb)에서 순서대로 볼 수 있다.

| 폴더 | 무엇이 들어 있나 | 먼저 열 파일 |
|---|---|---|
| [data](data/) | 사람 GlyT1 흡수 실험 원자료, 측정값 정제와 제외 사유 | [정제 단계별 집계](data/curation_flow.csv) |
| [model_results](model_results/) | 골격별 학습·검증·시험 분할, 모델별 예측값과 오차 | [모델별 성능](model_results/metrics.csv) |
| [screening](screening/) | 예비 라이브러리의 입력 구조와 후보 선별 결과 | [예비 선별 단계별 집계](screening/flow.csv) |
| [figures](figures/) | 학습·예비 실험의 예측값과 후보 구조 그림 | [시험 세트 예측 그림](figures/heldout_predictions.png) |

## 모델 성능과 외부 검증

| 폴더 | 무엇을 확인했나 | 먼저 열 파일 |
|---|---|---|
| [metrics_ranking](metrics_ranking/) | 새 문헌의 활성 분자를 순위와 이진 분류로 얼마나 잘 구별하는지 | [순위·분류 성능 그림](metrics_ranking/ranking_classification.png) |
| [week2_validation](week2_validation/) | 학습에 사용하지 않은 특허의 49개 분자에서 활성 기준을 판별하는지 | [특허별 결과](week2_validation/metrics.csv) |
| [retrospective_enrichment](retrospective_enrichment/) | 알려진 GlyT1 활성 분자가 상위 순위에 얼마나 모이는지 | [농축 곡선](retrospective_enrichment/enrichment.png) |
| [repeated_cv](repeated_cv/) | 골격 분할을 10번 바꿨을 때 성능과 후보 순위가 얼마나 달라지는지 | [반복 평가 그림](repeated_cv/repeated_performance.png) |
| [conformal_uncertainty](conformal_uncertainty/) | 각 후보의 활성 예측구간과 실측값의 구간 포함률 | [후보별 예측구간](conformal_uncertainty/candidate_intervals.csv) |
| [censored_training](censored_training/) | 부등호 측정에서 확정할 수 있는 활성·비활성 라벨을 추가한 효과 | [원래 분할의 성능](censored_training/original_metrics.csv) |
| [data_expansion](data_expansion/) | 사람 GlyT1 측정 데이터를 확장한 뒤의 성능 변화 | [데이터 확장 결과](data_expansion/expansion_results.png) |
| [model_comparison](model_comparison/) | 추가 분자 표현과 모델의 성능·후보 순위 | [모델 비교](model_comparison/comparison.png) · [물리화학 기술자와 LightGBM](model_comparison/b6/comparison.png) |

## 후보 선발 근거와 물성

| 폴더 | 무엇을 비교했나 | 먼저 열 파일 |
|---|---|---|
| [feedback](feedback/) | 후보 순위와 군집, 선발 기준의 민감도, 문헌별 오차, 예비·전수 계산 차이 | [모든 통과 후보의 순위와 군집](feedback/selection_rank_and_cluster_memberships.csv.gz) |
| [followup](followup/) | 후속 분석 ① 상위 3개 모의 스크리닝 ② 1위의 구조 비교 ③ GlyT1·GlyT2 측정 쌍 | [상위 3개 결과](followup/top3_enrichment.png) · [1위 후보 구조 비교](followup/case_structures.png) · [측정 쌍 집계](followup/glyt2_pair_summary.json) |
| [week1_diversity](week1_diversity/) | 세 자리에 점수 상위 후보와 구조 다양성을 고려한 후보를 넣었을 때의 차이 | [두 조합의 구조 비교](week1_diversity/comparison.png) |
| [filter_ablation](filter_ablation/) | 각 선발 조건이 후보 수, 골격 수와 실측 활성 회수에 미친 영향 | [조건별 결과 그림](filter_ablation/filter_ablation.png) |
| [glyt2_selectivity](glyt2_selectivity/) | 통과 후보의 GlyT1·GlyT2 예측 점수와 선택성 | [두 표적 예측 비교](glyt2_selectivity/selectivity.png) |
| [admet_full](admet_full/) | 통과 모분자 전체의 흡수·분포·대사·배설·독성 예측과 최종 후보별 위치 | [후보와 비토퍼틴 비교](admet_full/profile.png) |
| [synthetic_accessibility](synthetic_accessibility/) | 합성 접근성 점수와 조건에 따른 후보 우선순위 | [후보별 합성 접근성](synthetic_accessibility/accessibility.png) |

## 추가 화학 공간 탐색

| 폴더 | 탐색 범위 | 먼저 열 파일 |
|---|---|---|
| [generative](generative/) | REINVENT4로 1위 후보 주변에서 생성한 구조와 골격 | [생성물과 ChEMBL의 구조 분포](generative/chemical_space.png) |
| [external_libraries](external_libraries/) | 외부 라이브러리 4종을 선별하고 ChEMBL·REINVENT와 탐색 범위를 비교 | [라이브러리별 화학 공간 비교](external_libraries/library_comparison.png) |

## 도킹과 구조 검증

| 폴더 | 실험 순서와 판정 | 먼저 열 파일 |
|---|---|---|
| [week3_docking](week3_docking/) | GNINA로 실험 자세 재현, 대조군과 후보의 점수 비교 | [초기 도킹 검증 그림](week3_docking/docking_validation.png) |
| [docking_validation_followup](docking_validation_followup/) | 두 실험 구조에서 재도킹 자세와 고정 좌표 점수를 점검하고 추가 도킹 범위 판정 | [추가 실행 판정표](docking_validation_followup/decisions.csv) |
| [docking_8wfj](docking_8wfj/) | 8WFJ 구조에서 실측 억제력의 순서를 재현하는지 검증 | [대조군 검증 그림](docking_8wfj/validation.png) |
| [docking_engine_comparison](docking_engine_comparison/) | GNINA와 Vina의 재도킹 및 대조군 순위 비교 | [엔진 비교 그림](docking_engine_comparison/comparison.png) |
| [docking_ensemble](docking_ensemble/) | 9J8D·8WFJ의 자세 재현 비교. 9J8D 재도킹에서 검증을 종료한 근거 | [두 구조의 결과](docking_ensemble/comparison.png) |

## 공통 코드와 실행 환경

| 작업 | 파일 |
|---|---|
| 데이터 수집·정제 | [GlyT1 측정 수집](fetch_glyt1.py) · [측정 데이터 정제](prepare_data.py) · [모분자·골격 표준화](chemistry.py) |
| 모델 학습·예측 | [모델 코드](model.py) · [분할·선택 규칙](model_protocol.json) · [기본 패키지 목록](requirements.txt) |
| 예비 선별과 결과 그림 | [예비 라이브러리 수집](fetch_library.py) · [후보 선별](screen.py) · [참조물질·대표 후보 물성 예측](admet.py) · [그림 재생성](figures.py) |
