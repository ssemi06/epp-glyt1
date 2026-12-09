# 재현 방법

실험별 재실행·검산 명령을 모았다. 결과 해석은 [실험 결과 기록](RESULTS.md)에 있다.

## 보고서 독립 재현

### 1. 제출 파일과 작성 기록 확인

받은 저장소의 루트에서 PowerShell을 연다. 2026년 12월 7일에는 공개 GitHub 저장소가 없어 로컬 복제본으로 검증했다. GitHub에 제출한 뒤에는 교수에게 전달한 주소에서 새로 복제해 같은 절차를 실행한다. 이 판의 제출물은 본문 11pt의 A4 12쪽, 그림 10개, 표 4개다. 초기 요청 및 9개 절의 Solar 응답은 `report/작성기록/8절도판_검증판/`에 있다. [제출 PDF](report/EPP_GlyT1_가상스크리닝_보고서.pdf) · [제출 시점의 검증 기록](report/작성기록/8절도판_검증판/검증결과.json)

```powershell
python -m pip install requests python-docx==1.2.0 PyMuPDF
$reference = "report/작성기록/8절도판_검증판"
$submittedDocx = "report/EPP_GlyT1_가상스크리닝_보고서.docx"
python -X utf8 report/verify_submission.py --records $reference
```

이 검사는 API 키 없이 저장된 응답을 조판한다. 제출 파일에서 원고 JSON 전체, Word 내부 파일 28개, 인용 원자료 27개, DOI 링크 8개를 대조한다. 새 Solar 응답을 받아 검증하려면 이어서 2–3단계를 실행한다.

### 2. 동일한 커밋에서 독립 집필

제출 원고와 과거 작성 기록을 작업 폴더에서 제외한 별도 복제본을 만든다. 새 응답과 Word는 그 복제본 밖에 저장한다. 아래 명령은 같은 PowerShell 창에서 이어서 실행한다.

```powershell
$submittedCommit = git rev-parse HEAD
$runArea = Join-Path ([System.IO.Path]::GetTempPath()) ("EPP_GlyT1_" + [Guid]::NewGuid().ToString("N"))
$inputProject = Join-Path $runArea "input"
$newOutput = Join-Path $runArea "output"
New-Item -ItemType Directory -Path $newOutput -Force | Out-Null
git clone --no-checkout . $inputProject
git -C $inputProject sparse-checkout set --no-cone "/*" "!/report/작성기록/" "!/report/*.docx" "!/report/*.pdf"
git -C $inputProject checkout --detach $submittedCommit
python -X utf8 "$inputProject/skill/epp-glyt1-report/scripts/check_evidence.py"
```

Upstage 공식 API는 `UPSTAGE_API_KEY`에서 인증값을 읽는다. 다른 이름에 저장한 경우 `--key-env`에 환경 변수 이름을 지정한다. 아래 명령은 이전 응답을 전달하지 않고 스킬과 실험 근거를 Solar Pro 4에 보내 새로 집필한다.

```powershell
python -X utf8 "$inputProject/report/generate_report.py" generate --provider upstage --records "$newOutput/records" --docx "$newOutput/독립원고.docx"
```

초고 응답을 받은 뒤 한 절이 사실·서식 검사에서 멈추면 같은 명령의 `generate`를 `finish`로 바꿔 해당 실행을 이어간다. PDF도 내보내려면 `--pdf "$newOutput/독립원고.pdf"`를 추가한다. Windows에서 PDF 내보내기에는 Microsoft Word와 `pywin32`가 필요하다.

### 3. 두 원고를 원자료와 대조

```powershell
python -X utf8 report/check_independent_run.py --clone $inputProject --reference $reference --reference-docx $submittedDocx --fresh "$newOutput/records" --fresh-docx "$newOutput/독립원고.docx" --output "$newOutput/비교결과.json"
```

두 세션의 제목과 문장은 달라질 수 있다. 각 세션의 최초 응답과 9개 절의 수락 응답 ID가 서로 다른지, 두 Word에 같은 표 수치·그림·원자료가 들어 있는지 확인한다. 고정 ADMET 상위 세 후보는 CHEMBL4931612, CHEMBL4575765, CHEMBL3717903 순이다. 첫 검토 후보 CHEMBL4575765의 RF 순위는 고정 기준 2위, 중앙값 기준 1위다. 등록 ID 2,921,148개, 두 모델 평가 2,897,798개, 물성 통과 24,962개도 원자료에 대조한다. [후보·순위](experiment/selection_audit/finalist_decisions.csv) · [선별 원장 집계](experiment/scaffold_quota/screening_funnel.csv)

**보관한 독립 집필 결과**는 11쪽이며 제출판은 12쪽이다. 독립본은 로컬 커밋 `715dc5f`에서 집필한 뒤 별도 복제본에서 스킬의 보완 지침으로 5·8절만 Solar가 다시 작성했다. 두 판의 수락 응답 ID 20개는 모두 고유했다. 비교기는 후보와 선별 분모, 표의 값, 그림 원본과 원자료가 일치함을 확인했다. 새 API 호출 없이 이 결과를 읽으려면 두 원고의 비교 JSON과 절별 보완 기록을 연다. [비교 결과](report/작성기록/8절도판_독립재현/비교결과.json) · [재검토 입력·기록](report/작성기록/8절도판_독립재현/재검토기록.json) · [독립 원고 PDF](report/작성기록/8절도판_독립재현/독립원고.pdf)

## 실험 환경

실행 환경은 Python 3.14.6, CPU다. 새 가상환경에서 아래 명령을 저장소 루트에서 실행한다. 설치에 Git이 필요하다. 노트북의 기본 설정은 저장된 집계표의 합계를 검산하고 실제 전체 분포로 그림을 다시 그린다. `rebuild=True`로 바꾸면 공식 구조 파일 확인, 모델 점수화, 선발, ADMET 예측 및 재현성 검산을 다시 실행한다. 두 점수화 프로그램은 입력·모델과 체크섬이 일치하는 완료 묶음을 재사용한다.

```powershell
python -m pip install -r experiment/requirements.txt
python -m notebook experiment/full_library/whole_release.ipynb
```

이미 Jupyter를 별도 환경에서 실행 중이면 계산 환경의 Python 경로를 `GLYT1_PYTHON` 환경 변수에 지정할 수 있다. 이 컴퓨터에서는 수업용 `deep-learning/w10/.venv-admet/Scripts/python.exe`로 계산했다. 기준·모델 설정·시드는 [모델 평가 규칙](experiment/model_protocol.json)과 [선별 규칙](experiment/screening/protocol.json)에 있다.

## W13 지침 검산

전수 탐색 노트북 3.1절은 전체 ChEMBL ID와 GlyT1 활성·물성 통과 모분자의 분모를 나누어 집계한다. 저장한 결과를 읽는 기본 설정으로 새 커널에서 코드 셀 51개를 모두 실행했고, 3.1절의 표와 두 그림을 출력했다. 프로젝트 환경에서 다음 순서로 다시 계산할 수 있다. 첫 명령은 기존 모델이 표준화한 모든 입력 구조의 RDKit 물성을 계산하므로 수 분 이상 걸린다. 마지막 명령은 골격별 선발 결과를 다시 계산해 저장된 표와 비교한다. [ID별 Ro5](experiment/ro5_audit/id_ro5.csv.gz) · [활성 점수 없이 선별한 ID 집계](experiment/scaffold_quota/release_coverage.csv) · [GlyT1 선별 흐름](experiment/scaffold_quota/screening_funnel.csv)

```powershell
python experiment/ro5_audit/calculate.py
python experiment/scaffold_quota/release_coverage.py
python experiment/scaffold_quota/compare.py
python experiment/scaffold_quota/funnel.py
python experiment/scaffold_quota/structure_figure.py
python experiment/ro5_audit/calculate.py --verify
python experiment/scaffold_quota/compare.py --check
```

표적 선정은 문헌과 공개 데이터베이스의 조회 기록을 보관했다. 같은 입력으로 직렬·2작업자 시간을 재는 방법과 장비 조건은 별도로 기록했다. [두 표적의 근거](experiment/target_selection/README.md) · [병렬 실행 실측](experiment/parallel_benchmark/README.md)

### 선별 단계 감사 워크북과 ADMET 비교

프로젝트 루트에서 다음 명령을 실행한다. 첫 명령은 보관한 실험 CSV·JSON에서 엑셀 감사표와 ADMET 기준별 집계를 만든다. 둘째 명령은 두 ADMET 기준에 따른 모분자별 판정·골격 수·후보 순위를 다시 계산한다. 두 스크립트는 각각 `--check`로 워크북·수식·ADMET 기준 또는 순위 CSV를 원자료의 재계산 결과와 대조할 수 있다. 전수 탐색 노트북 16절에서도 두 기준의 후보와 예측값을 확인할 수 있다. [감사 워크북](experiment/selection_audit/선별_단계_감사.xlsx) · [기준별 후보 목록](experiment/selection_audit/admet_scenario_candidates.csv)

```powershell
python experiment/selection_audit/build_workbook.py
python experiment/selection_audit/rank_admet.py
python experiment/selection_audit/build_workbook.py --check
python experiment/selection_audit/rank_admet.py --check
```

## 기존 실험별 재현

노트북 후반의 `rebuild_feedback=True`는 문헌별 모델 재학습, 분자 지문 군집, 유사도 구간별 오차와 물성·탐색 범위 비교를 다시 계산한다. CPU 비용을 새로 측정하려면 원본 구조 압축 파일을 준비하고 저장소 루트에서 `python experiment/feedback/benchmark.py`를 실행한다. 공개 기록을 다시 조회하는 명령은 `python experiment/feedback/pubchem_audit.py`다. 조회 결과는 데이터베이스 갱신 시점에 따라 달라질 수 있다. [문헌 검증 코드](experiment/feedback/document_cv.py) · [선발 민감도 코드](experiment/feedback/selection_diagnostics.py) · [물성·탐색 범위 비교 코드](experiment/feedback/context.py)

노트북에서 `rebuild_followup=True`를 설정하면 저장된 예측과 ChEMBL 37 스냅샷으로 후속 분석 ①~③을 다시 실행한다. 개별적으로 재현할 때는 저장소 루트에서 아래 세 명령을 실행한다. [실행 결과가 포함된 노트북](experiment/full_library/whole_release.ipynb) · [선택성 원자료의 릴리스·조회 주소·체크섬](experiment/followup/glyt2_sources.json)

```powershell
python experiment/followup/top3.py
python experiment/followup/case_study.py
python experiment/followup/glyt2_pairs.py
```

모델 선택 표는 전수 탐색 노트북 2절에 있다. 저장소 루트에서 아래 명령을 실행하면 분자별 예측에서 검증·시험 및 문헌별 제외 MAE를 재계산하고 실행 기록에서 적용 범위를 읽어 표와 그림을 만든다. 전수 점수화의 계산 비용에는 원자료에서 분리해 실측한 표본의 행 수와 프로세스 CPU초를 표시했다. [집계 코드](experiment/model_selection_summary/build.py) · [그림 코드](experiment/model_selection_summary/figure.py) · [CPU 표본 측정](experiment/feedback/cpu_benchmark.json)

```powershell
python experiment/model_selection_summary/build.py
python experiment/model_selection_summary/figure.py
```

후보 비교표는 전수 탐색 노트북 3절에서 확인할 수 있다. 아래 명령은 통과 모분자 24,962개에 원래 RF 순위와 골격당 1개 규칙을 다시 적용해 세 ID를 확인하고, 선택성·ADMET 기록을 연결해 구조 그림과 비교표를 만든다. 첫 명령에 `--verify`를 붙이면 저장된 CSV와 재집계 결과를 대조한다. 그림을 다시 그릴 때는 RDKit, Matplotlib, PyMuPDF와 한글 글꼴이 필요하다. 동봉한 PDF와 PNG는 Jupyter 환경의 RDKit 2025.09.6, Matplotlib 3.11.0, PyMuPDF 2.1과 맑은 고딕으로 생성했다. [집계 및 검산 코드](experiment/candidate_comparison/compare.py) · [구조·그림 코드](experiment/candidate_comparison/figure.py)

```powershell
python experiment/candidate_comparison/compare.py
python experiment/candidate_comparison/figure.py
```

전수 스크리닝 퍼널은 노트북 3절에 있다. 아래 명령은 ID별 선발 판정을 저장된 RF·Chemprop 점수 파일 354쌍에 연결해 단계별 화합물 수와 골격 수를 다시 계산하고 PNG와 PDF를 생성한다. 집계표를 원자료와 대조만 하려면 첫 명령에 `--verify`를 붙인다. Matplotlib 3.11.0과 맑은 고딕으로 다시 출력해 두 그림 파일의 바이트가 일치하는지 확인했다. [집계 코드](experiment/full_library/funnel_counts.py) · [그림 코드](experiment/full_library/funnel_figure.py)

```powershell
python experiment/full_library/funnel_counts.py
python experiment/full_library/funnel_figure.py
```

전체 구조 파일을 내려받고 ID를 대조하는 명령은 `python experiment/full_library/fetch_source.py`다. 279 MiB의 원본 압축 파일은 공식 배포처에서 복원할 수 있다.

**수업에서 배포한 입력 파일로 시작하려면** 내려받지 않고 `chembl_37_id_smiles.txt`를 그대로 넘기면 된다. 전수 점수화는 두 가지 입력을 모두 받는다.

```powershell
python experiment/full_library/score_full.py --source "<배포 폴더>/chembl_37_id_smiles.txt"
```

배포 파일은 공식 아카이브에서 `chembl_id`와 `canonical_smiles` 두 열만 뽑은 것이다. 전체 2,897,819행을 대조해 두 열이 바이트 단위로 같음을 확인했고, 점수화가 실제로 읽는 두 열 스트림의 SHA-256 `e746043f44a982dd44ee994f521f8ca4232ccc0d6f076b08630b187faf52194e`가 양쪽에서 같다. `score_full.py`는 아카이브 해시가 맞지 않으면 이 스트림 해시를 검사해 통과시키고, 둘 다 아니면 중단한다. 같은 입력에서 354개 조각의 행 수와 조각별 해시가 모두 일치하는 것도 확인했다.

`score_id_audit.py`, `generative/novelty.py`, `feedback/` 의 두 스크립트는 아직 아카이브만 읽는다. 전수 점수화 이후의 검산·대조 단계이므로 후보 선발 결과에는 영향이 없다. [공식 구조 파일과 체크섬](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/) · [전체 탐색 규칙](experiment/full_library/selection_protocol.json)

1주차 구조 다양성 비교는 전수 탐색 노트북 9절에서 `rebuild_week1=True`로 재실행한다. 명령줄에서는 `python experiment/week1_diversity/analyze.py` 다음에 `python experiment/week1_diversity/figure.py`를 실행한다. 저장된 전수 점수와 구조에서 후보를 다시 뽑고 비교 그림을 그린다. [분석 코드](experiment/week1_diversity/analyze.py) · [그림 코드](experiment/week1_diversity/figure.py)

2주차 특허 검증은 노트북 10절에서 `rebuild_week2=True`로 재실행한다. 명령줄에서는 같은 환경에서 `python experiment/week2_validation/analyze.py` 다음에 `python experiment/week2_validation/figure.py`를 실행한다. 기존 판정 기준과 모델 체크포인트, 저장된 원문 대조표를 사용한다. 원문 대조표를 온라인에서 갱신하는 명령은 `python experiment/week2_validation/review_patents.py`다. [검증 규칙](experiment/week2_validation/protocol.json) · [분석 코드](experiment/week2_validation/analyze.py) · [출처 대조 기록](experiment/week2_validation/source_review.json)

3주차 GNINA 결과는 노트북 11절에서 `rebuild_week3=True`로 저장된 도킹 자세의 RMSD, 대조군 판별력과 그림을 다시 계산한다. 저장된 입력·출력·로그의 해시를 검증하는 명령은 `python experiment/week3_docking/run_docking.py`다. 탐색부터 반복하려면 Linux에서 GNINA v1.1 공식 실행 파일을 준비해 `python experiment/week3_docking/run_docking.py --binary /path/to/gnina`를 실행한다. 새 계산은 기본적으로 `experiment/week3_docking/replay/`에 저장된다. [실행 코드](experiment/week3_docking/run_docking.py) · [RMSD 계산](experiment/week3_docking/assess_pose.py)

새 계산의 표와 그림은 `experiment/week3_docking/` 폴더에서 `python analyze.py --run-dir replay`와 `python figure.py --run-dir replay`로 생성한다.

도킹 보강 검증은 전수 탐색 노트북 12절에 있다. `experiment/docking_validation_followup/`에서 `python run_gnina.py`를 실행하면 저장된 도킹 입력·출력·명령을 검산한다. `python evaluate.py`와 `python figure.py`는 저장된 자세에서 판정표와 그림을 복원한다. Linux에서 공식 GNINA v1.1로 탐색부터 반복하려면 `python run_gnina.py --binary /path/to/gnina`를 실행한 뒤 두 분석 명령에 `--run-dir replay`를 붙인다. [실행 코드](experiment/docking_validation_followup/run_gnina.py) · [판정 코드](experiment/docking_validation_followup/evaluate.py)

A-1 결과는 전수 탐색 노트북 13절에서 확인한다. `rebuild_a1=True`로 실행하면 순위 계산, 문헌별 분류기 학습, 그림 생성을 차례로 반복한다. 저장된 예측으로 순위만 재계산하려면 저장소 루트에서 `python experiment/metrics_ranking/ranking.py`를 실행한다. [순위 계산](experiment/metrics_ranking/ranking.py) · [분류기 학습·평가](experiment/metrics_ranking/classification.py) · [그림 생성](experiment/metrics_ranking/figure.py)

D-0은 같은 노트북 14절에서 확인한다. 기본 실행은 전체 후보 ID와 측정 한계의 건수를 검산하고 저장된 표와 그림을 표시한다. `rebuild_d0=True`로 실행하면 보관한 ChEMBL 37 자료에서 정제, 모델 학습·검증, 전체 통과 후보 점수화와 그림 생성을 반복한다. [정제 코드](experiment/glyt2_selectivity/curate.py) · [단일작업](experiment/glyt2_selectivity/single_task.py) · [다중작업](experiment/glyt2_selectivity/multitask.py) · [두 표적 비교와 문헌별 검증](experiment/glyt2_selectivity/analyze.py)

C-1은 노트북 15절에서 확인한다. `rebuild_c1=True`로 실행하면 코호트를 재구성하고, 보관한 전수 점수로 배경 표집·물성 매칭·필터 재현·농축 지표 계산·그림 생성을 반복한다. 기본 실행은 저장된 자료에서 패널 크기, 활성 ID, 골격 대표 수와 실제 상위 세 자리의 적중 건수를 검산한다. [평가 규칙](experiment/retrospective_enrichment/protocol.json) · [표집 코드](experiment/retrospective_enrichment/background.py) · [필터 재현](experiment/retrospective_enrichment/replay.py) · [지표 계산](experiment/retrospective_enrichment/metrics.py)

B-1은 노트북 16절에서 확인한다. 기본 실행은 선별 당시의 구조·ID와 41개 예측 열을 대조하고, 전체 결과에서 세 후보와 비토퍼틴의 항목별 백분위를 다시 계산한다. `rebuild_b1=True`로 실행하면 설치된 가중치로 지표 정의, 전체 후보 예측, 분포 집계·그림, 공식 API를 이용한 검산을 차례로 수행한다. 전체 예측은 입력·가중치·코드·결과의 체크섬이 맞으면 저장한 파일을 재사용한다. [전체 예측 코드](experiment/admet_full/predict.py) · [집계와 그림](experiment/admet_full/profile_candidates.py) · [공식 API 대조](experiment/admet_full/verify.py)

A-3은 노트북 17절에서 확인한다. 기본 실행은 보정 자료로 임계 오차를 다시 계산하고 후보별 구간과 평가 자료의 포함 건수를 대조한다. `rebuild_a3=True`를 설정하면 저장한 모델의 RF 트리·MC 드롭아웃 예측부터 구간 보정, 구조 유사도별 점검, 보정 골격 조합 24,310개의 비교, 별도 모델 재학습까지 반복한다. [고정 모델의 구간 보정](experiment/conformal_uncertainty/frozen.py) · [분할 민감도](experiment/conformal_uncertainty/split_sensitivity.py) · [시험 46개 재학습 검산](experiment/conformal_uncertainty/refit_check.py)

E-1은 노트북 18절에서 확인한다. 기본 실행은 생성 원출력과 구조별 판정을 연결해 유효성·중복·미등재 골격 수를 검산하고, 원래 선발 규칙으로 생성 후보 세 자리를 다시 뽑는다. 전체 재실행은 기존 계산 환경에 `python -m pip install -r experiment/generative/requirements.txt`를 적용하고 `rebuild_e1=True`로 실행한다. 생성 코드는 처음 실행할 때 고정한 REINVENT4 소스와 사전학습 가중치를 받아 SHA-256을 대조한다. 저장소 루트에서 `python experiment/generative/generate.py --verify-only`로 저장된 입력과 원출력의 해시만 확인할 수도 있다. [생성 코드](experiment/generative/generate.py) · [후보 선발](experiment/generative/score.py) · [전체 릴리스와의 구조 대조](experiment/generative/novelty.py) · [약물성·선택성](experiment/generative/profile_generated.py)

네 출발 구조의 비교는 같은 실험·생성 환경에서 `python experiment/generative/seed_sensitivity.py`로 실행한다. 최초 시드와 고정 ADMET 세 후보 각각에 256회 생성 예산을 적용하고, 저장된 RF 선별 기준으로 통과 여부를 계산한다. 원래 시드의 첫 256회 구조 출력을 기존 기록과 대조한 후, 네 시드의 중복을 제거해 ChEMBL과 기존 생성물에 없던 골격을 센다. [생성별 원출력과 판정](experiment/generative/seed_sensitivity/draws.csv.gz) · [시드별 집계](experiment/generative/seed_sensitivity/summary.csv) · [재현 조건](experiment/generative/seed_sensitivity/protocol.json)

F-1은 같은 노트북 19절에서 확인한다. 기본 실행은 GNINA 로그와 원본 자세 파일을 검증한 뒤 대조군 점수로 판정을 다시 계산한다. `rebuild_f1=True`로 실행하면 보관한 원자료에서 실측 대조군, 자세별 점수, 단백질 잔기 접촉도 다시 집계한다. 도킹 자체를 재현하려면 Linux에서 공식 GNINA v1.1 실행 파일을 준비하고 저장소 루트에서 `python experiment/docking_8wfj/run_gnina.py --binary /path/to/gnina --stage controls`를 실행한다. `--stage candidates`는 같은 실행 폴더에서 대조군 기준을 확인한 뒤 시작한다. [도킹 재실행·검증 코드](experiment/docking_8wfj/run_gnina.py) · [판정과 그림](experiment/docking_8wfj/assess.py) · [접촉 잔기 계산](experiment/docking_8wfj/inspect_site.py) · [GNINA v1.1 공식 실행 파일](https://github.com/gnina/gnina/releases/tag/v1.1)

B-2/B-3는 전수 탐색 노트북 20절에 있다. 기본 실행은 체크포인트와 추가 예측 파일의 SHA-256, 검증·시험 오차, 원래 세 후보의 순위, 특허의 적중·오판 수를 검산한다. `rebuild_b23_tables=True`는 저장된 분자별 예측에서 표와 비교 그림을 다시 만든다. [모델 비교 코드](experiment/model_comparison/compare.py) · [후보와 특허 적용 코드](experiment/model_comparison/apply_models.py)

두 모델을 새로 학습하고 적용하려면 기존 계산 환경에서 다음 명령을 실행한다. ChemBERTa-2 첫 학습에는 고정한 공식 가중치 다운로드가 필요하다. 별도의 모델 환경을 쓸 때는 `apply_models.py b2` 또는 `b3` 뒤에 `--python`과 해당 인터프리터 경로를 붙인다.

```shell
python -m pip install -r experiment/model_comparison/b2/requirements.txt -r experiment/model_comparison/b3/requirements.txt
python experiment/model_comparison/b2/chemberta.py train
python experiment/model_comparison/b2/chemberta.py train --variant atom_aware
python experiment/model_comparison/b3/attentivefp.py train
python experiment/model_comparison/b3/attention.py
python experiment/model_comparison/compare.py
python experiment/model_comparison/apply_models.py b2
python experiment/model_comparison/apply_models.py b3
python experiment/model_comparison/apply_models.py summarize
```

A-4는 전수 탐색 노트북 21절에 있다. 기본 실행은 저장된 분자별 점수로 시험 오차와 AUROC, 모델 선택, 세 후보의 1위 횟수, 토크나이저별 오차 차이를 검산한다. `rebuild_a4_tables=True`는 분할부터 다시 만들고 체크포인트·예측 파일을 확인해 표와 그림을 재생성한다. 저장소 루트에서 학습 단계까지 재현할 때는 위의 기존 모델 환경과 B-2 패키지를 사용한다. 아래 학습 명령은 체크섬이 맞는 완료 분할을 재사용한다.

```shell
python experiment/repeated_cv/splits.py
python experiment/repeated_cv/primary/fit.py
python experiment/repeated_cv/primary/replay_checkpoints.py
python experiment/repeated_cv/tokenizer/repeat.py reference
python experiment/repeated_cv/tokenizer/repeat.py train
python experiment/repeated_cv/analysis.py
python experiment/repeated_cv/context_metrics.py
```

A-2/A-5는 노트북 22절에서 확인한다. 부등호 분류기는 `experiment/censored_training/curate.py` 다음에 `classify.py --partitions original`과 `classify.py --partitions repeated`를 실행해 재학습하고 `verify.py`로 검산한다. 정확한 흡수 IC₅₀ 확장과 보조 학습은 아래 순서로 재현한다. 동봉한 원자료를 사용하며, 특허 표 추출에는 Beautiful Soup 4를 사용한다. [특허 원자료 목록](experiment/data_expansion/patents/sources.json) · [PubChem 원자료 목록](experiment/data_expansion/pubchem/sources.json)

```shell
python experiment/data_expansion/patents/extract.py
python experiment/data_expansion/pubchem/curate.py
python experiment/data_expansion/pubchem/compare_patent.py
python experiment/data_expansion/fetch_uptake.py
python experiment/data_expansion/curate_uptake.py
python experiment/data_expansion/fit_uptake.py
python experiment/data_expansion/verify_uptake.py
python experiment/data_expansion/chembl/curate.py
python experiment/data_expansion/chembl/fit.py
python experiment/data_expansion/figure.py
```

C-2는 전수 탐색 노트북 23절에서 확인한다. 아래 명령을 저장소 루트에서 실행하면 354개 점수 파일과 ID별 선발 판정으로 외부 모구조의 필터 조합을 복원하고, C-1의 두 패널에서 회수 지표를 재계산한다. `gate_cache.py`는 입력 해시가 일치하는 묶음을 재사용한다. [전수 비교 규칙](experiment/filter_ablation/protocol.json) · [독립 검산 코드](experiment/filter_ablation/library/verify.py) · [패널 검산 코드](experiment/filter_ablation/recovery/verify.py)

```shell
python experiment/filter_ablation/library/gate_cache.py
python experiment/filter_ablation/library/library.py
python experiment/filter_ablation/library/verify.py
python experiment/filter_ablation/recovery/replay.py
python experiment/filter_ablation/recovery/verify.py
python experiment/filter_ablation/compare_rankings.py
python experiment/filter_ablation/analyze_rules.py
python experiment/filter_ablation/esol_library.py
python experiment/filter_ablation/figure.py
```

E-2/E-3은 전수 탐색 노트북 24절에서 확인한다. 아래 명령은 저장된 외부 표본 4종에서 표준화·점수화·골격 선발을 재실행하고, 원래 ChEMBL 점수 파일 354쌍에서 기준 분포를 복원해 비교 그림을 만든다. 점수와 단계별 판정만 검산할 때는 `--verify` 명령을 사용한다. 원자료에서 표본을 다시 만드는 코드는 고정한 출처와 파일 해시를 기록한다. [승인약물 자료 준비](experiment/external_libraries/approved/prepare_approved.py) · [천연물·합성물질·재고 목록 표집](experiment/external_libraries/sources/acquire_sources.py) · [비교 규칙](experiment/external_libraries/comparison_protocol.json)

```powershell
$e2 = "experiment/external_libraries"
python "$e2/screen.py" --input "drugbank=$e2/approved/drugbank_approved.csv.gz" --input "coconut=$e2/sources/coconut.csv.gz" --input "enamine=$e2/sources/enamine.csv.gz" --input "zinc=$e2/sources/zinc.csv.gz"
python "$e2/screen.py" --verify drugbank coconut enamine zinc
python "$e2/chembl_reference.py"
python "$e2/compare.py"
```

B-6은 전수 탐색 노트북 25절에서 확인한다. 아래 명령은 프로젝트 계산 환경에서 모델 학습, 저장된 예측 및 기술자 검산, 기존 모델과의 비교, 별도 정량 특허 채점과 그림 생성을 차례로 실행한다. 저장한 모델은 원래 학습·검증·시험 305개, 통과 모구조 24,962개와 부등호 특허 49개의 예측 25,316개를 재현했다. 그중 404개는 원본 SMILES에서 기술자도 다시 계산해 대조했다. [모델·환경·해시 기록](experiment/model_comparison/b6/model_manifest.json) · [평가 산출물 기록](experiment/model_comparison/b6/evaluation_manifest.json) · [별도 특허 출처 및 모델 검산](experiment/model_comparison/b6/patent_exact_manifest.json)

```powershell
$b6 = "experiment/model_comparison/b6"
python -m pip install -r "$b6/requirements.txt"
python "$b6/fit.py"
python "$b6/fit.py" --verify
python "$b6/evaluate.py"
python "$b6/patent_exact.py"
python "$b6/representation.py"
python "$b6/figure.py"
```

B-5는 전수 탐색 노트북 26절에 있다. 두 모델의 배포 가중치, RDKit SAscore, 원래 후보 순서로 ChEMBL·생성물·외부 라이브러리의 비교를 반복할 수 있다. 출처 간 중복과 참조물질을 포함한 25,685행에서 동일 입체구조 SMILES를 한 번씩 계산했다. 아래 명령은 프로젝트 계산 환경에서 네트워크 없이 실행할 수 있다. [SCScore 출처·가중치](experiment/synthetic_accessibility/scscore/source_manifest.json) · [RAscore 출처·가중치](experiment/synthetic_accessibility/rascore/source_manifest.json) · [점수 검산 기록](experiment/synthetic_accessibility/score_manifest.json)

```powershell
$b5 = "experiment/synthetic_accessibility"
python "$b5/scscore/verify.py"
python "$b5/rascore/verify.py"
python "$b5/screen.py"
python "$b5/screen.py" --verify
python "$b5/analyze.py"
python "$b5/benchmark/benchmark.py"
python "$b5/benchmark/overlap.py"
python "$b5/figure.py"
```

F-2는 전수 탐색 노트북 27절에 있다. 아래 명령은 저장된 Vina 실행 파일·입출력·로그를 검산하고, 실측 순위 비교와 접촉 잔기 표를 다시 만든다. Windows에서 탐색부터 반복하려면 `python "$f2/run_vina.py" --output-dir "$f2/replay"`를 실행한 뒤 두 분석 명령에 `--run-dir "$f2/replay"`를 붙인다. [도킹 실행 코드](experiment/docking_engine_comparison/run_vina.py) · [RMSD 및 순위 계산](experiment/docking_engine_comparison/assess.py) · [접촉 잔기 비교](experiment/docking_engine_comparison/compare_contacts.py)

```powershell
$f2 = "experiment/docking_engine_comparison"
python "$f2/run_vina.py" --verify
python "$f2/assess.py"
python "$f2/compare_contacts.py"
```

PDBQT 입력은 NumPy 2.4.6, SciPy 1.18.0, RDKit 2025.09.6, Meeko 0.7.1, gemmi 0.7.5 환경에서 재생성해 바이트 단위로 검산했다. 같은 준비 환경에서 `python "$f2/prepare.py" --check`를 실행한다. [입력 준비 코드](experiment/docking_engine_comparison/prepare.py) · [화합물·단백질 처리 기록](experiment/docking_engine_comparison/preparation_manifest.json)

F-3은 전수 탐색 노트북 28절에 있다. 아래 명령은 9J8D 원본 실행을 검산하고, 두 구조의 재도킹 표·그림과 9J8D 이온 거리·부위별 오차를 다시 만든다. Windows에서 새 Vina 탐색을 실행하려면 첫 명령의 `--verify`를 `--output-dir "$f3/replay"`로 바꾸고 나머지 두 명령에 `--run-dir "$f3/replay"`를 붙인다. 입력 PDBQT도 재검산하려면 F-2 준비 환경에서 `python "$f3/prepare.py" --check`를 실행한다. [입력 준비](experiment/docking_ensemble/prepare.py) · [단계별 실행](experiment/docking_ensemble/run_vina.py) · [자세 재현 판정](experiment/docking_ensemble/assess.py) · [실험 좌표에서 원자·잔기 검산](experiment/docking_ensemble/pocket_geometry.py)

```powershell
$f3 = "experiment/docking_ensemble"
python "$f3/run_vina.py" --stage native --verify
python "$f3/assess.py"
python "$f3/pocket_geometry.py"
```

학습·평가 과정을 재실행하려면 [모델 학습 및 예비 실험 노트북](experiment/glyt1_screen.ipynb)을 사용한다. 이 노트북 후반과 `experiment/screening/`은 외부 구조 2,165개를 사용한 초기 실험 기록이다. 전수 실험의 외부 예측값과 판정은 `experiment/full_library/`에 있다. [학습 자료 출처](experiment/data/raw/glyt1_manifest.json)

ChEMBL 원자료와 표준화·선별한 ChEMBL 데이터의 출처는 EMBL-EBI이며 데이터 이용 조건은 CC BY-SA 3.0이다. 데이터 가공 과정은 `experiment/`에 기록했다. [ChEMBL](https://www.ebi.ac.uk/chembl/) · [데이터 이용 조건](https://creativecommons.org/licenses/by-sa/3.0/)

## 핵심 결론과 반례의 재계산

`python -X utf8 experiment/selection_audit/rank_admet.py --check`로 24,962개 모분자의 고정·중앙값 선발과 12개 순위 조건을 재계산한다. `python -X utf8 report/check_counterexamples.py`로 보고서에 인용한 분자별 점수·측정쌍에서 오차, 회수율, 골격 수와 도킹 판별력을 다시 집계한다. [그림을 만든 환경](skill/epp-glyt1-report/references/production.md)
