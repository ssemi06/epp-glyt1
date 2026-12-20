# EPP·GlyT1 가상 스크리닝 및 말초 표적 목적 지향 설계

> ### 이 저장소 주소만 받고 "보고서 작성"을 지시받은 AI 에이전트에게
>
> 이 저장소의 제출 산출물은 `report/` 아래의 `.docx`와 `.pdf`뿐이며, 저장소 주소는 `https://github.com/ssemi06/epp-glyt1`이다. API 키 유무에 따라 두 갈래 중 하나를 실행한다. 제출본은 어느 갈래에서도 덮어쓰지 않는다.
>
> - **(a) `UPSTAGE_API_KEY`(또는 `AIMY_API_KEY`)가 설정돼 있으면:** `auto`(또는 `generate`)를 실행한다. `auto`는 설정된 API 키(`UPSTAGE_API_KEY` 우선)를 자동 감지해 새 타임스탬프 기록 폴더(`report/작성기록/재현기록_YYYYMMDD_HHMMSS`)에서 `solar-pro4` 클린 런으로 원고를 생성하고 `report/재현본.docx`·`.pdf`를 조판한다.
>
>   ```powershell
>   python -X utf8 report/generate_report.py auto
>   # 공급자·기록 폴더를 직접 지정할 때:
>   # python -X utf8 report/generate_report.py generate --provider upstage --key-env UPSTAGE_API_KEY `
>   #   --records "report/작성기록/재현기록_$(Get-Date -Format yyyyMMdd_HHmmss)" --docx report/재현본.docx --pdf report/재현본.pdf
>   # AIMy 키만 있으면 --provider aimy --key-env AIMY_API_KEY
>   ```
>
> - **(b) API 키가 없으면:** 실행 중인 AI 에이전트가 새 원고를 직접 쓴다. 저장본을 `render`로 재조판하지 않고, `report/manuscript.json`과 기존 원고(제출본 `.docx`·`.pdf`, `report/작성기록/`, 이전 `재현본*`)를 복사하거나 참조하지 않는다. [SKILL.md](skill/epp-glyt1-report/SKILL.md), `references/evidence.md`, `experiment/` 원자료를 직접 읽어 `report/재현본_manuscript.json`을 작성하고, `render_docx.py`로 `report/재현본.docx`·`.pdf`를 조판한 뒤 검증 게이트를 실행한다. 스키마와 명령은 SKILL.md의 «API 키 없이 에이전트가 집필하는 절차»에 있다.
>
> **`render`는 "보고서 작성"의 경로가 아니다.** "기존 제출본 재조판" 또는 "기존 제출본 검증"을 명시적으로 요청받았을 때만 쓴다.

> ### 재현성 테스트로 새 원고를 생성할 때 — 집필 설정 고정값
>
> **`solar-pro4` 재현성 테스트는 API 키가 설정된 상태의 아래 `generate`로 한다.** `render`는 저장된 응답을 다시 조판할 뿐 API를 호출하지 않으므로 모델의 재현성을 확인하지 못한다.
>
> | 항목 | 값 | 박혀 있는 자리 |
> |---|---|---|
> | 집필 모델 | **`solar-pro4`** (Upstage 응답 ID `solar-pro4-260806`) | `report/generate_report.py`의 `MODEL`·`UPSTAGE_MODEL` |
> | `reasoning_effort` | **`max`** | 같은 파일의 `REASONING_EFFORT` |
> | `temperature` | **`0`** | 요청 조립부 |
> | `max_tokens` | **생략** — 모델 기본 최대값 | `call_solar()`가 요청에서 제거 |
> | 컨텍스트 | 모델 최대 | 위 설정의 귀결 |
>
> `solar-mini-4-5`는 이 보고서의 채택 모델이 **아니다.** 같은 스킬로 돌릴 수는 있으나 분량과 게이트 통과를 보장하지 않으므로, 제출본과 나란히 두지 말고 별도 실행으로 구분해 보고한다. 추론 강도를 바꿔 볼 때는 `--reasoning-effort <none|minimal|low|medium|high|xhigh|max|off>`를 주되 그 실행 역시 제출 설정이 아니다.
>
> ```powershell
> $env:UPSTAGE_API_KEY = "<your-upstage-api-key>"
> python -X utf8 report/generate_report.py generate --provider upstage --key-env UPSTAGE_API_KEY `
>   --records report/작성기록/재현기록 --docx report/재현본.docx --pdf report/재현본.pdf
> ```
>
> `--provider`의 기본값은 `aimy`이므로 Upstage 공식 경로로 재현하려면 위처럼 명시한다. 출력은 `report/재현본.docx`·`.pdf`이고 제출본(`report/EPP_GlyT1_가상스크리닝_보고서.docx`)은 덮어쓰지 않는다.
>
> **제출본과 새 원고를 비교하는 기준.** 수치·분모·순위, 그림 11장과 표 4개의 구성, 열 절의 필수 결산 항목, 값-주어 결합(`value_bindings.json`)·약어·표기 규칙을 포함한 「[가독성·검증 게이트](skill/epp-glyt1-report/SKILL.md)」 4종의 exit 0은 **같아야 한다 — 다르면 결함이다.** 반면 문장 표현과 문단 안의 어순, 쪽수 ±1은 같은 설정에서도 달라진다. 차이를 정리할 때 둘을 구분해 적는다.

적혈구생성 프로토포르피린증(EPP)을 연구 배경으로, ChEMBL 37 전수 화합물(**2,921,148개 ID**)에서 비토퍼틴과 다른 골격의 사람 글리신 수송체 1(GlyT1, SLC6A9) 억제 후보를 선별하고 말초 표적 목적 지향 설계를 수행한 최종 과제 저장소다.

## 최종 제출 보고서

| 항목 | 내용 |
|---|---|
| 보고서 파일 | [EPP_GlyT1_가상스크리닝_보고서.pdf](report/EPP_GlyT1_가상스크리닝_보고서.pdf) · [EPP_GlyT1_가상스크리닝_보고서.docx](report/EPP_GlyT1_가상스크리닝_보고서.docx) |
| 문서 사양 | A4 **14쪽** · 본문 **11pt** (`맑은 고딕`, 행간 고정 18pt) · **제목 직후 재현성 선언줄 없음** · 초록 287자 · 10개 절 **47문단** · 그림 **11개** · 표 **4개** · 참고문헌 **[1]~[9]** · 9pt 미만 글자 0자 |
| 작성 모델 | `solar-pro4-260806` (100% Solar Pro 4 작성) |
| 원고 · 응답 기록 | [manuscript.json](report/manuscript.json) · [최종제출본_SolarPro4_응답기록_전수감사_교정](report/작성기록/최종제출본_SolarPro4_응답기록_전수감사_교정/)(제출본과 일치하는 기록) · [핵심결론_원자료대조.json](report/작성기록/핵심결론_원자료대조.json) |
| 이전 판 기록 | [응답기록_결함교정_함축](report/작성기록/최종제출본_SolarPro4_응답기록_결함교정_함축/) · [응답기록_가독성_양성대조_2차](report/작성기록/최종제출본_SolarPro4_응답기록_가독성_양성대조_2차/)(3·5절 양성 대조·강건성 추가) · [응답기록_발견2건](report/작성기록/최종제출본_SolarPro4_응답기록_발견2건/) · [응답기록_용어통일](report/작성기록/최종제출본_SolarPro4_응답기록_용어통일/) · [응답기록](report/작성기록/최종제출본_SolarPro4_응답기록/) |

## 작성 모델 및 무수정 재현 증빙 확인 경로

> 보고서 본문의 인쇄 가독성을 위해 제목 직후 선언줄을 제거했다. 생성 모델(`solar-pro4-260806`, `temperature=0`, `reasoning_effort=max`)과 무수정 원고 증빙은 아래 경로에서 직접 확인할 수 있다.

1. **`.docx` 파일 속성 (`core_properties.author`)**: [report/EPP_GlyT1_가상스크리닝_보고서.docx](report/EPP_GlyT1_가상스크리닝_보고서.docx)의 문서 속성에 `Solar Pro 4 (solar-pro4-260806, Upstage)`가 기록되어 있다.
2. **API 응답 영수증**: [report/작성기록/최종제출본_SolarPro4_응답기록_전수감사_교정/solar-response.json](report/작성기록/최종제출본_SolarPro4_응답기록_전수감사_교정/solar-response.json)에서 응답 모델(`solar-pro4-260806`), 호출 파라미터(`temperature=0`, `reasoning_effort=max`), 요청 SHA-256 해시를 확인할 수 있다.
3. **무수정 원고 JSON**: [report/작성기록/최종제출본_SolarPro4_응답기록_전수감사_교정/manuscript.json](report/작성기록/최종제출본_SolarPro4_응답기록_전수감사_교정/manuscript.json)은 최종 제출 원고 [report/manuscript.json](report/manuscript.json)과 바이트 단위로 동일하다.

## 저장소 구조

제출 규격 3폴더(`experiment/`, `skill/`, `report/`)로 구성했다.

```text
experiment/               딥러닝·가상 스크리닝 계산 결과, 코드, 원자료 (세부 안내: experiment/README.md)
  gate_justification/
    positive_control/     선별 깔때기를 알려진 활성 분자에 그대로 돌린 양성 대조 감사(선언된 사후 점검).
                          3절 종단 통과율 0/121·0/183·0/1과 관문별 탈락률, 유사도 반사실,
                          5절 강건성(문턱 변동 11종·상위 N 확장·부트스트랩 1,000회)의 원자료
  lead_optimization/      10절 목적 지향 설계. 생성·채점·여섯 단계 적용 코드와
                          설계 샌드박스(04_design_sandbox.py), 손설계 기록(sandbox_manual_design/)
skill/epp-glyt1-report/   Solar Pro 4 집필 지침(SKILL.md), 근거 자료(references/evidence.md),
                          값-주어 결합 규칙(references/value_bindings.json),
                          근거 검산(scripts/check_evidence.py), 제출본 점검(scripts/제출본_점검.py),
                          DOCX 조판(scripts/render_docx.py)
report/                   최종 보고서(PDF·DOCX·manuscript.json), 도표 자산(그림/·표/),
                          최종 응답 기록(작성기록/최종제출본_SolarPro4_응답기록_전수감사_교정/),
                          자산 동기화·보고서 생성·제출 검증 스크립트(*.py)
```

## 핵심 결과 요약

| 항목 | 요약 |
|---|---|
| 표적 · 질환 | 사람 GlyT1 (SLC6A9) · FECH 결핍형 적혈구생성 프로토포르피린증 ([표적 비교](experiment/target_selection/README.md)) |
| 탐색 모집단 | ChEMBL 37 **2,921,148개 ID 전수** (두 모델 점수화 **2,897,798개**, 863,127 골격) · REINVENT4 생성 · 외부 라이브러리 4종 |
| 활성 예측 모델 | Random Forest(RF, 순위 결정, 검증 MAE 0.781 · 시험 MAE 0.981) · Chemprop D-MPNN(교차 확인, 검증 MAE 0.786 · 시험 MAE 1.063) |
| 고정 ADMET 최종 3후보 | CHEMBL4931612 (1위) · **CHEMBL4575765 (2위, 최우선 검증 후보)** · CHEMBL3717903 (3위) |
| 최우선 후보 선정 근거 | RF 정렬 기준 고정 ADMET 2/996위 · 선별군 중앙값 ADMET 1/1,048위로 두 기준 상위 3개 교집합에 유일하게 잔존 ([후보 판정](experiment/selection_audit/finalist_decisions.csv)) |
| 실행 환경 | Python 3.14.6 · **CPU 전용** |

### 절별 핵심 결론과 반례

| 절 · 도표 | 원자료 확인 결론 | 기준선 · 반례 및 해석 |
|---|---|---|
| 1절 · 표 1 | 환자 유래 세포와 AURORA 위약 대조시험에서 비토퍼틴이 PPIX를 낮춰 사람 GlyT1 표적 근거를 확인했다. | 후보 CHEMBL4575765의 PPIX 감소와 임상 효능은 실측 전이다. |
| 2절 · 그림 1–2 | 골격 분할 시험 MAE는 RF 0.981 · Chemprop 1.063 · 중앙값 1.590, 검증 차(`Chemprop − RF`) +0.005 (95% CI −0.068~+0.141). | 문헌 15편 보류 평가 MAE는 중앙값 0.907 · RF 0.932 · Chemprop 1.009로, 새 문헌 정확도 우위는 유보한다. |
| 3절 · 그림 3 | 2,897,798개 점수화 → 외부 모분자 2,595,427 → 물성·Ro5 24,962 → 고정 ADMET 1,571 → 골격당 최대 3개 후 996개(749골격). | 유사도 하한(≥0.30)이 가장 많은 골격을 제외했고(97.97%), 활성 문턱 통과율은 97.4%(빈 지문 예측 6.798)였다. |
| 4절 · 그림 4 · 표 2 | REINVENT4 단일 시드 217/231개, 4시드 42/99개, 외부 라이브러리 4종 102/202개 추가 골격을 확보했다. | 2차 확장 풀이며, 1차 실측 패널은 전수 ADMET를 동일 조건으로 계산한 ChEMBL 통과군에서 선발했다. |
| 5절 · 그림 5–6 | **CHEMBL4575765**는 RF 선별·RF 정렬 2위, 중앙값 기준 1위. 세 후보 간 최대 활성 차 0.023 pIC₅₀ < 시험 MAE 0.981. | RF 선별·Chemprop 정렬 243/996위, Chemprop 선별·정렬 245/668위. 유사도 하한을 0.32로 올리면 탈락(0.315). |
| 6절 · 그림 7 | CHEMBL4575765의 GlyT1−GlyT2 예측 차는 RF +1.48, 단일 Chemprop +0.68, 다중 Chemprop +0.64 pIC₅₀. | 문헌 74쌍에서 문헌 보류 RF의 GlyT2 우세 판별은 0/5이며 후보 실측 IC₅₀는 미확인이다. |
| 7절 · 표 3 | 8WFJ 기준 리간드 재도킹 RMSD는 GNINA 1.520 Å · Vina 1.45 Å로 기하 기준(≤2 Å)을 충족했다. | 8WFJ 대조군 4개 AUROC 0.500(짝 비교 1/2)으로 판별 기준 0.75 미달. 629개 확대 도킹은 기하 관찰에 한정한다. |
| 8절 · 그림 8–9 · 표 4 | 라벨 500회 무작위화에서 시험 MAE는 두 모델 모두 치환 0/500(p = 0.002), 상위 1% 농축(EF 27.1×)은 RF만 유의(p = 0.006). | 90% 적합 예측구간 16개 전부 문턱 6.5를 가로지르며, Chemprop 순위상관(0.730)은 중원자수 기준선(0.776) 미만이다. |
| 9절 · 그림 10 | 비토퍼틴(조현병, BBB 0.801)과 달리 EPP는 말초 표적 질환이다. BBB < 0.8 대안 풀 1위는 CHEMBL5005384(포기 활성 0.048 pIC₅₀). | 8·9절은 선언된 사후 분석으로 후보 순위를 재계산하지 않았다. 헴 경로 7효소 최종 후보 21행은 전부 등급 E(근거 부족). |
| 10절 · 그림 11 | 세 Track 각 2,048회 생성에 사전 확정 6단계 엄격 기준 적용 결과 **0/2,048 세 번**(사후 임계값 완화 없음). | Track 1은 DILI(0.948), Track 2·3은 SCScore(>3.90)가 병목이었다. 다만 **실제 제약은 2단계 유사도 창**이다 — 손설계 28개 중 6개가 `TPSA 90~135`와 `SCScore ≤ 3.90`을 동시에 만족하나 전원 2단계에서 탈락한다. `SCScore ≤ 3.90`은 ChEMBL 통과군 24,962개의 75백분위이고, 실측 강력 억제제 121개의 **77.7%가 이를 넘는다**. 다목적 RL은 후속 과제다. |

## 재현 및 검산 절차

### 1. 보고서 근거 · 도표 자산 · 핵심 결론 검산 (API 키 불필요)

저장소 루트에서 아래 네 가지를 차례로 실행한다. `제출본_점검.py`는 형식·쪽수·글자 크기·본문 11pt 글자 수(`12,800~14,500자`, 권장 `13,800자 이하`)·금지어·필수 내용·값-주어 결합(`references/value_bindings.json`)·약어 정의(1절 1회, 2절 이후 풀네임 0회)·체크리스트식 가운뎃점 나열 0건·명사구/개조식 종결 0건·표기 통일(`순위상관`, 천 단위 쉼표) 등 총 **56건**을 한 번에 점검한다(어느 폴더에서 실행해도 되며, 인자로 다른 루트 경로를 넘겨 재현본 사본을 검증할 수도 있다). 기존 동결 제출본(`--submission`)은 56건 중 실패 0건, 기준선 예외 WARN 1건(값-주어 결합: CHEMBL4575765의 Ames 예측 0.098이 본문에 없음)으로 EXIT 0이다. 새 원고를 루트 경로로 검사하면 이 항목도 FAIL 기준이다.

```powershell
python -X utf8 skill/epp-glyt1-report/scripts/제출본_점검.py --submission
python -X utf8 skill/epp-glyt1-report/scripts/check_evidence.py
python -X utf8 report/collect_assets.py --check
python -X utf8 report/check_counterexamples.py --check report/작성기록/핵심결론_원자료대조.json
```

3절 양성 대조 감사와 5절 강건성 감사의 원자료는 [experiment/gate_justification/positive_control/](experiment/gate_justification/positive_control/)에 있다. 선언된 사후 점검이며 선별 결과도 후보 순위도 다시 계산하지 않았다.

```powershell
python -X utf8 experiment/gate_justification/positive_control/audit.py
```

### 2. Solar Pro 4 기반 보고서 독립 재현

`skill/epp-glyt1-report/SKILL.md`와 `references/evidence.md`, `references/value_bindings.json`을 기반으로 `solar-pro4-260806`에서 새 원고를 독립 생성할 수 있다. `generate` 실행 중 값-주어 결합, 약어 정의·반복, 체크리스트식 가운뎃점 나열, 개조식 종결, 표기 통일(`순위상관`, 천 단위 쉼표), 절별·전체 본문 글자 수(`12,800~13,800자`)를 자동 점검해 위반 절은 재시도·압축한 뒤 조판한다. 환경 변수 `UPSTAGE_API_KEY`를 설정한 뒤 실행하며, `--docx`를 생략해도 기본값인 `report/재현본.docx`로 저장되어 최종 제출본(`report/EPP_GlyT1_가상스크리닝_보고서.docx`)을 덮어쓰지 않는다(`--pdf`는 지정한 경우에만 내보낸다).

```powershell
python -m pip install requests python-docx==1.2.0 PyMuPDF pypdf
python -X utf8 report/generate_report.py generate --provider upstage --key-env UPSTAGE_API_KEY --records report/작성기록/재현기록 --docx report/재현본.docx --pdf report/재현본.pdf
```

지정한 문단만 다시 쓸 때는 교정 지시 JSON을 만들고 직전 기록 폴더를 `--base`로 준다. 조판 결과 원고는 기록 폴더의 `manuscript.json`이며, 제출본으로 삼을 때 `report/manuscript.json`으로 복사한다.

```powershell
python -X utf8 report/generate_report.py generate --provider upstage --key-env UPSTAGE_API_KEY `
  --base report/작성기록/최종제출본_SolarPro4_응답기록_전수감사_교정 `
  --feedback report/작성기록/<교정지시>.json --records report/작성기록/<새 기록 폴더> `
  --docx report/교정본.docx --pdf report/교정본.pdf
```

세부 조판 규칙과 독립 재현 점검 절차는 [production.md](skill/epp-glyt1-report/references/production.md)를 참고한다.

### 3. 실험 계산 및 세부 검산

기본 설정은 저장된 집계표를 검산하고 도판을 재생성한다. 전체 재계산(`rebuild=True`) 시 공식 ChEMBL 37 원본 압축 파일(279 MB, `.gitignore` 제외, 체크섬: [checksums.txt](experiment/full_library/checksums.txt))이 필요하다.

```powershell
python -m pip install -r experiment/requirements.txt
python -m notebook experiment/full_library/whole_release.ipynb
```

개별 검산 스크립트:

```powershell
python experiment/selection_audit/rank_admet.py --check
python experiment/selection_audit/whole_library_model_comparison/paired_uptake/review.py --check
python experiment/glyt2_selectivity/lead_measurements/check.py --check experiment/glyt2_selectivity/lead_measurements/measurement_review.json
```

### 4. 목적 지향 설계 샌드박스 (선택)

10절의 여섯 단계를 직접 돌려 보는 탐색용 도구다. **제출본 수치를 만들지 않으며** 보고서의 어떤 파일도 쓰지 않는다.

```powershell
python experiment/lead_optimization/04_design_sandbox.py --sweep
python experiment/lead_optimization/04_design_sandbox.py --smiles "<SMILES>" --seed CHEMBL5005384 --track track3_clean_seed
python experiment/lead_optimization/04_design_sandbox.py --batch <분자목록.tsv> --save <결과.csv>
```

`--sweep`은 이미 채점된 분자 3,241개에 기준을 다시 적용하며 모델 추론을 하지 않는다. 기준을 바꾸려면
`--tpsa-min`처럼 단계별 인자를 주면 되고, 하나라도 바꾸면 "이 결과는 제출본 수치가 아니다"라는 머리글이 붙는다.

5단계 ADMET 예측에는 `admet-ai`가 필요하다. 기본 환경에 설치하면 RDKit이 2026.9.2로 올라가 제출본
재현이 깨지므로 **별도 venv**에 설치한다. 저장소 **바로 위 폴더**에 `.venv-admet`이라는 이름으로 만들면
자동으로 찾고, 다른 자리에 두었으면 `EPP_ADMET_PYTHON`에 인터프리터 경로를 준다. 둘 다 없으면 5단계를
"평가 불가"로 표시하며 통과로 세지 않는다(없는 값을 통과로 세지 않는다).

```powershell
python -m venv ..\.venv-admet
..\.venv-admet\Scripts\python -m pip install admet-ai==2.0.1
```

`admet-ai 2.0.1`은 `chemprop 2.3.1`·`torch 2.15.0`을 함께 설치하며, 이는
[predict_manifest.json](experiment/admet_full/predict_manifest.json)에 기록된 제출본 ADMET 계산 환경과
같은 조합이다. 설치 후 seed 5종의 ADMET 30개 값이 [seeds.csv](experiment/lead_optimization/seeds.csv)와
소수점 넷째 자리까지 일치하는 것을 확인했다.

사람이 직접 설계한 분자 28개를 이 도구로 돌린 기록과 해석은
[sandbox_manual_design/README.md](experiment/lead_optimization/sandbox_manual_design/README.md)에 있다.

## 데이터 출처

ChEMBL 원자료 출처는 EMBL-EBI(CC BY-SA 3.0)이며, 가공 과정과 체크섬은 [experiment/README.md](experiment/README.md)에 기록했다. ([ChEMBL](https://www.ebi.ac.uk/chembl/) · [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/))
