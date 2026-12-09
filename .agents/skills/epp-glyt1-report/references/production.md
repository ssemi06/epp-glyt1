# 집필·조판·재현 방법

## 새 세션에서 시작

압축을 풀거나 복제한 뒤 `experiment`, `skill`, `report`, `opencode.json`이 나란히 있는 폴더에서 시작한다. Windows에서는 탐색기로 이 폴더를 열고 ‘터미널에서 열기’를 선택할 수 있다. OpenCode는 루트의 `opencode.json`에서 `./skill`을 찾는다. 다른 환경에서는 `skill/epp-glyt1-report/SKILL.md`를 직접 읽힌다. OpenCode에서 수업용 계정을 연결한 뒤 `/models`에서 실제 Solar Pro 4를 선택한다. 프로젝트 복사본만 사용하는 새 세션에 아래처럼 요청한다.

> epp-glyt1-report 스킬을 읽고 실험 원본을 검산해 주세요. 활성 우선 원 실험과 후속 ADMET 선별을 구분한 한국어 기말보고서를 작성해 주세요. 후보별 구조와 선정 근거를 담고, 11pt 본문과 전체 20쪽 이내 조건을 확인한 뒤 report/에 DOCX를 저장해 주세요.

자료 점검만 수행할 경우 마지막 요청은 “단계별 수, 후보 ID와 근거 파일을 출력해 주세요”로 바꾼다. 저장된 결과로 보고서를 재생성할 때 전수 모델을 새로 학습하거나 도킹을 다시 실행할 필요는 없다. 원실험부터 재실행하도록 요청받으면 [실험 재현 방법](../../../REPRODUCE.md)을 따른다.

후보 선정값 자체를 다시 확인할 경우에는 [실험 분석 환경](../../../experiment/requirements.txt)에서 `python experiment/selection_audit/rank_admet.py --check`를 실행한다. 반올림 전 항목값에 고정·중앙값 기준을 다시 적용해 저장한 시나리오별 후보 및 전체 결정 행과 대조한다.

보고서에는 검산된 PNG를 그대로 삽입한다. 후보 구조 그림까지 다시 그려 저장본과 바이트 단위로 비교하려면 `python experiment/selection_audit/figure_finalists.py --check`를 쓴다. 이 그림의 일치를 확인한 환경은 Windows, Python 3.14.6, Matplotlib 3.11.0, RDKit 2025.09.6, Pillow 12.3.0, 맑은 고딕이다. 실험 분석 환경(Matplotlib 3.11.2, RDKit 2026.03.6, Pillow 13.0.0)에서도 후보 CSV는 같았으며 재렌더링한 PDF·PNG의 바이트는 달랐다. 복사본이 원본과 일치하는지는 어느 환경에서든 `report/collect_assets.py --check`로 따로 확인할 수 있다.

## Solar 원고에서 Word 파일 만들기

기말보고서는 [집필 프로그램](../../../report/generate_report.py)이 로컬 스킬·실험값·도표를 Solar Pro 4에 전달해 작성한다. 기본 AIMy 경로는 `AIMY_API_KEY`, Upstage 공식 경로는 `UPSTAGE_API_KEY` 또는 `--key-env`에 지정한 이름을 사용한다. 독립 실측 대조 자료가 있는 현재 판은 Solar가 제목과 아홉 절의 주제를 정한 뒤 각 절의 본문과 캡션을 쓴다. 8절은 기존 거리별 회수 분석과 신규 실측 대조, 9절은 EPP 질환 맥락의 주의점을 담는다. [절별 검산 기준](section_review.json)과 첫 요청에 고정한 현 판의 실험값을 사용한다. 요청·응답의 해시와 `section-completion.json`으로 각 절의 원문을 추적할 수 있다. 과거 7절 판은 해당 작성기록으로 재조판할 수 있다.

```powershell
python -X utf8 report/generate_report.py generate --provider upstage --key-env upstage --records report/재현기록 --docx report/EPP_GlyT1_재현본.docx --pdf report/EPP_GlyT1_재현본.pdf
```

키를 다른 이름으로 저장했다면 `--key-env`에 그 환경 변수 이름을 지정한다. `--pdf`는 Windows에서는 Microsoft Word와 pywin32, 다른 운영체제에서는 LibreOffice를 사용해 출력한다. 보관한 응답은 `generate`를 `render`로 바꾸고 `--records`에 기록 폴더를 지정해 키 없이 재조판할 수 있다.

제출본은 한 절의 도표를 `exhibits` 배열 순서대로 배치한다. 모델 오차와 자원 결정은 두 도판에 담고 최종 후보 구조 및 선택성은 같은 세 후보 ID로 연결한다. `reading_layout`은 후보 문단의 첫머리를 강조하고 `print_identifiers`는 마지막 참고문헌 DOI를 인쇄한다. 실제 Word와 PDF에서 본문 인용과 그림 번호를 확인한다.

Solar가 직접 제목·본문·캡션·표·참고문헌을 작성하여 UTF-8 JSON에 담는다. 아래는 입력 **형식**이다. 실제 숫자, 제목과 표·그림 번호는 해당 원고에 맞춘다. `path`는 프로젝트 루트 기준 PNG 경로이고, `source`는 독자가 확인할 원본 경로다. 표를 만드는 절에는 `table`, 그림을 싣는 절에는 `figure`를 넣는다. 각 절에 두 항목 모두 또는 본문만 둘 수 있다. 참고문헌에는 제목이나 저자·연도와 원문 URL/DOI를 적고 본문의 인용 번호와 맞춘다.

```json
{
  "title": "보고서 제목",
  "sections": [{
    "heading": "절 제목",
    "paragraphs": ["이 절의 질문에 답하는 본문."],
    "figure": {
      "path": "report/그림/05_ADMET_최종_후보.png",
      "caption": "그림 번호와 제목, 비교한 후보 ID와 값의 의미",
      "source": "experiment/selection_audit/admet_finalists.csv"
    },
    "table": {
      "headers": ["선별 기준", "모분자 수"],
      "rows": [["검산한 단계 이름", "검산한 수"]],
      "caption": "표 번호와 제목, 분모와 집계 조건",
      "source": "experiment/selection_audit/admet_scenario_counts.csv"
    }
  }],
  "references": ["본문에서 인용한 원문 서지와 URL"]
}
```

파이썬 환경에 Word 라이브러리가 없으면 `python -m pip install python-docx==1.2.0`으로 준비한다. 예를 들어 Solar가 작업 폴더의 `manuscript.json`에 원고를 저장했다면 아래 명령으로 조판한다. 입력 JSON은 작업 파일이며 제출 형식은 DOCX 또는 PDF다.

```powershell
python -X utf8 skill/epp-glyt1-report/scripts/render_docx.py manuscript.json report/EPP_GlyT1_보고서.docx
```

## 완성본과 재작성본 확인

1. Word 또는 LibreOffice에서 DOCX를 열어 인쇄 레이아웃의 **실제 총 페이지 수**를 확인한다. PDF도 낼 경우 내보낸 PDF를 다시 열어 페이지 수와 내용을 확인한다. 저자의 절 개수와 렌더링된 페이지 수는 다를 수 있다.
2. 보통 크기에서 구조식의 결합과 후보 ID, 축·단위·범례, 원본 경로가 읽히는지 본다. 그림이 잘리거나 표 행이 넘어가면 문장을 줄이거나 배치를 바꾸고 다시 조판한다. 본문 11pt를 유지한다.
3. 원 실험과 후속 제안의 순위·ID, 단계별 수와 골격 수, 각 신규성 비교 집합, 모델 검증과 도킹의 분모를 검사 출력·원본과 대조한다. 최종 응답에 실제 사용 모델, 생성 파일 경로, 확인한 쪽수와 차이를 기록한다.
4. 재현 요청 시 새 폴더에 같은 버전의 저장소를 준비하고 **빈 Solar Pro 4 세션**에서 위 요청을 반복한다. 이전 원고나 대화 이력을 입력으로 쓰지 않는다. 두 완성본의 의미 있는 차이는 ID·순위·선별 수·결론·근거 경로·서식을 기준으로 적는다.
5. Word 메모가 전달되면 해당 메모의 위치와 요구사항을 읽는다. 문체·표·그림에 관한 의견을 스킬의 해당 지침으로 고치고 새 세션에서 다시 생성해 해당 문제가 해소됐는지 확인한다.

## 스킬을 고친 뒤

`skill/`이 원본이다. OpenCode는 `opencode.json`의 `skills.paths`로 원본을 직접 읽지만, 다른 에이전트를 위해 같은 내용을 `.opencode/skills/`와 `.agents/skills/`에도 둔다. 지침을 고쳤으면 저장소 루트에서 아래를 실행해 등록본을 맞춘다. `--check`는 복사하지 않고 원본과 사본이 같은지만 확인하며, 다르면 어긋난 파일 경로를 알리고 종료코드 1로 끝난다.

```powershell
python skill/sync_registered.py
python skill/sync_registered.py --check
```

## 그림 3·6·7과 순위 민감도 재현

`experiment/selection_audit/rank_admet.py --check`는 분석 환경의 pandas 3.1.1에서 RF 선별군의 고정·중앙값 판정과 12개 조건을 대조한다. 전수 선별 모델을 교차한 표는 `experiment/selection_audit/whole_library_model_comparison/verify_ranks.py`, 같은 실험 측정쌍은 그 아래 `paired_uptake/review.py --check`로 검산한다. Windows, 맑은 고딕, RDKit 2025.09.6 및 Matplotlib 3.11.0에서 `experiment/selection_audit/figure_finalist_decisions.py --whole-library --check`로 제출용 그림 6을 다시 그려 비교한다. 초기 후보 도판은 `--whole-library`를 생략해 검산한다.

현재 제출판은 9개 절, 그림 10개, 표 4개로 구성된 12쪽 보고서다. [제출판 작성 기록](../../../report/작성기록/8절도판_검증판/검증결과.json)에 연결된 Solar 응답으로 원고를 재조판할 수 있다. 교수자용 [독립 집필 절차](../../../REPRODUCE.md)는 제출 원고와 과거 작성 기록을 제외한 새 복제본에서 시작한다. 두 원고에서 실험 우선 후보, 조건별 순위, 단계별 분자 수, 각 표의 값과 그림 출처를 대조한다. 표현과 전체 쪽수는 집필마다 달라질 수 있으며, 형식은 두 파일에서 각각 검사한다.

첫 독립 집필에서 발견한 집필 지시 혼입과 그림 8의 표본 해석 오류는 [절별 검산 지침](reproduction_review.json)으로 점검한다. 그림 8의 무작위 배경 표본 수는 표 4의 별도 실측 분모와 구분한다. `finish`는 기준을 벗어난 절의 검토 의견을 Solar에 전하고 해당 절의 이전 응답을 함께 보관한다. [그림 8의 구간별 원자료](../../../experiment/recovery_by_distance/recovery_by_distance.csv)
