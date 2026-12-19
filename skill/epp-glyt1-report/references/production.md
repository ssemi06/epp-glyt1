# 집필·조판·재현 방법

## 새 세션에서 시작

압축을 풀거나 복제한 뒤 `experiment`, `skill`, `report`가 나란히 있는 저장소 루트에서 시작한다. 에이전트 환경에서는 단일 스킬 원본 `skill/epp-glyt1-report/SKILL.md`를 직접 읽힌다. Solar Pro 4(`solar-pro4-260806`) 새 세션에 아래처럼 요청한다.

> epp-glyt1-report 스킬을 읽고 실험 원본을 검산해 주세요. 활성 우선 원 실험과 후속 ADMET 선별을 구분한 한국어 기말보고서를 작성해 주세요. 후보별 구조와 선정 근거를 담고, 11pt 본문과 전체 20쪽 이내 조건을 확인한 뒤 report/에 DOCX를 저장해 주세요.

자료 점검만 수행할 경우 마지막 요청은 “단계별 수, 후보 ID와 근거 파일을 출력해 주세요”로 바꾼다. 저장된 결과로 보고서를 재생성할 때 전수 모델을 새로 학습하거나 도킹을 다시 실행할 필요는 없다. 원실험부터 재실행하도록 요청받으면 [README 재현 절차](../../../README.md#재현-및-검산-절차)를 따른다.

후보 선정값 자체를 다시 확인할 경우에는 [실험 분석 환경](../../../experiment/requirements.txt)에서 `python experiment/selection_audit/rank_admet.py --check`를 실행한다. 반올림 전 항목값에 고정·중앙값 기준을 다시 적용해 저장한 시나리오별 후보 및 전체 결정 행과 대조한다.

보고서에는 검산된 PNG를 그대로 삽입한다. 후보 구조 그림까지 다시 그려 저장본과 바이트 단위로 비교하려면 `python experiment/selection_audit/figure_finalists.py --check`를 쓴다. 이 그림의 일치를 확인한 환경은 Windows, Python 3.14.6, Matplotlib 3.11.0, RDKit 2025.09.6, Pillow 12.3.0, 맑은 고딕이다. 실험 분석 환경(Matplotlib 3.11.2, RDKit 2026.03.6, Pillow 13.0.0)에서도 후보 CSV는 같았으며 재렌더링한 PDF·PNG의 바이트는 달랐다. 복사본이 원본과 일치하는지는 어느 환경에서든 `report/collect_assets.py --check`로 따로 확인할 수 있다.

## Solar 원고에서 Word 파일 만들기

기말보고서는 [집필 프로그램](../../../report/generate_report.py)이 로컬 스킬·실험값·도표를 Solar Pro 4에 전달해 작성한다. 기본 AIMy 경로는 `AIMY_API_KEY`, Upstage 공식 경로는 `UPSTAGE_API_KEY` 또는 `--key-env`에 지정한 이름을 사용한다. 독립 실측 대조 자료가 있는 현재 판은 Solar가 제목과 아홉 절의 주제를 정한 뒤 각 절의 본문과 캡션을 쓴다. 8절은 기존 거리별 회수 분석과 신규 실측 대조, 9절은 EPP 질환 맥락의 주의점을 담는다. [절별 검산 기준](section_review.json)과 첫 요청에 고정한 현 판의 실험값을 사용한다. 요청·응답의 해시와 `section-completion.json`으로 각 절의 원문을 추적할 수 있다. 과거 7절 판은 해당 작성기록으로 재조판할 수 있다.

```powershell
python -X utf8 report/generate_report.py generate --provider upstage --key-env UPSTAGE_API_KEY --records report/재현기록 --docx report/재현본.docx --pdf report/재현본.pdf
```

`--docx`를 생략해도 기본 출력 경로가 `report/재현본.docx`로 설정되어 최종 제출본(`report/EPP_GlyT1_가상스크리닝_보고서.docx`)을 덮어쓰지 않는다. `--pdf`는 지정한 경우에만 내보낸다(예: `report/재현본.pdf`).

지정한 문단만 다시 쓸 때는 교정 지시 JSON(`{"5:paragraphs": {"원문": [...], "교정": "..."}}`)을 만들고
바로 앞 기록 폴더를 `--base`로 준다. 새 기록 폴더를 쓰고 기존 제출본 기록은 덮어쓰지 않는다.

```powershell
python -X utf8 report/generate_report.py generate --provider upstage --key-env UPSTAGE_API_KEY `
  --base report/작성기록/<직전 기록 폴더> --feedback report/작성기록/<교정지시>.json `
  --records report/작성기록/<새 기록 폴더> `
  --docx report/EPP_GlyT1_가상스크리닝_보고서.docx --pdf report/EPP_GlyT1_가상스크리닝_보고서.pdf
```

**조판은 기록 폴더 안의 `manuscript.json`을 만든다.** 제출본으로 삼을 때는 그 파일을
`report/manuscript.json`으로 복사해야 `제출본_점검.py`가 같은 원고를 본다.

키를 다른 이름으로 저장했다면 `--key-env`에 그 환경 변수 이름을 지정한다. `--pdf`는 Windows에서는 Microsoft Word와 pywin32, 다른 운영체제에서는 LibreOffice를 사용해 출력한다. 보관한 응답은 `generate`를 `render`로 바꾸고 `--records`에 기록 폴더를 지정해 키 없이 재조판할 수 있다. 최종 제출 기록 폴더(`…전수감사_교정/`)는 직접 지정할 수 없으므로 다른 폴더에 복사해서 지정한다.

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
6. 제출 전 도표를 한 번 더 본다. 빈 칸만 있는 표 행이 없는지, 각 도표의 원자료 경로가 `experiment/`를 가리키는지, 라벨이 기준선·점선과 겹치지 않는지(겹치면 본문이 아니라 그림 스크립트에서 가로 오프셋으로 떼어 놓는다), 본문이 인용한 구간과 집단이 표에 실제로 있는지 확인한다. 본문 11pt는 표와 캡션까지 예외 없이 확인하고, 표지와 그림을 포함한 실제 쪽수를 20쪽 이내로 확인한다.
쪽마다 **하단 빈 공간**도 잰다. 절이 새 쪽에서 시작하고 그림이 제 쪽을 차지하면 하단이 크게 비는데,
빈 공간이 40%를 넘는 쪽이 두 장 이상이거나 마지막 쪽이 참고문헌 몇 줄만으로 남으면 인쇄물 완성도에서 깎인다.
현재 14쪽 판의 실측 공백은 `[1, 22, 1, 5, 1, 2, 3, 3, 0, 2, 8, 2, 9, 11]`이다 — 40%를 넘는 쪽은 없고
가장 큰 2쪽의 22%는 그림 2가 1절 뒤에 들어가지 못해 생긴다. 더 줄여야 하면 그림을
더 깎지 말고 10절 본문의 단계별 생존 수치를 도판이나 표로 옮겨 본문을 줄인다.
**행간은 배수가 아니라 고정값으로 준다.** 맑은 고딕 11pt의 «1.0줄»은 Word에서 19pt이므로 배수 `1.20`은
실제 행간 22.8pt가 되고, 같은 원고가 14쪽에서 16쪽으로 늘어난다. `render_docx.py`의
`BODY_LINE_SPACING = Pt(18)`이 현재 값이다(13쪽 판은 `Pt(17)`). 문단 하단 간격 5pt, 위아래 여백 13.5mm,
도표 아래 «원자료» 줄 9.5pt도 같은 파일 한 곳에서 정한다 — 문서 어디에도 9pt 미만 글자를 두지 않는다.
문장을 줄이거나 도표 배치를 바꿔 꼬리 쪽을 흡수한다. 한 쪽에 큰 공백이 남는다면 대개 바로 다음 그림이
쪽 높이의 절반을 넘어 들어가지 못한 것이다. 그 그림에 `max_height_mm`를 주어 줄이거나, 줄이면 축·범례가
읽히지 않는 그림이면 제 쪽을 준다. 쪽별 하단 공백은 아래로 잰다.

```powershell
python -X utf8 -c "import pymupdf; d=pymupdf.open('report/EPP_GlyT1_가상스크리닝_보고서.pdf'); [print(i, round(100*(780-max([b[3] for b in p.get_text('blocks') if b[3]<780]+[im['bbox'][3] for im in p.get_image_info() if im['bbox'][3]<780]))/730)) for i,p in enumerate(d,1)]"
```
7. 검토 의견을 받으면 [12월 10일 제출본 검토 의견](design-sources.md#12월-10일-제출본-검토-의견)의 항목별로 해소 여부를 적는다. 집필로 해결되는 항목과 실험·도판 재실행이 필요한 항목을 나눠 보고한다.

## 집필 밖에서 처리한 도판·계측

12월 10일 검토 의견 중 집필만으로는 해소되지 않아 실험 쪽에서 고친 항목이다. 보고서를 다시 생성하면 두 가지가 함께 들어간다.

- **그림 9 라벨 겹침 — 처리함.** `experiment/chemprop_replication/figure.py`의 `null_panel`에 `value_sides`를 더해 패널 ②의 관측값 라벨을 기준선(중원자수 1변수 0.776) 반대쪽으로 5pt씩 밀었다(RF 0.881 오른쪽, Chemprop 0.730 왼쪽). PNG·PDF를 다시 렌더링하고 `report/collect_assets.py`로 복사했다. 라벨 위치만 바뀌었고 수치는 그대로다. 보고서를 다시 생성할 때 이 그림이 들어간다.
- **그림 2의 선택성 소요 시간 — 처리함.** `single_task.py`와 `multitask.py`가 단계별 경과시간을 각각 `single_runtime.json`·`multitask_runtime.json`에 적도록 하고(동결된 summary JSON은 다른 감사의 해시 입력이라 건드리지 않았다) 프로젝트 계산 환경에서 두 실행을 다시 돌렸다. GlyT2 단일작업 67.969초(학습 27.3 + 적용 40.6), Chemprop 다중작업 16.603초(학습 8.2 + 비교 0.03 + 적용 8.4)다. 재실행 결과물 45개는 모두 이전과 바이트 단위로 같아 6절 선택성 수치는 그대로다. `build.py`가 이 값을 읽어 `execution.csv`를 채우고, 그림 2의 선택성 행은 "85초 · 두 모델 학습·적용 경과", 실행 기록 그림은 "17초"와 "1분 08초"로 바뀌었다.
## 스킬 배치

`skill/epp-glyt1-report/`가 유일한 스킬 원본이다. 지침이나 근거를 수정할 때는 이 폴더만 갱신한다.

## 그림 3·6·7과 순위 민감도 재현

`experiment/selection_audit/rank_admet.py --check`는 분석 환경의 pandas 3.1.1에서 RF 선별군의 고정·중앙값 판정과 12개 조건을 대조한다. 전수 선별 모델을 교차한 표는 `experiment/selection_audit/whole_library_model_comparison/verify_ranks.py`, 같은 실험 측정쌍은 그 아래 `paired_uptake/review.py --check`로 검산한다. Windows, 맑은 고딕, RDKit 2025.09.6 및 Matplotlib 3.11.0에서 `experiment/selection_audit/figure_finalist_decisions.py --whole-library --check`로 제출용 그림 6을 다시 그려 비교한다. 초기 후보 도판은 `--whole-library`를 생략해 검산한다.

현재 제출판은 초록과 10개 절, 그림 11개, 표 4개로 구성된 본문 11pt A4 14쪽 보고서(`solar-pro4-260806` 작성)다. 본문 11pt 문단의 글자 수는 초록을 포함해 13,109자(문단 사이 줄바꿈 제외)이며 상한은 14,500자다. 제목 직후의 재현성 선언줄은 더 이상 넣지 않으며(`render_docx.py`에서 삽입 코드를 제거했고 `제출본_점검.py`가 잔존 여부를 역검사한다), 초록은 원고 JSON의 `abstract` 값이다. [최종 제출본 작성 기록](../../../report/작성기록/최종제출본_SolarPro4_응답기록_전수감사_교정/manuscript.json)과 [최종 원고 JSON](../../../report/manuscript.json)으로 제출 원고를 추적할 수 있다. 교수자용 [독립 집필 절차](../../../README.md#재현-및-검산-절차)는 제출 원고와 작성 기록을 제외한 새 복제본에서 시작한다. 두 원고에서 실험 우선 후보, 조건별 순위, 단계별 분자 수, 각 표의 값과 그림 출처를 대조한다. 표현과 전체 쪽수는 집필마다 달라질 수 있으며, 형식은 두 파일에서 각각 검사한다.

첫 독립 집필에서 발견한 집필 지시 혼입과 그림 8의 표본 해석 오류는 [절별 검산 지침](reproduction_review.json)으로 점검한다. 그림 8의 무작위 배경 표본 수는 표 4의 별도 실측 분모와 구분한다. `finish`는 기준을 벗어난 절의 검토 의견을 Solar에 전하고 해당 절의 이전 응답을 함께 보관한다. [그림 8의 구간별 원자료](../../../experiment/recovery_by_distance/recovery_by_distance.csv)
