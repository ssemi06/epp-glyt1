"""Generate a report with Solar Pro 4, or typeset a saved response."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from functools import lru_cache
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from tempfile import TemporaryDirectory

import requests


ROOT = Path(__file__).resolve().parents[1]
SKILL = ROOT / "skill/epp-glyt1-report"
ENDPOINT = "https://factchat-cloud.mindlogic.ai/v1/gateway/chat/completions/"
MODEL = "solar-pro4"
# Upstage 공식 엔드포인트에서는 응답 모델과 같은 고정 버전을 그대로 요청한다.
UPSTAGE_MODEL = "solar-pro4-260806"
# 허용 최고 추론 단계. 요청 본문에 남아 응답 영수증의 호출 파라미터로 기록된다.
REASONING_EFFORT = "max"
REASONING_EFFORT_CHOICES = ("none", "minimal", "low", "medium", "high", "xhigh", "max", "off")
PERF = "experiment/model_selection_summary/performance.csv"
TARGET = "experiment/target_selection/README.md"
DOCK = "experiment/docking_8wfj/summary.json"
RANK_COMPARISON = "experiment/selection_audit/whole_library_model_comparison/"
STEM = "EPP_GlyT1_가상스크리닝_보고서"
# 최종 제출 기록. 이 폴더에는 어떤 작업도 쓰지 않는다.
SUBMITTED_RECORDS = ROOT / "report/작성기록/최종제출본_SolarPro4_응답기록_전수감사_교정"
# Raw inputs are selected at the field/row level in evidence_for_writing.
REFERENCES = [
    "[1] Ducamp S 외. 비토퍼틴으로 적혈구계 PPIX 생성 감소(환자 유래 적혈모세포). J Clin Invest 2025. doi:10.1172/JCI181875 · PMID 40663422",
    "[2] Yeung AK 외. EPP 환자 대상 비토퍼틴 무작위 위약 대조 2상 AURORA. J Am Acad Dermatol 2026. doi:10.1016/j.jaad.2025.12.024 · PMID 41390126",
]
# 7절 판에서만 쓰는 대안 표적 문헌이다. 10절 판의 [3]~[9]는 선별 기준의 원저다.
LEGACY_ALTERNATIVE_TARGET = ("[3] Oustric V 외. 사람 EPP 세포에서 안티센스 올리고뉴클레오타이드로 FECH 스플라이싱 교정. "
                             "Am J Hum Genet (2014). https://doi.org/10.1016/j.ajhg.2014.02.010")

# 제출본_점검.py가 본문에서 글자 그대로 찾는 토큰이다. SKILL.md에는 요구가 있으나 절별 요청에는
# 빠져 있어서 단일 실행 재현본이 이 항목들을 놓쳤다. 요청에 함께 싣고 재시도 루프에서 누락을 되돌려 준다.
SUBMISSION_TOKENS = {
    2: ["305", "213", "46"],
    3: ["ChEMBL 37", "Python 3.14.6", "CPU"],
    5: ["11종", "0.45", "0.55", "24,962", "1,000"],
    8: ["사후", "0.519", "0.306", "0.329", "0.588", "133", "0.267"],
    9: ["25,407", "24,962", "20,603", "합집합"],
    10: ["28", "6", "90~135", "2단계", "24,962", "75백분위", "4.57", "77.7", "121", "4.307"],
}
# 10절 마지막 문단에서만 확인하는 마감 토큰. 절 어딘가가 아니라 닫는 문단에 있어야 한다.
CLOSING_TOKENS = ["계산 가설", "처방", "IC₅₀", "용해도", "305", "CPU"]
# SKILL.md의 용어·금칙 규칙 중 본문 문장에 직접 영향을 주는 것. 시스템 메시지에만 두면 지켜지지 않았다.
# 값만 떨어져 나가면 주어가 뒤바뀐다. 모든 필수 표기를 "대상 - 지표 - 값" 한 줄로 전달한다. 첫 칸은 본문에 글자 그대로 있어야 하는 표기다.
SUBMISSION_FACTS = {
    2: [("305", "평가에 쓴 실측값 - 분할 합계 - 305개(문헌에서 모은 값이며 이 연구의 직접 측정값이 아님)"),
        ("213", "학습 분할 - 분자 수 - 213개"),
        ("46", "검증 분할과 시험 분할 - 각 분자 수 - 46개")],
    3: [("ChEMBL 37", "자료 - 공개 스냅샷 버전 - ChEMBL 37"),
        ("Python 3.14.6", "실행 환경 - 언어 버전 - Python 3.14.6"),
        ("CPU", "실행 환경 - 연산 장치 - CPU 전용")],
    5: [("11종", "고정 ADMET 문턱 섭동 - 종류 수 - 11종(동시 0.45·0.50·0.55 세 가지, hERG·Ames·DILI·CYP3A4 개별 0.45·0.55 여덟 가지)"),
        ("0.45", "고정 ADMET 문턱 섭동 - 하한 값 - 0.45"),
        ("0.55", "고정 ADMET 문턱 섭동 - 상한 값 - 0.55"),
        ("24,962", "부트스트랩 복원추출의 모집단 - 선별 통과 모분자 수 - 24,962개"),
        ("1,000", "부트스트랩 - 복원추출 횟수 - 1,000회")],
    8: [("사후", "8절 첫 문장 - 분석 성격 - 사후 분석(후보 순위와 선별 기준은 다시 계산하지 않음)"),
        ("0.519", "비토퍼틴 - 학습 최근접 유사도 - 0.519"),
        ("0.306", "최종 후보 세 개 - 학습 최근접 유사도 범위의 작은 끝 - 0.306"),
        ("0.329", "최종 후보 세 개 - 학습 최근접 유사도 범위의 큰 끝 - 0.329"),
        ("0.588", "후향 회수 - AUROC - 0.588"),
        ("133", "후향 회수 AUROC 0.588 - 라벨을 섞은 모델 중 따라온 수 - 500개 중 133개"),
        ("0.267", "후향 회수 AUROC 0.588의 섞기 검정 - p값 - 0.267")],
    9: [("25,407", "별도 FECH 단독 평가 - 분모 - 25,407개"),
        ("24,962", "RF 선별 통과군 - 분자 수 - 24,962개"),
        ("20,603", "Chemprop 선별 통과군 - 분자 수 - 20,603개"),
        ("합집합", "25,407개의 집단 - 구성 - RF 선별 통과 24,962개와 Chemprop 선별 통과 20,603개의 합집합")],
    10: [("28", "사람이 설계한 분자 - 전체 수 - 28개"),
         ("6", "사람이 설계한 분자 28개 - TPSA 90~135 Å²와 SCScore ≤ 3.90을 동시에 만족한 수 - 6개"),
         ("90~135", "사람이 설계한 분자 28개 중 6개 - 동시에 만족한 TPSA 범위 - 90~135 Å²(SCScore ≤ 3.90과 함께)"),
         ("2단계", "TPSA·SCScore를 동시에 만족한 6개 - 전원 탈락한 단계 - 2단계 거리 조건"),
         ("24,962", "SCScore ≤ 3.90의 기준 집단 - 분자 수 - ChEMBL 선별 통과군 24,962개"),
         ("75백분위", "SCScore ≤ 3.90 - 정한 방법 - 통과군의 75백분위"),
         ("121", "실측 강력 GlyT1 억제제 - 분자 수 - 121개"),
         ("4.57", "실측 강력 억제제 121개 - SCScore 중앙값 - 4.57"),
         ("77.7", "실측 강력 억제제 121개 중 94개 - 3.90 초과 비율 - 77.7%"),
         ("4.307", "비토퍼틴 - SCScore - 4.307")],
}
# 절별 본문(제목·캡션 제외, 공백 포함) 글자 범위와 최소 문단 수. 목표는 기존 제출본의 절별 실측 글자 수(합계 12,822자)이고 허용은 -2.5%~+20%다.
# 3·8·10절은 필수 수치를 모두 담으면 처음에 15~30% 길게 나오므로 +10%로는 수렴하지 않았다. 대신 합계가 예산을 넘으면 총량 보정이 가장 긴 절을 다시 쓴다. 초록 약 300자를 더한 합계는 점검 스크립트가 본다.
# 상한 문구만 있고 하한이 없던 때 클린 런이 13,109자 대신 11,116자로 줄었다.
SECTION_TARGET = {1: 662, 2: 1551, 3: 1657, 4: 1111, 5: 1578, 6: 691, 7: 877, 8: 1521, 9: 1249, 10: 1925}
SECTION_CHARS = {1: (645, 794), 2: (1512, 1861), 3: (1616, 1988), 4: (1083, 1333), 5: (1539, 1894), 6: (674, 829), 7: (855, 1184), 8: (1483, 1825), 9: (1218, 1499), 10: (1877, 2310)}
# 총량 보정 단계가 일시적으로 좁히는 상한과 재시도 횟수.
# 7절은 표 3의 6행 경위를 말로 풀어야 해서 +20%(1,052자)에 닿지 못한 실행이 있어 +35%로 넓혔다(총량 보정은 그대로).
HI_OVERRIDE = {}
MAX_ATTEMPTS = [8]
BODY_BUDGET = 13800  # 초록을 포함한 합계(줄바꿈 제외, 제출본_점검.py와 같은 기준)가 이 값을 넘으면 가장 길어진 절부터 다시 쓴다
COMPRESS_ATTEMPTS = 3  # 총량 보정 한 번의 재시도 횟수
COMPRESS_SECTIONS = 4  # 총량 보정이 시도하는 절 수의 상한. 필수 수치가 많은 절은 거듭 실패하므로 시간을 제한한다
SECTION_PARAGRAPHS = {1: 3, 2: 4, 3: 5, 4: 4, 5: 4, 6: 3, 7: 4, 8: 5, 9: 4, 10: 4}
# 약어 규칙(문서 전체): 초록은 풀네임을 독립해서 한 번, 1절 본문은 풀네임(약어)를 한 번, 2절 이후는 약어만 쓴다.
ABBREVIATIONS = [("적혈구생성 프로토포르피린증", "EPP"), ("글리신 수송체 1", "GlyT1"),
                 ("페로킬라테이스", "FECH"), ("프로토포르피린 IX", "PPIX")]
# 지침 JSON에 남은 옛 분량 상한과 옛 표기. 해시로 검증하는 파일은 두고, 읽을 때만 바꾼다.
LEGACY_TEXT = [("랜덤 포레스트(RF)", "RF"), ("순위 상관", "순위상관"),
               ("캡션은 각각 번호 포함 22자 이내", "캡션은 각각 번호를 포함해 패널 구성과 비교 축이 드러나는 한 줄(36~90자)"),
               ("캡션별 노트는 원자료이므로 핵심을 22자 안으로 축약한다", "캡션별 노트의 패널 구성과 비교 축을 한 줄로 구체화한다"),
               ("결산 네 가지를 넣되 본문 전체를 950자 이내로 쓴다", "결산 네 가지를 모두 넣는다"),
               ("한 문단을 400자 안쪽으로 맞춘다. 숫자가 열 개를 넘어가면 문단을 더 쪼갠다", "한 문단은 3~4문장으로 맞춘다"),
               ("본문은 1,300자 이내로 맞추고", "본문은 추가_검산에 적힌 글자 수에 맞추고")]
FIRST_SECTION_INSTRUCTION = (
    "첫 문단(paragraphs[0])은 후보와 첫 검증 질문만 담는다. 첫 문장에 CHEMBL4575765를 넣고 EPP·GlyT1은 풀네임(약어) 한 구절로만 "
    "정의한다. 이어서 Random Forest(RF) 기준 고정 ADMET 2위·중앙값 1위로 상위 3개 공통인 유일한 분자라는 이유와 사람 GlyT1·GlyT2 "
    "흡수 IC₅₀ 비교 계획을 쓴다. 첫 문단에는 FECH·페로킬라테이스·PPIX·글리신·헴 기전을 쓰지 않는다. 둘째 문단이 FECH 결핍에서 "
    "PPIX 축적, 글리신 → 헴 합성 → GlyT1 공급까지의 기전을 한 번만 풀고 비토퍼틴 근거 [1][2]를 잇는다. 같은 설명을 두 문단에 "
    "되풀이하지 않는다.")


BODY_TERM_RULES = [
    "'랜덤 포레스트'라고 쓰지 않는다.",
    "본문 문장은 명사구·개조식('~기존 필터 통과 2개.', '~ESOL만 미달.')으로 끝내지 않고 주어와 서술어를 갖춘 평서문('~했다.', '~이다.')으로 마무리한다.",
    "한 문장에는 사실 하나나 둘만 담는다. 쉼표와 연결어미로 세 가지 이상을 잇지 말고 문장을 나눈다.",
    "자료에 없는 해석('이러한 결과는 ~를 의미한다', '이는 ~를 시사한다')을 문단 끝에 덧붙이지 않는다. 관찰한 사실과 측정 제안만 쓴다.",
    "'순위상관'으로 붙여 쓴다('순위 상관' 금지). 네 자리 이상 정수에는 천 단위 쉼표를 넣는다(1,024).",
    "그림·표 캡션은 패널 구성이나 비교 축이 드러나게 한 줄(36~90자, 길어도 110자)로 쓴다. 본문 수치를 캡션에 되풀이하지 않는다.",
    "필수 수치를 'A · B · C' 형태의 가운뎃점 나열문으로 본문에 복사하지 않는다. 모든 수치는 주어·서술어·비교 대상이 "
    "드러나는 완결 문장으로 풀어 쓴다.",
    "약어는 정의를 한 번만 한다. 초록은 풀네임(약어)를 독립해서 한 번 쓰고, 본문은 1절에서 풀네임(약어)를 한 번 쓴 뒤 약어만 쓴다. "
    "'Random Forest(RF)'는 1절 본문에서만 병기하고 2절 이후 본문과 모든 캡션은 'RF'만 쓴다. 초록에는 'Random Forest'와 'RF'를 "
    "쓰지 않는다. 2절 이후에는 EPP·GlyT1·FECH·PPIX의 풀네임과 (glycine)·(heme) 병기를 다시 쓰지 않는다. "
    "'페로킬라테이스(FECH)'는 허용 용어다.",
    "분자 ID와 수치는 한 문장 안에서 짝을 지킨다. 값을 '이 분자의' 같은 대용어로 잇지 않고 분자 ID나 대상을 주어로 쓴다.",
    "seed·Pareto·Track은 영문 그대로 쓴다. '시드'·'씨앗'·'파레토'·'트랙'은 금지어다.",
    "'동결'·'활성 의견'·'P-gp'는 본문과 캡션에 넣지 않는다.",
    "자리표시자와 자기지시 표현을 그대로 출력하지 않는다. 제목과 문단은 실제 내용으로 채운다.",
    "내부 파일명·폴더 경로·CSV 열 이름과 임시 기호 [L1]~[L7]을 본문과 캡션에 쓰지 않는다.",
    "문단 끝에 '이 수치는 ~를 보여준다', '이 비교는 ~의 보조 근거이다', '이 추정은 ~에 참고한다' 같은 내용 없는 요약성 필러 문장을 "
    "반복해 붙이지 않는다. 용해도는 '수용해도' 또는 '용해도'로 쓰고, 본문·표·캡션 어디에도 '수용도'로 쓰지 않는다.",
    "'이 비교는 ~' 형태의 메타 설명 문장은 되도록 쓰지 않고 판단을 주어·수치·서술어로 바로 쓴다. "
    "비교 대상·조건·해석 한계처럼 사실 전달에 꼭 필요한 내용은 남긴다.",
    "편집 과정('값만 남겨 비교했다', '범위로 줄였다')과 인용 지침('원저를 인용하지 않는다', '이 문단에서만 인용한다')은 본문에 쓰지 않는다. "
    "캡션에는 그려진 것만 적고 없는 것('좌표축은 없다')을 적지 않는다.",
    "(권장) 265는 대안 패널 317개에 든 서로 다른 Murcko 골격 수다('265개가 골격 기반'이 아니다). 0.306~0.329는 세 후보의 관측 범위이며 "
    "'하한'·'상한'으로 부르지 않는다. 선별 하한은 0.30이다. 표 3 캡션에는 누적 629개를 적는다.",
    "(권장) 같은 문장이나 측정 제안을 두 번 쓰지 않는다. 10절은 문단당 3~6문장, 600자 안팎으로 나누고 '…않는다/없다'를 잇달아 되풀이하지 않는다.",
    # 권장 안내다. 새 재시도 조건을 만들지 않고 제출본_점검.py가 WARN으로만 알린다.
    "(권장) 한 문장에 '…이유는 …때문이다'로 이유를 두 번 말하지 않는다. 독자에게 쓰는 방법을 말하는 문장"
    "('…함께 적어야 한다', '243과 245는 정렬 모델이 같고 …')도 쓰지 않고 두 값을 바로 대비한다. "
    "실측이 없는 절에서는 근거 없이 '…확인했다'로 끝맺지 말고 값이 나온 단계나 표를 주어로 쓴다.",
]

CAPTION_SECTION_HEADING = "### 캡션과 표"


def caption_guidance(figs):
    """SKILL.md의 «캡션과 표»와 «도표 매니페스트»에서 이 절의 도표에 해당하는 부분만 뽑는다.
    절별 요청의 시스템 메시지는 SKILL.md 전체가 아니므로 캡션 규칙이 모델에 닿으려면 여기서 실어야 한다.
    그림 N 전용 항목은 그 그림이 이 절에 있을 때만 싣는다."""
    text = read(SKILL / "SKILL.md")
    head = text.index(CAPTION_SECTION_HEADING)
    block = text[head:].split("\n### ", 2)[0].splitlines()[1:]
    numbers = {re.sub(r"\D", "", f) for f in figs if f.startswith("그림")}
    rules = []
    for line in block:
        if not line.startswith("* "):
            continue
        only = re.match(r"\* \*\*그림 (\d+)의 실제 구성", line)
        if only and only.group(1) not in numbers:
            continue
        if line.startswith("* (안내) 실제 파일") and not numbers & {"5", "6"}:
            continue
        rules.append(line[2:])
    manifest = [line.strip("| ").split(" | ", 2) for line in text.split("## 도표 매니페스트", 1)[1].splitlines()
                if line.startswith("| ") and any(line.startswith(f"| {f} |") for f in figs)]
    return {"캡션_규칙": rules,
            "도표_매니페스트(파일명은 본문·캡션에 쓰지 않는다)": [f"{n} | {note.rstrip(' |')}" for n, _, note in manifest]}


def bullets(tokens):
    """필수 표기를 줄바꿈 목록으로 전한다. 가운뎃점으로 이으면 모델이 그 나열을 본문에 그대로 옮긴다."""
    return "".join("\n- " + str(token).replace(" - ", " | ") for token in tokens)


def dot_chains(text):
    """본문에 새어 나온 체크리스트식 가운뎃점 나열. 띄어 쓴 ' · ' 세 항목 이상만 본다.
    0.306·0.315·0.329나 hERG·Ames·DILI처럼 붙여 쓴 병렬 표기까지 막으면 모델이 설명을 지워 문장이 짧아진다.
    그림·표 아래 «원자료» 줄(render_docx.py의 source_line)의 ' · '는 정상 구분자이며 이 검사는 원고 JSON의 본문·캡션·초록에만 쓴다."""
    found = []
    for match in re.finditer(r"[^\s·()]+(?:\s*·\s*[^\s·()]+){2,}", text):
        chain = match.group()
        items = len(chain.split("·"))
        if re.search(r"\s·|·\s", chain) and items >= 3:
            found.append(chain)
    return found


@lru_cache(maxsize=1)
def value_bindings():
    return json.loads(read(SKILL / "references/value_bindings.json"))["bindings"]


def binding_issues(number, text):
    """분자 ID와 값이 한 문장에서 묶여 있는지 본다. 값만 있고 주어가 없으면 다른 분자의 값으로 읽힌다."""
    issues = []
    parts = [part for part in re.split(r"(?<=[.!?])\s+|\n", text) if part.strip()]
    for rule in value_bindings():
        if rule["section"] != number:
            continue
        hits = [part for part in parts if re.search(r"(?<![\d.,])" + re.escape(rule["value"]) + r"(?!\d)", part)]
        if not hits:
            issues.append(f"{rule['label']}을(를) 본문에 적는다. {rule['subject']}를 주어로 한 문장 안에 값 {rule['value']}를 함께 쓴다.")
        elif bad := [part for part in hits if rule["subject"] not in part]:
            issues.append(f"{rule['value']}은(는) {rule['label']}이다. 값 {rule['value']}이 있는 문장에 주어 {rule['subject']}를 "
                          f"넣어 다시 쓴다(주어를 '이 분자' 같은 대용어로 바꾸지 않는다): \"{bad[0].strip()[:60]}\"")
    return issues


def style_issues(number, section):
    """가운뎃점 나열 금지와 Random Forest(RF) 1회 정의를 절 단위로 결정적으로 검사한다."""
    paragraphs = section.get("paragraphs") or []
    captions = section.get("captions") or []
    body = "\n".join(p for p in paragraphs if isinstance(p, str))
    everything = "\n".join([str(section.get("heading", "")), body, *(c for c in captions if isinstance(c, str))])
    issues = []
    if chains := dot_chains(everything):
        issues.append("다음 가운뎃점 나열을 각각 주어·서술어가 있는 완결 문장으로 풀어 쓴다:" + bullets(chains))
    full = len(re.findall(r"Random\s*Forest", everything))
    if number == 1:
        first = re.search(r"(?<![A-Za-z])RF(?![A-Za-z])", body)
        defined = body.find("Random Forest(RF)")
        if full != 1 or defined < 0 or first.start() < defined:
            issues.append("1절 본문에서 모델 이름이 처음 나오는 자리에 'Random Forest(RF)'를 정확히 한 번 쓰고, "
                          "그 뒤와 캡션에서는 'RF'만 쓴다.")
    elif full:
        issues.append("'Random Forest'는 1절에서 이미 정의했다. 이 절의 제목·본문·캡션에서는 'RF'만 쓴다.")
    return [*issues, *binding_issues(number, body)]


def length_guidance(number):
    low, high = SECTION_CHARS[number]
    high = HI_OVERRIDE.get(number, high)
    return (f"이 절의 본문(제목·캡션 제외)은 공백 포함 {SECTION_TARGET[number]}자 안팎(허용 {low}~{high}자)으로, "
            f"문단 {SECTION_PARAGRAPHS[number]}개 이상으로 쓴다. {high}자를 넘기지 않는다. "
            "문단마다 3~4문장이며 문단 하나에 한 주제만 담는다. 앞 절 요약은 덧붙이지 않되, 이 절의 필수 설명·한계·근거는 줄이지 않는다. "
            f"허용 상한은 채울 분량이 아니다. {SECTION_TARGET[number]}자에 가깝게, 필수 수치가 많은 절도 목표의 약 +10%(약 {round(SECTION_TARGET[number] * 1.1)}자) 안에서 끝낸다. "
            "초록을 포함한 합계가 13,800자를 넘으면 권장 13~14쪽을 지키기 어렵다.")


def read(path):
    return path.read_text(encoding="utf-8-sig")


def save(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def find_key(name):
    value = os.environ.get(name)
    if not value and os.name == "nt":
        import winreg
        try:
            with winreg.OpenKey(winreg.HKEY_CURRENT_USER, "Environment") as registry:
                value = winreg.QueryValueEx(registry, name)[0]
        except OSError:
            pass
    if isinstance(value, str) and value.strip():
        return value.strip()
    return None


def get_key(name):
    value = find_key(name)
    if not value:
        raise ValueError(f"{name}가 설정되지 않았습니다.")
    return value


def resolve_auto_mode(provider, key_env):
    """Return (provider, key_env) when an API key is available, else (None, None)."""
    if key_env:
        if find_key(key_env):
            resolved_provider = provider or ("upstage" if key_env == "UPSTAGE_API_KEY" else "aimy")
            return resolved_provider, key_env
        return None, None
    candidates = (
        [("upstage", "UPSTAGE_API_KEY")] if provider == "upstage"
        else [("aimy", "AIMY_API_KEY")] if provider == "aimy"
        else [("upstage", "UPSTAGE_API_KEY"), ("aimy", "AIMY_API_KEY")]
    )
    for cand_provider, cand_env in candidates:
        if find_key(cand_env):
            return cand_provider, cand_env
    return None, None


def fresh_records_dir():
    base = ROOT / "report/작성기록" / f"재현기록_{time.strftime('%Y%m%d_%H%M%S')}"
    candidate = base
    suffix = 2
    while candidate.exists():
        candidate = base.with_name(f"{base.name}_{suffix}")
        suffix += 1
    return candidate


def exhibits():
    def figure(path, source, height):
        return {"figure": {"path": path, "source": source, "max_height_mm": height}}

    return [
        [{"table": {"headers": ["사람 표적", "구조 ID와 상태", "해상도", "결합 물질"],
                    "rows": [["GlyT1 (SLC6A9)", "8WFJ · 야생형", "3.35 Å", "ALX-5407"],
                             ["FECH", "2HRE · E343K 변이", "2.50 Å", "PPIX"]],
                    "source": TARGET}}],
        [figure("experiment/model_selection_summary/model_selection.png", [PERF, "experiment/model_comparison/paired_mae.csv"], 68),
         {"figure": {"path": "experiment/model_selection_summary/model_resources.png",
                     "source": ["experiment/model_selection_summary/execution.csv",
                                "experiment/model_selection_summary/unused.csv"],
                     "width_mm": 174}}],
        [figure("experiment/selection_audit/screening_branches.png",
                ["experiment/scaffold_quota/screening_funnel.csv",
                 "experiment/selection_audit/admet_scenario_counts.csv",
                 "experiment/retrospective_enrichment/metrics_operational.csv"], 150)],
        [figure("experiment/external_libraries/report_coverage.png",
                ["experiment/external_libraries/added_coverage.csv",
                 "experiment/external_libraries/rarefaction.csv"], 74),
         {"table": seed_table()}],
        [figure("experiment/selection_audit/report_candidate_panels_labeled.png", ["experiment/candidate_comparison/candidates.csv", "experiment/selection_audit/admet_finalists.csv"], 71),
         figure("experiment/selection_audit/finalist_rank_comparison.png",
                ["experiment/selection_audit/finalist_decisions.csv",
                 "experiment/selection_audit/whole_library_model_comparison/comparison.csv",
                 "experiment/selection_audit/whole_library_model_comparison/paired_uptake/same_assay_pairs.csv"], 89)],
        [figure("experiment/selection_audit/finalist_selectivity.png",
                ["experiment/selection_audit/finalist_decisions.csv", "experiment/glyt2_selectivity/summary.json",
                 "experiment/glyt2_selectivity/pair_document_evaluation.csv"], 138)],
        [{"table": {"headers": ["시점과 질문", "더한 후보", "8WFJ 누계", "기준 자세·판정"],
                    "rows": [["9J8D · 초기 대조검증", "예비 5개", "9J8D 별도", "RMSD 3.776 Å · 대조군 AUROC 0.667(6개)"],
                             ["8WFJ · F-1 대조검증", "0개", "0개", "RMSD 1.520 Å · 대조군 AUROC 0.500(4개)"],
                             ["RF 상위 근접군", "67개", "67개", "RF 1위 예측의 2배 이내 · 24골격"],
                             ["구조 대표 표본 보강", "512개", "579개", "미선정 절반에 대표 제공 · 대표율 50.02%"],
                             ["선발 후보·시나리오 비교", "3개 + 7개", "589개", "고정 ADMET 최종 3개와 신규 7개"],
                             ["RF–Chemprop 순위 엇갈림", "40개", "629개", "사전 기하 기준 35/40 · 배경 459/589"]],
                    "source": ["experiment/week3_docking/summary.json", DOCK,
                               "experiment/docking_selection_design/docking_history.md",
                               "experiment/docking_8wfj_disagreement/background_rate.csv"]}}],
    ]


# 표 성격의 도판은 본문 영역(174 × 257mm)에서 높이를 제한한다. 그림 2를 167mm로 두면 2쪽 하단이
# 통째로 비고 전체가 한 쪽 늘어나므로, 조판 직전에 저장한 배치에도 같은 상한을 적용한다.
FIGURE_HEIGHT_CAP = {"experiment/model_selection_summary/model_resources.png": 130}


def apply_height_budget(layout):
    for section in layout:
        for item in section if isinstance(section, list) else [section]:
            figure = item.get("figure")
            if figure and figure.get("path") in FIGURE_HEIGHT_CAP:
                figure.pop("width_mm", None)
                figure["max_height_mm"] = FIGURE_HEIGHT_CAP[figure["path"]]
    return layout


def seed_table():
    path = "experiment/generative/seed_sensitivity/summary.csv"
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    columns = ("seed_id", "draws", "qualified_scaffolds", "absent_from_chembl37",
               "absent_from_chembl37_and_original_all_generated")
    values = [[row[key] for key in columns] for row in rows]
    for row in values:
        if row[0] == "deduplicated_union":
            row[0] = "중복 제거 합계"
    return {"headers": ["출발 분자", "생성 횟수", "통과 골격", "ChEMBL에 없음", "원 생성물에도 없음"],
            "rows": values, "source": path}


def selected_rows(path, fields, **filters):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as stream:
        return [{key: row[key] for key in fields} for row in csv.DictReader(stream)
                if all(row[key] == value for key, value in filters.items())]


def sidelined_models(fixed):
    """Figure 2 lists these; the ranking never used them. Keep their results in the frozen evidence."""
    base = "experiment/model_comparison/"
    mae = {}
    for row in selected_rows(base + "b6/metrics.csv", ["split", "model", "MAE"]):
        mae.setdefault(row["split"], {})[row["model"]] = round(float(row["MAE"]), 3)
    columns = {"RF_rank": "RandomForest", "Chemprop_rank": "Chemprop", "ChemBERTa-2_rank": "ChemBERTa-2",
               "AttentiveFP_rank": "AttentiveFP", "lightgbm_score_rank": "LightGBM"}
    wanted = {row["molecule_id"] for row in fixed}
    ranks, access = {}, {}
    with gzip.open(ROOT / (base + "b6/qualified_ranks.csv.gz"), "rt", encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["molecule_id"] in wanted:
                ranks[row["molecule_id"]] = {label: int(row[column]) for column, label in columns.items()}
    with gzip.open(ROOT / "experiment/synthetic_accessibility/qualified_scores.csv.gz", "rt",
                   encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["cohort"] == "chembl" and row["molecule_id"] in wanted:
                access[row["molecule_id"]] = {"RAscore": round(float(row["rascore"]), 5),
                                              "SCScore": round(float(row["scscore"]), 2)}
    pool, = [row for row in selected_rows("experiment/synthetic_accessibility/summary.csv",
             ["cohort", "parents", "ra_at_least_050", "ra_at_least_090", "scscore_p75"]) if row["cohort"] == "chembl"]
    generated = {row["scenario"]: row["retained"] for row
                 in selected_rows("experiment/synthetic_accessibility/gate_summary.csv",
                                  ["cohort", "scenario", "retained"]) if row["cohort"] == "reinvent"}
    return {"대조_모델_사후비교": {
                "적용범위": "ChemBERTa-2·AttentiveFP·LightGBM은 같은 골격 분할로 학습한 뒤 통과 모분자 24,962개와 외부 특허 49개에만 적용했다. 전수 점수화와 순위 결정에는 쓰지 않았다.",
                "같은_분할_MAE": mae, "최종후보_순위_24962개중": ranks,
                "외부_특허_49개_분류": selected_rows(base + "patent_metrics.csv",
                                            ["model", "n", "sensitivity", "specificity"], scope="pooled"),
                "읽는_법": "검증 MAE가 가장 낮은 모델은 LightGBM(0.676)이고 시험 MAE가 가장 낮은 모델은 RF(0.981)다. 순위 규칙은 RF·Chemprop의 검증 MAE로 사전에 확정한 뒤 자료를 보고 바꾸지 않았다. 최종 세 후보의 상위 순위는 RF에서만 남는다."},
            "합성_접근성": {
                "채점_범위": "SCScore·RAscore·SAscore로 ChEMBL·생성물·외부 라이브러리 25,685행(고유 25,637개)을 채점",
                "ChEMBL_통과군": pool, "생성물_잔존": generated, "최종_후보_점수": access,
                "읽는_법": "RAscore ≥0.5는 통과군 24,962개 중 24,351개를 남겨 거른 조건이 아니다. 최종 세 후보는 RAscore 0.999 이상이지만 SCScore는 통과군 75백분위 3.90을 두 후보가 넘는다. 생성물에서는 같은 두 조건이 482개를 15개로 줄인다."}}


def engine_comparison():
    """The second docking engine on the same controls."""
    summary = json.loads(read(ROOT / "experiment/docking_engine_comparison/summary.json"))
    structural = summary["structural"]
    return {"수용체": summary["receptor"], "대조군": summary["control_count"],
            "AUROC": {name: method["auc"] for name, method in summary["methods"].items()},
            "짝지은_강약": {name: f"{method['matched_wins']}/{method['matched_pairs']}"
                        for name, method in summary["methods"].items()},
            "기준리간드_RMSD_Å": {"Vina": round(structural["vina_top_rmsd_A"], 3),
                              "GNINA": round(structural["gnina_top_rmsd_A"], 3)},
            "엔진간_순위상관": summary["between_engine_spearman"],
            "읽는_법": "두 엔진 모두 자세 재현 2 Å 기준은 통과하고 활성 판별 기준 0.75에는 미달했다. 엔진을 바꾸는 것으로는 해결되지 않는다."}


def exploratory_docking(fixed, original):
    """Freeze the independent 8WFJ search as observed when a fresh request is built."""
    first = ROOT / "experiment/docking_8wfj_67"
    expanded = ROOT / "experiment/docking_8wfj_expanded"
    if not (first / "summary.json").is_file():
        return None

    sources = {}

    def recorded(path):
        data = path.read_bytes()
        sources[path.relative_to(ROOT).as_posix()] = hashlib.sha256(data).hexdigest()
        return data.decode("utf-8-sig")

    def cohort_rows(path):
        rows = list(csv.DictReader(recorded(path).splitlines()))
        by_id = {r["molecule_id"]: r for r in rows}
        if len(by_id) != len(rows):
            raise ValueError(f"Repeated docking ID in {path}")
        return by_id

    def checked_ranking(directory, summary):
        path = directory / "ranking.csv"
        ranking = cohort_rows(path)
        if (sources[path.relative_to(ROOT).as_posix()] != summary["ranking_sha256"]
                or len(ranking) != summary["ligands"]):
            raise ValueError(f"Docking summary and ranking disagree in {directory}")
        return ranking

    first_summary = json.loads(recorded(first / "summary.json"))
    scored = checked_ranking(first, first_summary)
    first_ids = set(scored)
    planned_ids = set(first_ids)
    completed_ids = set(first_ids)
    target = len(first_ids)
    state = "기존 탐색 패널 완료"
    if (expanded / "selection.json").is_file():
        selection = json.loads(recorded(expanded / "selection.json"))
        target = selection["n_total"]
        if selection["n_previous"] != len(first_ids) or selection["n_new"] + len(first_ids) != target:
            raise ValueError("Expanded docking denominators disagree with the first cohort")
        primary_rows, primary_jobs, primary_run = {}, {}, {}
        for directory in (expanded, expanded / "replacement"):
            if not (directory / "candidates.csv").is_file():
                continue
            candidate_rows = cohort_rows(directory / "candidates.csv")
            inputs = set(candidate_rows)
            if directory == expanded:
                primary_rows = candidate_rows
            if inputs & planned_ids:
                raise ValueError(f"Docking cohorts overlap in {directory}")
            planned_ids.update(inputs)
            manifest = directory / "gnina_runs.json"
            if manifest.is_file():
                run = json.loads(recorded(manifest))
                jobs = run["jobs"]
                job_ids = [job["id"] for job in jobs]
                if len(set(job_ids)) != len(jobs) or set(job_ids) - inputs:
                    raise ValueError(f"Unexpected docking job IDs in {directory}")
                if directory == expanded:
                    primary_run = run
                    primary_jobs = {job["id"]: job for job in jobs}
                completed_ids.update(job["id"] for job in jobs if job["exit_code"] == 0
                                     and job["sdf_records"] > 0 and job["pose_sha256"]
                                     and job["log_sha256"] and job["host_verified_utc"])
        queue_path = expanded / "acceleration/queue.json"
        if queue_path.is_file():
            queue = json.loads(recorded(queue_path))
            source_hash = sources[(expanded / "candidates.csv").relative_to(ROOT).as_posix()]
            if queue["source_candidate_csv_sha256"] != source_hash or selection["candidate_csv_sha256"] != source_hash:
                raise ValueError("Sidecar queue differs from the frozen primary docking panel")
            order, reserved = list(primary_rows), set()
            for index, tranche in enumerate(queue["tranches"], 1):
                name, ids, positions = tranche["name"], tranche["ids"], tranche["positions_1based"]
                if (name != f"tranche_{index:04d}" or not ids or len(set(ids)) != len(ids) or reserved.intersection(ids)
                        or any(not queue["tail_floor_1based"] <= i <= len(order) for i in positions)
                        or ids != [order[i - 1] for i in positions]):
                    raise ValueError(f"Invalid isolated GNINA cohort reservation: {name}")
                reserved.update(ids)
                directory = queue_path.parent / name
                manifest = directory / "gnina_runs.json"
                if not manifest.is_file() and tranche["stage"] != "verified":
                    continue  # Reservation or partially copied files have no committed result.
                run = json.loads(recorded(manifest))
                candidates = cohort_rows(directory / "candidates.csv")
                subset = json.loads(recorded(directory / "selection.json"))
                subset_sha = sources[(directory / "candidates.csv").relative_to(ROOT).as_posix()]
                if (list(candidates) != ids or any(candidates[key] != primary_rows[key] for key in ids)
                        or subset["source_candidate_csv_sha256"] != source_hash or subset["positions_1based"] != positions
                        or run["candidate_csv_sha256"] != subset_sha or subset["candidate_csv_sha256"] != subset_sha
                        or (primary_run and any(run[k] != primary_run[k] for k in
                                                ("archive_protocol_sha256", "binary_sha256", "thread_env")))):
                    raise ValueError(f"Frozen docking inputs differ for {name}")
                seen = set()
                for job in run["jobs"]:
                    key = job["id"]
                    if (key not in candidates or key in seen or job["exit_code"] or job["sdf_records"] < 1
                            or not job["host_verified_utc"] or job["ligand_sha256"] != candidates[key]["sdf_sha256"]
                            or file_sha(directory / "poses" / (key + ".sdf")) != job["pose_sha256"]
                            or file_sha(directory / "logs" / (key + ".log")) != job["log_sha256"]
                            or (key in primary_jobs and job != primary_jobs[key])):
                        raise ValueError(f"Invalid or inconsistent isolated docking evidence for {key}")
                    seen.add(key)
                if tranche["stage"] == "verified" and seen != set(ids):
                    raise ValueError(f"Incomplete verified tranche {name}")
                completed_ids.update(seen)
        state = "전체 목표 미완료" if len(completed_ids) < target else "출력 검증 완료, 전체 순위 집계 전"
        if (expanded / "summary.json").is_file():
            summary = json.loads(recorded(expanded / "summary.json"))
            combined = checked_ranking(expanded, summary)
            if set(combined) - completed_ids:
                raise ValueError("Combined docking ranking contains unverified IDs")
            scored = combined
            if len(combined) == target and set(combined) == planned_ids == completed_ids:
                state = "전체 목표 도킹·순위 집계 완료"

    membership = []
    for group, rows in (("고정 ADMET 최종", fixed), ("활성 우선", original)):
        for row in sorted(rows, key=lambda r: int(r["panel_rank"])):
            mid = row["molecule_id"]
            result = scored.get(mid)
            membership.append({"구분": group, "후보순위": int(row["panel_rank"]), "molecule_id": mid,
                               "입력패널_포함": mid in planned_ids, "도킹출력_검증": mid in completed_ids,
                               "첫자세_CNNaffinity": float(result["CNNaffinity"]) if result else None})
    return {"기존_검증완료": len(first_ids), "추가_목표": target - len(first_ids), "전체_준비입력": len(planned_ids),
            "추가_검증완료": len(completed_ids - first_ids), "전체_목표": target,
            "전체_검증완료": len(completed_ids), "전체_상태": state,
            "후보_ID_대조": membership, "도킹원자료_SHA256": sources,
            "후보목록": ["experiment/selection_audit/finalist_decisions.csv",
                         "experiment/scaffold_quota/representatives.csv (ro5_cap3)"]}


def completed_finalist_docking(fixed):
    directory = ROOT / "experiment/docking_8wfj_admet_finalists"
    summary_file = directory / "summary.json"
    if not summary_file.is_file():
        return {}
    summary_bytes = summary_file.read_bytes()
    summary = json.loads(summary_bytes)
    if summary["status"] != "complete":
        return {}
    scores_file = directory / "candidate_scores.csv"
    scores_bytes = scores_file.read_bytes()
    if (hashlib.sha256(scores_bytes).hexdigest() != summary["candidate_scores_sha256"]
            or file_sha(ROOT / "experiment/selection_audit/finalist_decisions.csv") != summary["finalists_source_sha256"]):
        raise ValueError("Finalist docking scores or their nomination source differ from the completed summary")
    scores = []
    for row in csv.DictReader(scores_bytes.decode("utf-8-sig").splitlines()):
        values = {key: float(row[key]) for key in ("CNNscore", "CNNaffinity", "minimizedAffinity")}
        if not all(math.isfinite(v) for v in values.values()) or int(row["n_modes"]) < 1:
            raise ValueError("Invalid representative pose in the finalist docking results")
        scores.append({"molecule_id": row["molecule_id"], "고정_ADMET_순위": int(row["fixed_ADMET_rank"]),
                       "자세_수": int(row["n_modes"]), **values})
    scores.sort(key=lambda row: row["고정_ADMET_순위"])
    nominees = sorted((int(row["panel_rank"]), row["molecule_id"]) for row in fixed)
    if (summary["receptor"] != "8WFJ" or summary["ligands"] != len(scores) or len(scores) != 3
            or [(r["고정_ADMET_순위"], r["molecule_id"]) for r in scores] != nominees
            or sum(r["자세_수"] for r in scores) != summary["poses"]):
        raise ValueError("The direct docking cohort differs from the three nominated fixed-ADMET finalists")
    return {"고정_ADMET_최종후보_별도_직접도킹": {
        "수용체": summary["receptor"], "엔진": summary["engine"], "고정_ADMET_선정분자수": len(nominees),
        "검증완료_분자수": len(scores),
        "전체_자세수": summary["poses"], "대표자세": "GNINA CNNscore 순서의 첫 자세(mode 1)",
        "후보별_대표자세": scores, "대조군_AUROC": summary["control_AUROC"],
        "원자료_SHA256": {summary_file.relative_to(ROOT).as_posix(): hashlib.sha256(summary_bytes).hexdigest(),
                          scores_file.relative_to(ROOT).as_posix(): summary["candidate_scores_sha256"]}}}


def screening_rationale():
    audit = json.loads(read(ROOT / "experiment/gate_justification/summary.json"))
    held = audit["heldout_error_vs_similarity"]
    domain = audit["applicability_domain"]
    return {
        "사전확정_기준": audit["frozen_thresholds"],
        "최근접_학습_유사도": {
            "선별에_쓴_값": audit["frozen_thresholds"]["min_nearest_train_similarity"],
            "평가_분자": held["n"], "하한_미만": held["primary_comparison"]["below_gate"]["n"],
            "학습분자_자기제외_최근접유사도_사후_5백분위": round(domain["loo_nearest_neighbour_percentiles"]["p5"], 3),
            "문헌": "Sheridan 등(2004)은 20개 QSAR 자료에서 학습 이웃과의 유사도 및 이웃 수와 예측 정확도의 연관성을 보고했다. DOI 10.1021/ci049782w",
            "해석": "0.30은 먼 외삽을 줄이는 실용 하한이다. 0.631은 사후 분포 요약이다. 오차가 급변하는 최적 문턱은 확인되지 않았다."},
        "물성_판단": [
            "큰 분자와 높은 지용성은 흡수·투과 또는 용해도에 불리할 수 있다. Lipinski 등(1997)의 Ro5와 이 연구의 완화된 550 Da 및 logP 하한 −1을 구분한다. DOI 10.1016/S0169-409X(96)00423-1",
            "Veber 등(2002)은 랫드의 경구 생체이용률과 극성표면적 ≤140 Å² 및 회전결합 ≤10의 관계를 관찰했다. 이번 선별은 극성표면적을 적용했다. DOI 10.1021/jm020017n",
            "Delaney(2004)의 구조 기반 ESOL을 Walters의 RDKit 재적합식으로 계산했다. logS ≥−5(10 μM)는 용액에서 확보할 농도를 고려해 정한 값이다. 이후 ADMET-AI의 별도 용해도 예측과 구분한다. DOI 10.1021/ci034243x"],
        "물성별_탈락_중복허용과_단독": selected_rows("experiment/filter_ablation/properties_by_source.csv",
                    ["property", "entering_property_gate", "fail_property", "fail_this_property_only"],
                    cohort="library", source="all"),
        "외부특허_실측활성_ESOL_단독미달": selected_rows("experiment/filter_ablation/properties_by_source.csv",
                    ["entering_property_gate", "fail_this_property_only"], cohort="random",
                    source="external_patent", property="esol_logS"),
        "원자료": ["experiment/gate_justification/summary.json", "experiment/screening/protocol.json",
                   "experiment/scaffold_quota/screening_funnel.csv", "experiment/filter_ablation/properties_by_source.csv"]}


def docking_rationale():
    exp = ROOT / "experiment"
    last = exp / "docking_8wfj_disagreement/summary.json"
    if not last.is_file():
        return {}
    result = json.loads(read(last))
    if result["status"] != "complete":
        return {}
    replay = result["selection_replay"]
    sensitivity = json.loads(read(exp / "docking_8wfj_rank_sensitivity/summary.json"))
    coverage = json.loads(read(exp / "docking_8wfj_expanded/backup_proposal.json"))["proposed_panel"]
    initial, = selected_rows("experiment/docking_selection_design/coverage.csv",
                             ["undocked_parents", "covered_undocked_t0_5"], policy="original_67")
    cohort = next(row for row in result["groups"] if row["group"] == "all")
    background_file = last.with_name("background_rate.csv")
    background = selected_rows(background_file, ["meets"], group="prior_candidate") if background_file.is_file() else []
    return {"후속_도킹_선정근거": {
        "설계_시점": "초기 스크리닝 후 질문별로 확대했다. 9J8D 예비 5개는 두 상위 3개 목록의 합집합이며 첫 8WFJ 패널에도 포함된다.",
        "구조_대표": {
            "선정": "RF 예측 IC₅₀ 1위의 두 배 이내 67개가 한 부분구조에 편중됐다. 새 골격 중 미대표 분자를 가장 많이 포괄하는 후보를 더해 미선정 분자의 절반에 지문 유사도 ≥0.50인 대표를 둔 첫 규모가 579개였다.",
            "기존67_대표_미선정": [int(initial["covered_undocked_t0_5"]), int(initial["undocked_parents"])],
            "추가": "원안 512개 중 511개와 입체배치 보존 실패 1개를 대신할 1개를 도킹했다.",
            "실행후_대표_미선정": [coverage["covered_unselected"], coverage["unselected"]],
            "문헌": "Lyu 등(2019) 그림 3f에서 군집 대표만 도킹하면 상위 활성 골격을 놓칠 수 있었다. 50%는 이 과제의 구조 대표율 목표이며 활성 회수율은 별도다. DOI 10.1038/s41586-019-0917-9"},
        "고정_ADMET_및_순위민감도": {"이유": "579개 밖의 고정 ADMET·RF 최종 후보를 별도로 도킹했다. 네 선발 방식의 상위 3개 합집합에서 기존 자세를 재사용하고 새 분자만 추가했다.",
                                "고정_최종_재사용": sensitivity["reused_ligands"], "추가": sensitivity["new_ligands"]},
        "모델불일치": {"이유": "공통 적격·고정 ADMET 통과 미도킹 분자에서 RF와 Chemprop의 순위차가 큰 순서로 골격당 한 분자를 택했다.",
                    "기존과_겹침": replay["candidate_overlap_with_prior_589"], "추가": cohort["planned"],
                    "계산전_사전확정한_포켓기준을_충족한_분자": cohort["meets"],
                    "계산후_비교군_충족_전체": [sum(int(r["meets"]) for r in background), len(background)] if background else None},
        "고유_후보": replay["previously_docked_candidate_ids_checked"] + cohort["planned"] - replay["candidate_overlap_with_prior_589"],
        "이_분자들의_골격": replay["scaffolds_in_union"]}}


def evidence_for_writing():
    scope = "experiment/"
    fixed = selected_rows(scope + "selection_audit/finalist_decisions.csv",
                          ["molecule_id", "panel_rank", "median_panel_rank", "median_failed_endpoints",
                           "highlight_ko", "AMES", "nearest_train_similarity", "predicted_pIC50",
                           "delta_rf", "delta_chemprop", "delta_multitask"])
    selectivity = json.loads(read(ROOT / (scope + "glyt2_selectivity/summary.json")))
    steps = {row["stage"]: row for row in selected_rows(scope + "scaffold_quota/screening_funnel.csv",
                                                         ["stage", "count", "scaffold_groups"])}
    count = lambda stage: int(steps[stage]["count"])
    inventory = json.loads(read(ROOT / (scope + "full_library/source_manifest.json")))
    original = selected_rows(scope + "scaffold_quota/representatives.csv", ["molecule_id", "panel_rank"], scenario="ro5_cap3")
    rank_ids = [row["molecule_id"] for row in original]
    dili = [float(row["prediction"]) for row in selected_rows(scope+"admet_full/profile_candidates.csv",
            ["molecule_id","prediction"], endpoint="DILI") if row["molecule_id"] in rank_ids]
    rf = next(row for row in selected_rows(PERF, ["model","test_mae"]) if row["model"] == "RandomForest")
    activity = [float(row["predicted_pIC50"]) for row in fixed]
    early = json.loads(read(ROOT / (scope+"week3_docking/summary.json")))
    late = json.loads(read(ROOT / DOCK))
    first, = [row for row in fixed if row["median_panel_rank"]]
    seeds = seed_table()["rows"]
    paired = json.loads(read(ROOT / RANK_COMPARISON / "paired_uptake/measurement_review.json"))
    population = json.loads(read(ROOT / RANK_COMPARISON / "audit.json"))
    return {
        "1_첫_실험": {"최우선_ID": first["molecule_id"], "고정_순위": first["panel_rank"],
                  "항목별_중앙값_순위": first["median_panel_rank"], "상위3_교집합_분자수": sum(bool(row["median_panel_rank"]) for row in fixed),
                  "첫_측정": "사람 GlyT1·GlyT2 글리신 흡수 IC₅₀, 같은 조건", "임상_후보효과_실측": False,
                  "질환": "적혈구생성 프로토포르피린증(EPP), FECH 결핍, 적혈구계 유리 PPIX 축적",
                  "GlyT1": "glycine transporter 1, SLC6A9; 적혈구 전구세포로 헴 합성의 출발 물질인 글리신 수송",
                  "FECH": "ferrochelatase; PPIX에 철을 넣어 헴 생성; 대안 표적 2HRE E343K",
                  "기준약": "비토퍼틴(bitopertin), 글리신 흡수 억제. [1] 환자 유래 적혈모세포 PPIX 감소. [2] AURORA 무작위시험 위약 대비 전혈 유리 PPIX 감소.",
                  "대안": "[3] 환자 적혈모세포의 FECH 스플라이싱 교정. 저분자 효소활성 회복 미검증."},
        "2_모델": {"단위": "pIC₅₀=−log₁₀(IC₅₀/mol L⁻¹), MAE=평균절대오차",
                  "분할": "중복 없는 Murcko 골격(고리와 연결부); 학습/검증/시험",
                  "성능": selected_rows(PERF, ["model", "train_n", "validation_n", "test_n", "validation_mae",
                                             "test_mae", "document_pooled_mae", "selected_for_ranking"]),
                  "짝지은_골격_재표집": selected_rows(scope+"model_comparison/paired_mae.csv",
                                             ["n","scaffolds","delta_mae","ci_low","ci_high"],
                                             split="validation", model="Chemprop", reference="RandomForest"),
                  "재표집_방향": "Chemprop−RF, 95% 구간, 동일 분할의 고정된 모델", "모델": "Morgan 지문 RF, Chemprop D-MPNN",
                  "시험_문헌_중복": selected_rows(scope+"model_results/split_context.csv",
                                           ["documents","documents_also_in_train"], split="test"),
                  "자원": "RF·Chemprop 전수 예측 완료. 전수 CPU 시간만 추정. 12개 계산 항목. 기본 GNINA 3건 메모리 부족, 단일 CNN 사용.",
                  **sidelined_models(fixed)},
        "3_선별": {"ChEMBL_버전":37, "전체_ID":count("all_release_ids"), "구조식_없음":inventory["ids_without_canonical_smiles"],
                 "선별_판단근거": screening_rationale(),
                 "표준화_등_실패":count("with_canonical_smiles") - count("both_models_scored"),
                 "두_모델로_예측한_ID":count("both_models_scored"), "공통기준":"RF pIC₅₀ ≥6.5, 비토퍼틴과 다른 골격·Tanimoto ≤0.45, 최근접 학습 유사도 ≥0.30",
                 "고유골격_최근접유사도_적용_전후":[int(steps[name]["scaffold_groups"]) for name in ("bitopertin_dissimilarity","nearest_train_support")],
                 "물성_Lipinski_통과_모분자":count("ro5_pass"),
                 "활성우선_골격당_최대_3개_후":count("ro5_cap3"), "고정_기준":"hERG 차단, Ames 변이원성, DILI 간손상, CYP3A4 억제 각각 <0.5; 수용해도 logS ≥−5",
                 "활성우선_후향회수": [row for row in selected_rows(scope+"retrospective_enrichment/metrics_operational.csv",
                                        ["method","n_active","n_background","selected","active_hits","eligible_active"],
                                        panel="random",cohort="all",budget="top_1pct")
                                  if row["method"] in ("rf_score","scaffold_rf")],
                 "ADMET_기준별": selected_rows(scope+"selection_audit/admet_scenario_counts.csv",
                                        ["scenario","admet_pass","after_scaffold_cap","scaffolds_retained"])},
        "4_구조_다양성": {"원래_단일_출발점":"CHEMBL1314552, REINVENT4 Mol2Mol 2,048회",
                      "원래_생성": selected_rows(scope+"generative/novelty_by_stage.csv",
                                                ["parents","scaffolds","scaffolds_absent_from_release"], stage="qualified"),
                      "외부": ["DrugBank 승인약","COCONUT","Enamine","ZINC20"],
                      "외부_합집합": selected_rows(scope+"external_libraries/added_coverage.csv",["unique_scaffolds","new_scaffolds_vs_chembl_and_reinvent"],stage="qualified",cohort="external_union"),
                      "그림4":"각 외부 표본의 통과/추가 골격과 선별 전 모분자 1,000개당 기대 골격",
                      "표2_열":seed_table()["headers"], "표2_행":seeds, "표2_마지막열_비교집단":"ChEMBL 37 및 원래 2,048회에서 나온 전체 생성물"},
        "5_6_후보": {"고정_ADMET_3종": fixed, "활성우선_3종": rank_ids,
                   "전수_활성선별과_최종정렬": selected_rows(RANK_COMPARISON+"comparison.csv",
                        ["activity_gate","rank_model","admet_rule","before_admet","admet_pass",
                         "after_scaffold_cap","priority_rank","top1"]),
                   "정렬별_실제_공통분자": population["retained_overlap_by_ranker"],
                   "표적_실측_확인범위": {k:v["reported_human_GlyT1_uptake_IC50_nM"] for k,v in paired["candidates"].items()},
                   "동일실험_타분자쌍": paired["same_assay_test"]["overall"],
                   "활성우선_DILI_범위":[round(min(dili),3),round(max(dili),3)], "활성우선_공통부분":"이미다졸-설포닐과 피페리딘",
                   "고정_2위와3위_공통":"2,3-디히드로벤조푸란 고리",
                   "후보_최대_예측활성차이":round(max(activity)-min(activity),3), "RF_시험_MAE":round(float(rf["test_mae"]),3), "학습_유사도_하한":0.30,
                   "중앙값_기준":"동일 24,962개 모분자의 항목별 중앙값으로 다섯 절단값을 대체",
                   "조건부_순위": selected_rows(scope+"selection_audit/priority_sensitivity.csv",
                                        ["admet_rule","min_nearest_train_similarity","ranking_model","retained_parents","priority_rank","priority_status"]),
                   "문헌보류_방향검증": selected_rows(scope+"glyt2_selectivity/pair_document_evaluation.csv",
                                       ["pairs","direction_agrees","glyt2_favored_n","glyt2_favored_correct"],
                                       model="rf",document_id="all"),
                   "선택성":"Δ=pIC₅₀(GlyT1)−pIC₅₀(GlyT2); 양수이면 GlyT1 우세. RF, 단일작업·다중작업 Chemprop 순서.",
                   "모형3종_양수":selectivity["all_three_deltas_positive"], "전체":selectivity["qualified"],
                   "모델간_순위상관_범위":[0.05,0.68], "문헌_대조":selectivity["pair_checks"]["all"],
                   "두_개발집단_모두와_독립인_쌍":selectivity["pair_checks"]["outside_both_development_sets"]["pairs"]},
        "7_도킹": {"GNINA_판정":"자세 RMSD ≤2 Å; 대조군 AUROC ≥0.75",
                  "9J8D":{"RMSD":round(early["redocking_top_pose_rmsd_A"],3),"AUROC":round(early["control_auc"],3),"대조군":6,"도킹한_탐색분자":5},
                  "8WFJ_F1_대조검증":{"RMSD":round(late["archived_structural_top_rmsd_A"],3),"AUROC":late["auc"],"대조군":late["control_docked"],"맞힌_대응쌍":"1/2","해당단계_후보도킹":late["candidate_docked"]},
                  "별도_8WFJ_탐색": exploratory_docking(fixed, original),
                  **completed_finalist_docking(fixed),
                  **docking_rationale(),
                  "엔진_비교": engine_comparison(),
                  "도킹점수_최종순위_사용":False, "첫_실험_ID":first["molecule_id"]}}


def additional_sections():
    """Collect the later validation experiments for a fresh edition when the boundary audit is available."""
    exp = ROOT / "experiment"
    boundary = exp / "independent_glyt1_boundary/summary.json"
    if not boundary.is_file():
        return {}

    def fields(path, *names):
        data = json.loads(read(exp / path))
        return {key: data[key] for key in names}

    checks = {
        "새_독립_검증": json.loads(read(boundary)),
        "자료의_독립성": json.loads(read(boundary.with_name("protocol.json")))["design"],
        "비토퍼틴_전수순위": fields("positive_control_bitopertin/summary.json", "models", "training_support"),
        "후향_거리별_회수": fields("recovery_by_distance/summary.json", "headline", "bands", "reading"),
        "예측구간": fields("conformal_uncertainty/current_candidate_intervals.json", "nominal_coverage",
                        "molecules", "intervals", "intervals_spanning_activity_threshold"),
        "비토퍼틴_ADMET": selected_rows("experiment/adr_profile/bitopertin_gate_check.csv", ["endpoint", "bitopertin", "passed"]),
        "특징_기여": fields("substructure_attribution/summary.json", "empty_fingerprint_prediction", "headline"),
    }
    new_patent = boundary.parent / "supplement/summary.json"
    if new_patent.is_file():
        checks["별도_신규특허_검증"] = json.loads(read(new_patent))
        checks["특허_연구계열"] = ("US9045445B2는 Cioffi 등의 연구 프로그램을 일부 공유한다. 같은 연구진의 논문 두 편에서 "
                              "온 24개와 31개가 원 개발 자료에 포함됐다. 문서·모분자는 중복 제거했으나 "
                              "독립 기관이나 독립 화학 계열로 검증한 결과라고 해석할 수 없다.")
    solubility = exp / "solubility_evidence/summary.json"
    if solubility.is_file():
        checks["공개_용해도_실측_대조"] = fields("solubility_evidence/summary.json", "queried_parents",
                    "aqsoldb_rows", "aqsoldb_matching_rows", "chembl_reviewed_activities", "chembl_reviewed_solubility_records")
        checks["용해도_조회대상"] = "고정 ADMET 최종 3개와 ESOL만 미달한 기존 특허 GlyT1 활성 5개"
    for model, null_file, curve_file in (
        ("RF", "y_randomization/summary.json", "learning_curve/summary.json"),
        ("Chemprop", "chemprop_replication/y_randomization_summary.json", "chemprop_replication/learning_curve_summary.json"),
    ):
        metrics = fields(null_file, "permutations", "per_metric")
        checks[model] = {"치환횟수": metrics["permutations"],
                         "라벨치환_p": {key: val["p_value"] for key, val in metrics["per_metric"].items()},
                         "학습분자수에_따른_시험오차": fields(curve_file, "slope")["slope"]["molecules"]}
    heme = fields("heme_pathway/summary.json", "per_set")["per_set"]
    fech = fields("fech_offtarget/summary.json", "sets")["sets"]
    disease = {
        "BBB_모델": fields("brain_exposure/summary.json", "bitopertin", "finalists", "panel_distribution"),
        "이상반응_모델": fields("adr_profile/summary.json", "disease_relevant"),
        "ChEMBL_헴_효소7종": {key: val["grades"] for key, val in heme.items()},
        "ChEMBL_PubChem_FECH": {key: val["grades"] for key, val in fech.items()},
    }
    design = {}
    lead = exp / "lead_optimization/summary.json"
    if lead.is_file():
        plan = json.loads(read(lead))
        columns = ["seed_id", "seed_name", "tpsa_A2", "scscore", "rascore", "BBB_Martins", "DILI",
                   "pass_fixed_admet5", "pass_bbb"]
        seeds = (selected_rows("experiment/lead_optimization/seeds.csv", columns)
                 + selected_rows("experiment/lead_optimization/seeds_track3.csv", columns))
        representatives = selected_rows(
            "experiment/lead_optimization/pareto_front.csv",
            ["molecule_id", "track", "seed_id", "pareto_source", "tpsa_A2", "scscore", "BBB_Martins",
             "DILI", "rf_glyt1_pic50", "rf_delta_glyt1_glyt2", "pass_step5", "pass_step6"],
            selected_for_docking="True")
        pocket = {track: {key: value for key, value in body.items() if key != "molecules"}
                  for track, body in plan["docking_8wfj"]["by_track"].items()}
        design = {"Track": plan["tracks"], "사전확정_임계값": plan["thresholds_frozen_no_posthoc_relaxation"],
                  "사후_임계값_완화": "없음", "단계별_생존": plan["funnel"],
                  "Track2_seed별": plan["track2_by_seed"], "Track3_seed별": plan["track3_by_seed"],
                  "seed_5종": seeds, "도킹한_대표": representatives, "8WFJ_포켓기하": pocket,
                  "Pareto_대표의_성격": "5단계 통과자가 0개여서 마지막으로 생존자가 있던 단계까지 되짚어 고른 대표. 기준 통과자가 아니므로 후보가 아니다.",
                  "적용_범위": "로컬 CPU 자원 제약으로 사전학습 Mol2Mol 샘플링에 한정. 다목적 RL(BBB·DILI·SCScore 동시 보상)은 후속 과제."}
    return {"8_검증": checks, "9_질환별_점검": disease, "10_목적지향설계": design}


def make_request(feedback):
    bundle = evidence_for_writing()
    layout = exhibits()
    supplements = additional_sections()
    references = list(REFERENCES)
    if supplements:
        bundle.update(supplements)
        checks = supplements["8_검증"]
        boundary_rows = []
        boundary_sources = []
        for label, key, path in (
            ("보관 실측", "새_독립_검증", "experiment/independent_glyt1_boundary/summary.json"),
            ("Albany 특허", "별도_신규특허_검증", "experiment/independent_glyt1_boundary/supplement/summary.json"),
        ):
            if key not in checks:
                continue
            boundary_sources.append(path)
            for cell in checks[key]["intervals"]:
                # Every band with parents, so no row is all dashes and the band the prose cites is visible.
                if cell["band"] != "all" and cell["parents"]:
                    errors = ["—" if cell[name] is None else f"{cell[name]:.2f}" for name in ("RF_MAE", "Chemprop_MAE")]
                    boundary_rows.append([label, cell["band"], str(cell["parents"]), *errors])
        layout.extend([
            [{"figure": {"path": "experiment/recovery_by_distance/recovery_by_distance.png", "max_height_mm": 94,
                         "source": ["experiment/recovery_by_distance/recovery_by_distance.csv",
                                    "experiment/independent_glyt1_boundary/summary.json"]}},
             {"figure": {"path": "experiment/chemprop_replication/chemprop_replication.png",
                         "width_mm": 174,
                         "source": ["experiment/chemprop_replication/null_comparison.csv",
                                    "experiment/chemprop_replication/curve_summary.csv",
                                    "experiment/chemprop_replication/posthoc_baselines.json"]}},
             {"table": {"headers": ["실측 자료", "학습 유사도", "모분자 수", "RF MAE", "Chemprop MAE"],
                        "rows": boundary_rows, "source": boundary_sources}}],
            [{"figure": {"path": "experiment/brain_exposure/brain_exposure.png", "max_height_mm": 88,
                         "source": ["experiment/brain_exposure/summary.json",
                                    "experiment/adr_profile/summary.json"]}}],
        ])
        if bundle.get("10_목적지향설계"):
            layout.append([{"figure": {"path": "experiment/lead_optimization/lead_optimization.png",
                                       "width_mm": 174,
                                       "source": ["experiment/lead_optimization/funnel_ab.csv",
                                                  "experiment/lead_optimization/pareto_front.csv",
                                                  "experiment/lead_optimization/docking_8wfj_check.csv"]}}])
        references.extend([
            "[3] Lipinski CA, Lombardo F, Dominy BW, Feeney PJ. Adv Drug Deliv Rev 23:3-25 (1997). doi:10.1016/S0169-409X(96)00423-1",
            "[4] Veber DF, Johnson SR, Cheng H-Y, Smith BR, Ward KW, Kopple KD. J Med Chem 45(12):2615-2623 (2002). doi:10.1021/jm020017n",
            "[5] Martin YC, Kofron JL, Traphagen LM. J Med Chem 45(19):4350-4358 (2002). PMID 12213076",
            "[6] Bemis GW, Murcko MA. J Med Chem 39(15):2887-2893 (1996). PMID 8709122",
            "[7] Delaney JS. J Chem Inf Comput Sci 44(3):1000-1005 (2004). doi:10.1021/ci034243x",
            "[8] Sahigara F, Ballabio D, Todeschini R, Consonni V. J Cheminform 5:27 (2013). doi:10.1186/1758-2946-5-27",
            "[9] Swanson K 외. Bioinformatics 40(7):btae416 (2024). doi:10.1093/bioinformatics/btae416",
        ])
    else:
        references.append(LEGACY_ALTERNATIVE_TARGET)
    instructions = """독자에게 제출할 최종 연구 결과를 JSON으로 출력하라. 작성·교정·도표배치에 대한 해설을 넣지 않는다.
형식 {"title":"제목","sections":[{"heading":"1. 절 제목","paragraphs":["본문 문단"],"captions":["표 1. 캡션"]}, ...]}.
7개 절, 각 절 본문은 2~3개의 짧은 문단, 각각 1~3문장. 한국어 연구 보고서 문체. 제목에 ChEMBL과 GlyT1을 쓴다.
1절 첫 문장의 맨 앞에 CHEMBL4575765를 놓고 이 분자를 첫 실험에 택한 결론을 쓴다. 첫 문단의 두 번째 문장에는 고정 기준 2위·중앙값 기준 1위·상위 3개 교집합 1종을 자연스럽게 풀이한다. 같은 절에서 EPP와 FECH를 정의하고 표적 선택을 [1], [2], [3] 및 표 1에 연결한다.
2절은 근소한 오차 차이·문헌별 기준선과 계산 자원 선택, 3절은 전수 ID의 정확한 분모와 두 모델 점수 ID, 필터 조건·두 경로의 남은 수를 설명한다.
4절은 원래 단일 시드의 217/231, 외부 102/202, 새 네 출발점에서 나온 중복 제거 99개 중 81개·42개의 서로 다른 비교군과 구조 다양성의 의미를 다룬다. 외부 네 출처를 밝힌다.
5절은 고정 기준 세 후보의 구조·측정 항목과 활성 차이 0.023 대 시험 오차 0.981을 비교한다. 그림 6에서 처음 활성 선별에 쓴 모델과 최종 정렬 모델이 첫 후보의 순위에 미치는 영향을 구별한다. 6절은 CHEMBL4575765의 RF/단일·다중 Chemprop Δ와 최근접 유사도, GlyT2 우세 적중 2/5를 해석한다. 7절에서는 도킹 대조 결과, 같은 실험의 기존 분자쌍과 두 후보의 미확인 실측 여부를 연결해 후속 측정을 제안한다.
초보 학부생이 읽을 수 있게 용어를 짧게 풀어 쓴다. 파일·열·스킬 이름, 메타 설명, 독자에게 하는 명령은 본문에서 배제한다. 앞서 설명한 결과의 반복을 줄인다. 한 문장 캡션은 [표 1], [그림 1, 그림 2], [그림 3], [그림 4, 표 2], [그림 5, 그림 6], [그림 7], [표 3] 순서이며 각 도표를 해당 절 본문에서도 인용한다."""
    instructions += ("\n도킹 표 3의 8WFJ 후보 0개는 F-1 대조검증 단계의 수이다. 별도 8WFJ 탐색 자료가 있으면 "
                     "기존 완료, 추가 목표, 요청 시점에 출력을 검증한 수를 구분하고 고정 ADMET 최종 후보의 패널 포함 여부를 함께 쓴다. "
                     "후보 ID 대조에서 점수가 비어 있으면 해당 분자의 점수나 결합을 추정하지 않는다.")
    if "고정_ADMET_최종후보_별도_직접도킹" in bundle["7_도킹"]:
        instructions += (" 고정 ADMET 최종 세 후보는 탐색 패널과 별개로 직접 도킹했다. 별도 검증된 "
                         "후보별 대표 자세 점수를 사용하고, 활성 실측 및 최종 후보 선발 순위와 구분한다.")
    instructions += (" 3절에서 실제 선별 하한과 사후 5백분위를 구별하고 물성 제한 이유를 관련 원저의 저자·연도로 뒷받침한다. "
                     "7절에서 후속 도킹 선정 근거가 있으면 각 독립 표본을 추가한 이유를 간결하게 쓴다.")
    if feedback:
        instructions += "\n추가 집필 요청:\n" + read(feedback)
    if supplements:
        instructions = ("이 요청에서는 전체 보고서 제목과 10개 절의 제목만 기획한다. 이어지는 절별 요청에서 "
                        "같은 사전 확정 자료로 본문과 캡션을 직접 집필한다. 절은 질환·표적, 모델, 전수 선별, 구조 탐색, "
                        "최종 후보, 선택성, 도킹, 독립 실측을 포함한 검증, EPP의 비의도적 효과, "
                        "말초 표적을 겨냥한 목적 지향 구조 설계 순서다. "
                        "반환 형식은 {\"title\":\"...\",\"sections\":[{\"heading\":\"1. ...\"}, ...]}이다. "
                        "정확히 10개 항목을 반환한다. 각 항목에는 heading 키 하나만 넣는다.")
        if feedback:
            instructions += "\n추가 집필 요청:\n" + read(feedback)
    return {"model": MODEL, "temperature": 0, "messages": [
        {"role": "system", "content": read(SKILL / "SKILL.md")},
        {"role": "user", "content": "절별 실험값 (원자료 집계):\n" + json.dumps(bundle, ensure_ascii=False).replace("순위 " + "상관", "순위상관")
         + "\n집필 요청:\n" + instructions
         + "\n쪽 순서대로 삽입할 표·그림과 참고문헌:\n"
         + json.dumps([layout, references, {"reading_layout": True, "print_identifiers": True}], ensure_ascii=False)}]}


def content_object(raw):
    # Solar가 추론만 하고 본문을 비워 보내는 일이 있다(finish_reason=stop, content=None).
    # 그대로 두면 .strip()이 AttributeError로 터져 재시도 루프를 빠져나가고 실행 전체가 멈춘다.
    # 재시도 가능한 오류로 바꿔 같은 절을 다시 집필하게 한다.
    if not raw or not str(raw).strip():
        raise ValueError("응답 본문이 비어 있습니다(추론만 반환). 같은 요청으로 다시 집필하세요.")
    raw = raw.strip()
    if raw.startswith("```"):
        raw = re.sub(r"^```(?:json)?\s*|\s*```$", "", raw, flags=re.IGNORECASE)
    return json.loads(raw)


def correction_request(base, feedback):
    if not feedback or not base:
        raise ValueError("부분 교정에는 --base와 --feedback가 필요합니다.")
    earlier, previous, layout, refs, options = unpack_response(base)
    display = [layout, refs, options]
    slots = json.loads(read(feedback))
    prompt = ("실험값과 독자 검토를 반영한 아래 원고를 자연스러운 한국어로 최종 교정하세요. 완결된 문장은 의미를 유지하고 꼭 필요한 표현만 다듬으세요. "
              "키를 유지한 JSON 하나를 반환합니다. ':paragraphs' 키의 값은 완성된 한국어 문단 문자열들의 배열입니다. 그 밖의 값은 문자열 하나입니다. "
              "편집 과정이나 지시사항을 본문에 언급하지 마세요. 제목과 캡션은 짧게, 본문은 한 문단당 1~3문장. "
              "공통 단계와 두 선발 갈래를 구별하고, 개별 후보의 갈래와 순위를 정확히 유지하세요. 캡션 뒤 원자료 경로와 참고문헌은 조판기가 삽입합니다. "
              "기존에 검증한 다른 문단은 별도로 유지합니다.\n" + json.dumps(slots, ensure_ascii=False))
    req = {"model": MODEL, "temperature": 0, "messages": [
        {"role": "system", "content": read(SKILL / "SKILL.md")}, {"role": "user", "content": prompt}]}
    return req, {"previous_manuscript": previous, "exhibits_and_refs": display,
                 "base_model": earlier["model"], "base_request_sha256": earlier["request_sha256"],
                 "corrected_slots": list(slots)}


def generate(folder, feedback, base=None, provider="aimy", key_env=None, reasoning_effort=REASONING_EFFORT):
    folder.mkdir(parents=True, exist_ok=True)
    if ((folder / "solar-request.json").exists() and not rate_limited(folder)) or (folder / "solar-response.json").exists():
        raise ValueError("새 집필에는 새 기록 폴더를 지정하세요. 저장한 응답은 render로 조판할 수 있습니다.")
    official = provider == "upstage"
    key = get_key(key_env or ("UPSTAGE_API_KEY" if official else "AIMY_API_KEY"))
    endpoint = "https://api.upstage.ai/v1/chat/completions" if official else ENDPOINT
    service = "Upstage" if official else "AIMy"
    req, assembly = correction_request(base, feedback) if base else (make_request(feedback), None)
    if official:
        req["model"] = UPSTAGE_MODEL
    call_solar(folder, req, key, endpoint, service, assembly, reasoning_effort=reasoning_effort)


RATE_LIMIT_WAITS = (10, 20, 40, 80, 160)
RATE_LIMIT_RECEIPT = "solar-rate-limit.json"


def rate_limited(folder):
    """저장한 요청이 응답 없이 429 영수증만 남긴 상태인지 본다."""
    request, receipt = folder / "solar-request.json", folder / RATE_LIMIT_RECEIPT
    return (request.is_file() and receipt.is_file() and not (folder / "solar-response.json").exists()
            and json.loads(read(receipt))["request_sha256"] == file_sha(request))


def call_solar(folder, req, key, endpoint, service, assembly=None, reasoning_effort=REASONING_EFFORT):
    folder.mkdir(exist_ok=True, parents=True)
    req.pop("max_tokens", None)
    if reasoning_effort == "off":
        req.pop("reasoning_effort", None)
    elif reasoning_effort is not None:
        req["reasoning_effort"] = reasoning_effort
    save(folder / "solar-request.json", req)
    # reasoning_effort=max에서 교정 지시가 쌓인 무거운 절(3절)은 300초를 실제로 넘긴다.
    # 읽기 제한을 늘리고, 끊긴 연결은 같은 요청으로 다시 보낸다. 재시도해도 안 되면 그대로 올린다.
    network_attempt, limited = 1, []
    while True:
        try:
            result = requests.post(endpoint, json=req, headers={"Authorization": "Bearer " + key},
                                   timeout=(20, 900), allow_redirects=False)
        except (requests.exceptions.Timeout, requests.exceptions.ConnectionError) as exc:
            if network_attempt == 3:
                raise
            print(service, "연결 실패, 재시도", network_attempt, "/2:", type(exc).__name__, flush=True)
            time.sleep(10 * network_attempt)
            network_attempt += 1
            continue
        if result.status_code != 429:
            break
        # 요청 한도(429)는 잠시 뒤 풀린다. 10초부터 두 배씩(Retry-After가 더 길면 그 값, 최대 300초) 다섯 번 기다린다.
        wait = None
        if len(limited) < len(RATE_LIMIT_WAITS):
            after = str(result.headers.get("Retry-After", ""))
            wait = min(300, max(RATE_LIMIT_WAITS[len(limited)], int(after) if after.isdigit() else 0))
        limited.append({"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "wait_seconds": wait})
        save(folder / RATE_LIMIT_RECEIPT, {"request_sha256": file_sha(folder / "solar-request.json"),
                                           "status": 429, "attempts": limited})
        if wait is None:
            break
        print(service, f"요청 한도(429), {wait}초 뒤 재시도", len(limited), "/", len(RATE_LIMIT_WAITS), flush=True)
        time.sleep(wait)
    if result.status_code != 200:
        raise RuntimeError(f"{service} Solar HTTP {result.status_code}")
    response = result.json()
    model = response.get("model", "")
    if not re.fullmatch(r"(?:upstage/)?solar-pro-?4(?:-\d{6})?", model):
        raise ValueError(f"응답 모델이 Solar Pro 4와 일치하지 않습니다: {model}")
    choice = response["choices"][0]
    receipt = {k: response[k] for k in ("id", "created", "model", "usage") if k in response}
    receipt["provider"] = service
    receipt["request_parameters"] = {
        "model": req["model"],
        "provider": service,
        "reasoning_effort": req.get("reasoning_effort"),
        "max_tokens": req.get("max_tokens"),
        **({"temperature": req["temperature"]} if "temperature" in req else {}),
    }
    receipt["finish_reason"] = choice.get("finish_reason")
    receipt["content"] = choice["message"]["content"]
    receipt["request_sha256"] = hashlib.sha256((folder / "solar-request.json").read_bytes()).hexdigest()
    if assembly:
        receipt["assembly"] = assembly
    save(folder / "solar-response.json", receipt)
    print(service, "응답 모델:", model, "종료:", receipt["finish_reason"], flush=True)
    return receipt


def file_sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def frozen_section_evidence(primary_request, section):
    """Use the original request's evidence, including when a job is resumed."""
    message = primary_request["messages"][-1]["content"]
    prefix = "절별 실험값 (원자료 집계):\n"
    if not message.startswith(prefix):
        return {}
    return json.JSONDecoder().raw_decode(message[len(prefix):])[0].get(section, {})


def docking_review_context(primary_request):
    evidence = frozen_section_evidence(primary_request, "7_도킹")
    return evidence if "8WFJ_F1_대조검증" in evidence else None


def docking_review_rule(rule, evidence):
    if evidence is None:
        return rule
    # The archived review template is also a hash-checked input to earlier editions.
    paragraphs = [list(notes) for notes in rule["paragraph_notes"]]
    scope = f"8WFJ F-1 대조검증 단계에서 추가 도킹한 후보는 {evidence['8WFJ_F1_대조검증']['해당단계_후보도킹']}개."
    paragraphs[1] = [scope if note == "8WFJ에서는 추가 후보 0개" else note for note in paragraphs[1]]
    if search := evidence.get("별도_8WFJ_탐색"):
        fixed = [r for r in search["후보_ID_대조"] if r["구분"] == "고정 ADMET 최종"]
        paragraphs[1].append(
            f"별도 8WFJ 탐색은 기존 {search['기존_검증완료']}개 완료. "
            f"추가 목표 {search['추가_목표']}개 중 출력 검증 {search['추가_검증완료']}개. "
            f"전체 {search['전체_검증완료']}/{search['전체_목표']}개, {search['전체_상태']}. "
            f"고정 ADMET 최종 {len(fixed)}개 중 이 탐색 입력 패널에 포함된 후보는 "
            f"{sum(r['입력패널_포함'] for r in fixed)}개. 탐색 도킹 점수는 최종 순위에 사용하지 않았다.")
    if direct := evidence.get("고정_ADMET_최종후보_별도_직접도킹"):
        scores = ", ".join(f"{row['molecule_id']} {row['CNNaffinity']:.3f}" for row in direct["후보별_대표자세"])
        paragraphs[1].append(f"고정 ADMET 최종 후보 {direct['검증완료_분자수']}개는 별도로 8WFJ에 직접 도킹했다. "
                             f"첫 자세의 CNNaffinity는 고정 순위 순서로 {scores}. 서로 다른 실험의 분모를 합산하지 않는다. "
                             "이 도킹 계산은 이미 선발한 후보의 결합 자세 탐색이며 실측 억제 활성과 구분한다.")
    return {**rule, "paragraph_notes": paragraphs,
            "caption_notes": ["두 GlyT1 구조의 기준 자세 오차와 강약 대조군 판별력, 시점별로 더한 후보 수와 8WFJ 누계"]}


@lru_cache(maxsize=1)
def reproduction_review():
    return patched_review(read(SKILL / "references/reproduction_review.json"), True)


def patched_review(text, first_section):
    for old, new in LEGACY_TEXT:
        text = text.replace(old, new)
    data = json.loads(text)
    if first_section:
        data["1"][0]["instruction"] = FIRST_SECTION_INSTRUCTION
    return data


# 집필 요청에 담긴 분자 ID 전부. 본문의 ID는 이 집합 안에 있어야 한다.
KNOWN_MOLECULE_IDS = set()


def packed(text):
    return re.sub(r"[^0-9A-Za-z가-힣]", "", text)


def sentences(text):
    return [s for s in re.split(r"(?<=다)\.\s*", text) if s.strip()]


def echoed_orders(body, instructions=()):
    """본문 문장이 집필 지시처럼 끝나는지 본다. 연구 서술은 이런 동사로 끝나지 않는다."""
    return [s.strip()[:40] for s in sentences(body)
            if re.search(r"(?:쓴다|적는다|결산한다|남긴다|쓰지 않는다|기재하지 않는다|언급하지 않는다)$", s.strip().rstrip("."))]


def submission_gaps(number, section, validation=None):
    """제출본_점검.py가 본문에서 찾는 토큰의 누락을 집필 단계에서 되돌려 준다.

    이 검사가 없으면 절별 검토는 통과해도 제출 게이트에서 떨어진다.
    """
    if not validation or not isinstance(section, dict):
        return []
    paragraphs = section.get("paragraphs") or []
    if isinstance(paragraphs, str):
        paragraphs = [block.strip() for block in re.split(r"\n\s*\n", paragraphs) if block.strip()]
    if not all(isinstance(p, str) for p in paragraphs):
        return []
    body = "\n".join(paragraphs)
    gaps = []
    heading = section.get("heading")
    if isinstance(heading, str) and re.search(r"짧은 절 제목|절 제목$|^\s*\d+\.\s*$", heading.strip()):
        gaps.append(f"절 제목이 자리표시자 그대로다: \"{heading.strip()}\". 이 절의 내용을 가리키는 실제 제목으로 바꾼다.")
    facts = dict(SUBMISSION_FACTS.get(number, []))
    missing = [token for token in SUBMISSION_TOKENS.get(number, []) if token not in body]
    if missing:
        gaps.append("본문에 다음 표기가 빠졌다. 표기는 변형 없이 유지하되 각각 완결 문장 안에 풀어 쓴다:"
                    + bullets(facts.get(token, token) for token in missing))
    if number == 8 and paragraphs and "사후" not in paragraphs[0].split(".")[0]:
        gaps.append("8절 첫 문장에 '선언된 사후 분석이며 후보 순위도 선별 기준도 다시 계산하지 않았다'를 넣는다.")
    if number == 10 and paragraphs:
        tail = [token for token in CLOSING_TOKENS if token not in paragraphs[-1]]
        if tail:
            gaps.append("10절 마지막 문단이 통합 한계와 비임상 범위로 닫히지 않았다. "
                        "마지막 문단에 다음을 넣어 2~3문장으로 닫는다:" + bullets(tail))
    return gaps


def section_issues(number, section, figures, docking=None, validation=None, instructions=()):
    if not isinstance(section, dict):
        return ["Return one section object"]
    paragraphs = section.get("paragraphs")
    if isinstance(paragraphs, str):
        # 문단을 배열 대신 빈 줄로 나눈 한 문자열로 보내는 경우가 있다. 문장은 그대로 두고 형식만 맞춘다.
        paragraphs = [block.strip() for block in re.split(r"\n\s*\n", paragraphs) if block.strip()]
        section["paragraphs"] = paragraphs
    captions = section.get("captions")
    if not isinstance(paragraphs, list) or not paragraphs or not all(isinstance(p, str) and p.strip() for p in paragraphs):
        return ["본문 문단 배열 필요"]
    if not isinstance(captions, list) or len(captions) != len(figures):
        return ["지정 도표에 대한 캡션 수 불일치"]
    body = " ".join(paragraphs)
    if not section.get("heading", "").startswith(f"{number}."):
        return ["절 제목에 지정 번호 필요"]
    issues = [f"본문에 {fig}을(를) 번호로 인용한다." for fig in figures
              if not re.search(fig.replace(" ", r"\s*"), body)]
    if any(not isinstance(caption, str) or not caption.startswith(fig)
           for fig, caption in zip(figures, captions, strict=True)):
        issues.append("captions 배열 각 칸의 시작 번호와 순서를 그대로 지킨다: " + " → ".join(figures)
                      + ". 본문 언급 순서에 맞춰 캡션 순서를 바꾸지 않는다.")
    # 그림 3만 예외다. 단계별 수를 그 기준의 고유한 몫으로 읽지 않도록 캡션이 순서 경고를 달고 다녀야 한다.
    if number == 3 and validation and "순서" not in " ".join(c for c in captions if isinstance(c, str)):
        issues.append("그림 3 캡션은 짧은 명사구 뒤에 순서 경고 한 문장을 덧붙인다: "
                      "\"단계별 수는 이 적용 순서에서의 값이고 순서를 바꾸면 귀속이 달라진다(생존 집합은 동일).\" "
                      "이 캡션만 두 문장을 허용한다.")
    for phrase in ("열 이름", "지시사항", "밝힌다", "써야", "원고에", "문장에는", "쓰지 않는다",
                   "기재하지 않는다", "언급하지 않는다", "이 문단은", "1.0위",
                   "document_macro", "CYP3A4_Veith", "Solubility_AqSolDB", "두려운", "2,3329", "시나리오="):
        if phrase in body:
            issues.append("문서 작성 지시·내부 필드명·부정확한 숫자 표기를 논문 본문에서 제거")
    # 절별 상한은 SKILL.md의 분량 예산표를 따른다. 값은 17쪽 제출본의 절별 실측 글자 수에
    # 약 15%의 여유를 둔 것이다. 상한을 실측보다 낮게 잡으면 스킬이 요구하는 필수 결산 항목이
    # 들어간 절이 그대로 반려되고, 재생성이 끝나지 않는다.
    limit = {1: 1100, 2: 2400, 3: 2100, 4: 1600, 5: 1800, 6: 900,
             7: 1400, 8: 3600, 9: 2900, 10: 2200}.get(number, 1100) if validation else (
             660 if number == 5 else 1400 if number == 2 else 980 if number in (3, 4, 7) else 850)
    if validation and number in SECTION_CHARS:
        low, high = SECTION_CHARS[number]
        high = HI_OVERRIDE.get(number, high)
        if len(body) > high:
            issues.append(f"본문이 {len(body)}자로 길다. 중복 설명을 덜어 {high}자 이내로 줄인다.")
        elif len(body) < low:
            issues.append(f"본문이 {len(body)}자로 짧다. 필수 설명·한계·근거를 줄이지 말고 {low}~{high}자로 쓴다. "
                          "수치만 나열하지 말고 각 수치가 무엇의 값인지와 그 해석 한 문장을 덧붙인다.")
        if len(paragraphs) < SECTION_PARAGRAPHS[number]:
            issues.append(f"본문 문단이 {len(paragraphs)}개다. 주제별로 나누어 {SECTION_PARAGRAPHS[number]}개 이상으로 쓴다.")
    elif len(body) > limit:
        issues.append(f"본문이 너무 깁니다. 중복되는 정의·후보·숫자를 제거하고 {limit}자 이내로 줄이세요.")
    # "표적은 적혈구"는 표적 단백질을 질환명으로 바꿔 쓴 오류("표적은 적혈구생성 프로토포르피린증")를
    # 잡으려던 것이다. 부분문자열로 두면 "이 표적은 적혈구 전구세포에 글리신을 공급하며"처럼 맞는 문장까지
    # 걸리므로 질환명 쪽으로 좁힌다. 적중한 문구를 오류 메시지에 적어야 모델이 어디를 고칠지 안다.
    conflated = [phrase for phrase in ("세 근거를 함께 인용", "표적은 적혈구생성", "문헌에 없는 골격",
                                       "중앙값 기준에서만 CYP3A4와 용해도를 제외", "각 후보의 특징과 독성 예측",
                                       "고정 ADMET 세 후보의 전체 모분자 분포", "판별력이 있음을 보였다")
                 if phrase in body]
    if conflated:
        issues.append("대상 질환/표적 단백질, ChEMBL 대조 범위, 탈락 주체와 자료의 집단을 관찰값 그대로 구별하세요. "
                      "다음 표현을 고쳐 쓰세요: " + " / ".join(f"\"{phrase}\"" for phrase in conflated))
    if number == 6 and any(t in body for t in ("신뢰 구간을 크게 벗어나", "신뢰 구간 내", "신뢰구간 내", "안전성 확보")):
        issues.append("0.315는 구조 유사도값이다. 이 후보의 예측 신뢰구간은 계산하지 않았다.")
    # 어간으로 받는다. "서로 다른"만 받으면 이 검사의 교정 문구("서로 다르고")를 그대로 써도 통과하지 못한다.
    if number == 5 and "서로 다르" not in body and "다른 골격" not in body:
        issues.append("활성 우선 세 후보는 전체 골격이 서로 다르고 두 부분구조만 공유한다.")
    if number == 1 and ("GlyT2" not in paragraphs[0] or "FECH" in paragraphs[0]):
        issues.append("첫 문단은 CHEMBL4575765의 두 순위, EPP·GlyT1의 짧은 풀이, GlyT1·GlyT2의 후속 실험을 다룬다. FECH 대안 구조는 마지막 문단에서 별도로 기술.")
    if number == 1 and (not all(c in body for c in (("[1]", "[2]") if validation else ("[1]", "[2]", "[3]"))) or
                          re.search(r"측정되었다|측정됐다|실측했다|실측하였다|같은 조건으로 측정했다", body)):
        issues.append("후보 실측은 아직 미수행: 미래형으로 명확하게. 비토퍼틴 세포·임상과 대안 각각 [1], [2], [3] 인용")
    if re.search(r"(그림|표)\s*(\d+)[^.()]{0,32}\(\1\s*\2\)",body):
        issues.append("한 문장 안에서 같은 도표 번호는 한 번만 인용한다.")
    if number == 2 and re.search(r"(?:Murcko|분자) 골격\s*305개|가까운 2,048|차이의 중앙값", body):
        issues.append("305개 분자, 골격으로 분할. +0.005는 관측된 검증 MAE 차이")
    if number == 3 and (not all(n in body for n in ("16,697","1,571","996")) or "다양성을 확보" in body):
        issues.append("분자 수: 활성 우선 16,697개, 고정 1,571개 통과와 골격 상한 후 996개. 유사도 기준으로 다양성 감소")
    if number == 4 and not all(lib in body for lib in ("DrugBank","COCONUT","Enamine","ZINC20")):
        issues.append("본문에 네 출처 이름을 한 번 적음")
    if number == 7 and re.search(r"표 3은 이 이유로|표 3을 순위에",body):
        issues.append("최종 순위에서 제외한 값은 두 구조에서의 도킹 점수")
    if number == 7 and docking:
        if not re.search(r"F\s*[-‑–]?\s*1", body, re.I):
            issues.append("8WFJ의 후보 0개는 F-1 대조검증 단계의 수임을 본문에 밝힌다.")
        if search := docking.get("별도_8WFJ_탐색"):
            counts = [search["기존_검증완료"]]
            if search["추가_목표"]:
                counts.extend((search["추가_목표"], search["전체_목표"]))
                done, target = search["전체_검증완료"], search["전체_목표"]
                if "후속_도킹_선정근거" not in docking and not re.search(rf"(?<!\d){done}\s*/\s*{target}(?!\d)|(?<!\d){target}개\s*(?:가운데|중)\s*{done}개", body):
                    issues.append(f"전체 탐색의 실제 출력 검증 상태를 {done}/{target}개로 쓴다. 추가 목표와 완료 수를 구분한다.")
            if not all(re.search(r"(?<!\d)" + str(n) + r"(?!\d)", body) for n in counts) or "고정" not in body:
                issues.append("별도 탐색의 기존 완료 수·추가 목표·전체 목표와 현재 상태, 고정 ADMET 최종 후보의 포함 여부를 명시한다.")
    if number == 1 and ("CHEMBL4575765" not in paragraphs[0].split(". ", 1)[0] or not section.get("title")
                        or not all(x in paragraphs[0] for x in ("2위","1위"))):
        issues.append("첫 문단의 **첫 문장** 안에 CHEMBL4575765가 있어야 한다. 질환 설명을 첫 문장에 두지 말고 "
                      "\"EPP에서 사람 GlyT1을 억제할 첫 실험 후보로 CHEMBL4575765를 제시한다\" 형태로 시작한 뒤, "
                      "질환·표적 풀이는 둘째 문장부터 쓴다. 두 기준의 2위·1위도 첫 문단에 넣고 title 키에 제목을 둔다.")
    # 첫 문단은 가장 많이 읽히는 자리다. 질환·기전·표적을 두 번 풀면 독자가 같은 줄을 다시 읽는다.
    if number == 1:
        lead = re.sub(r"\s+", "", paragraphs[0])
        repeated = next((lead[i:i + 16] for i in range(len(lead) - 15) if lead.count(lead[i:i + 16]) > 1), None)
        if repeated:
            issues.append(f"첫 문단이 같은 구절을 두 번 쓴다: \"{repeated}\". 후보를 제시한 문장을 "
                          "다시 풀어 쓰지 말고, 질환·기전·표적은 첫 문단에서 각각 한 번만 설명한다.")
    if number == 1 and re.search(r"표\s*1", paragraphs[0]):
        issues.append("표 1에는 두 단백질 구조만 있다. 첫 후보 순위를 다룬 첫 문단의 표 1 인용을 빼고 두 단백질을 비교하는 문단에서 인용한다.")
    if number == 1 and not re.search("후보|예측|선별|가상|탐색", section.get("title") or ""):
        issues.append("전체 제목은 GlyT1 억제 후보를 탐색했다는 뜻이어야 한다. 실제 억제 효과를 확인했다는 인상을 피한다.")
    if any(phrase in body for phrase in ("두 순위를 정수로", "우연에 기대지", "문서에 남아", "판별력이 있음을 보였다",
                                          "두 단계에서 약 97%", "세 최종 후보는 이미다졸", "선택이 우연", "실험에서 같은 조건으로 측정되었다")):
        issues.append("노트에 없는 해석이나 집필 표현을 빼고 예측과 제안을 구별하세요.")
    unknown = sorted(set(re.findall(r"CHEMBL\d+", body)) - KNOWN_MOLECULE_IDS)
    if KNOWN_MOLECULE_IDS and unknown:
        issues.append("근거 자료에 없는 분자 ID를 본문에서 바로잡는다: " + " ".join(unknown)
                      + ". 숫자를 줄이거나 바꾸지 말고 실험값에 적힌 ID를 그대로 옮긴다.")
    if validation:
        required = {2: ("1.021", "0.826", "2.33", "2.70", "3.42", "16,886", "6,338", "0.907", "0.932", "1.00", "Vina", "259"),
                    3: ("996", "749", "97.4", "6.798"),
                    5: ("카복사마이드", "고리계", "TPSA", "SCScore", "459", "589"),
                    7: ("67", "512", "579", "589", "629"),
                    8: ("0.746", "0.730", "0.776", "84.6", "90.2", "카보닐", "0.078", "0.963"),
                    9: ("CHEMBL5005384", "0.048", "적혈구 PPIX"),
                    10: ("876", "378", "15/17", "17/17", "0.443", "0.709", "4.27")}.get(number, ())
        absent = [token for token in required if token not in body.replace(" ", "")
                  and token not in body]
        if absent:
            issues.append(f"{number}절의 필수 항목을 본문에 적는다: " + " ".join(absent))
        # 같은 사실을 두 절에서 설명하면 분량만 늘어난다. 자리를 하나로 고정한다.
        once = {8: ("6.798",), 5: ("1.45", "1.52"), 10: ("1.45", "1.52")}.get(number, ())
        repeated = [token for token in once if token in body]
        if repeated:
            issues.append("이 수치는 다른 절에서 한 번만 설명한다. 이 절에서는 빼고 결론만 남긴다: "
                          + " ".join(repeated)
                          + ". 빈 지문 기준선은 3절, 기준 자세 재현은 7절 소관이다.")
    if validation and number == 1:
        misplaced = sorted({c for c in re.findall(r"\[\d\]", body)} - {"[1]", "[2]"})
        if misplaced:
            issues.append("1절에서 인용할 문헌은 [1]과 [2]뿐이다. " + " ".join(misplaced)
                          + "은(는) 3절 선별 기준의 원저이므로 1절 문장에 붙이지 않는다.")
    echoed = echoed_orders(body, instructions)
    if echoed:
        issues.append("본문 문장이 집필 지시처럼 끝난다. 지시 동사로 끝나는 아래 문장을 지우고 "
                      "관찰한 사실을 서술하는 문장으로 바꾼다: " + " / ".join(echoed))
    banned = [word for word in ("동결", "씨앗", "시드", "트랙", "파레토", "활성 의견", "무결함 seed", "두 패널 한 장",
                                "W13", "ro5_cap3", "fallback_step", "08f_", "09c_",
                                "[L1]", "[L2]", "[L3]", "[L4]", "[L5]", "[L6]", "[L7]")
              if word in body]
    if banned:
        issues.append("금지한 번역투·내부 표기를 본문에서 뺀다: " + ", ".join(banned)
                      + ". '동결'은 '사전에 확정한', '씨앗'·'시드'는 'seed', '트랙'은 'Track', '파레토'는 'Pareto', '활성 의견'은 '활성 기록'으로 쓴다.")
    if number == 10:
        plain = body.replace(",", "")
        missing = [token for token in ("0/2048", "LO_T1_0640", "LO_T2_0813", "CHEMBL3717903",
                                       "CHEMBL5005384", "869", "215", "SCScore", "TPSA")
                   if token not in plain]
        if missing:
            issues.append("10절의 필수 항목을 본문에 적는다: " + " ".join(missing)
                          + ". 세 Track의 0/2,048과 사후 완화 없음, 두 대표의 단일 병목, "
                            "Track 3의 869 → 215 → 11 → 0을 모두 담는다.")
        if "후보" in body and re.search(r"(?:LO_T1_0640|LO_T2_0813)[^.]{0,40}후보", body):
            issues.append("Pareto 대표 2종은 기준 통과자가 아니므로 후보라고 쓰지 않는다.")
    if number == 3 and "모든 필터의 분모" in body:
        issues.append("모든 필터의 분모는 같지 않습니다. ADMET 분모는 24,962개 모분자입니다.")
    if number == 2 and ("0.907" not in body or "0.932" not in body or "0.981" not in body):
        issues.append("문헌별 중앙값 0.907와 RF 0.932, 선택 후 시험 RF 0.981을 본문에 담음")
    if number in (5, 7):
        if "제안으로 표시" in body:
            issues.append("집필 지시를 본문에서 제외하고 관찰 내용과 측정 계획을 기술하세요.")
        completed_measurement = re.search(
            r"(?:변이원성|CYP3A4|용해도|선택성|GlyT[12]|두 후보|같은 조건)[^.?!]{0,125}"
            r"(?:측정(?:을\s*)?(?:했다|하였다)|측정(?:해|하여|해서)\s*확인(?:했다|하였다)|실측(?:했다|하였다))", body)
        if completed_measurement:
            issues.append("두 후보의 흡수 IC₅₀·선택성·독성 측정은 제안이다. 측정을 마쳤다는 과거형을 사용하지 말고 미측정 상태를 명시하세요.")
    if number == 5 and not all(x in body for x in ("0.497","0.023","0.981","CHEMBL4575765","CHEMBL4931612","CHEMBL3717903")):
        issues.append("고정 세 후보 각각의 ID, Ames 0.497, 활성 차이 0.023과 시험 MAE 0.981을 제시")
    if number == 6 and not all(x in body for x in ("1.48","0.68","0.64","0.315")):
        issues.append("첫 측정 후보의 세 선택성 차이 1.48, 0.68, 0.64와 학습 유사도 0.315 제시")
    if number == 3 and not all(x in body for x in ("19", "70", "1%")):
        issues.append("무작위 배경 표본의 알려진 활성 70개 중 RF 상위 1%는 19개 회수. 기존 활성 우선 필터와 골격 상한은 2개만 통과.")
    if number == 5 and not all(x in body for x in ("243", "309", "0.32", "Chemprop")):
        issues.append("같은 RF 선별 모집단의 Chemprop 순위는 고정 243위, 중앙값 309위. 유사도 하한을 0.32로 올리면 양쪽 모두 탈락.")
    if number == 5 and not all(re.search(r"(?<!\d)" + n + r"(?!\d)", body) for n in ("245", "668", "421", "930")):
        issues.append("원래 RF 선별과 구별해, Chemprop 전수 선별·정렬에서 고정 668개 중 245위, 해당 후보군의 중앙값 930개 중 421위를 서술한다.")
    if number == 7 and (not all(n in body for n in ("CHEMBL4575765", "CHEMBL4545680", "183", "76", "40", "36"))
                        or not re.search("미확인|미정|없|않|못|실측 전|측정 전", body)):
        issues.append("두 후보의 사람 GlyT1 흡수 실측값은 확인한 자료에 없다. 다른 시험 분자 183쌍 중 예측이 반대인 76쌍에서 RF 40쌍, Chemprop 36쌍 일치. 이 집계로 두 후보의 우열을 결정할 수 없다.")
    if number == 6 and (not ("보류" in body or "제외" in body) or
                        not re.search(r"0\s*/\s*5|5.{0,25}(?:0|하나도|한 건도|한 쌍도|모두 놓|모두 틀)", body)):
        issues.append("문헌 한 편씩 보류한 RF의 69/74와 GlyT2 우세 0/5를 명시.")
    if validation:
        for check in reproduction_review().get(str(number), []):
            if number == 8 and "798" in check.get("required_pattern", ""):
                continue  # 빈 지문 기준선은 3절에서 한 번만 설명한다.
            if (("pattern" in check and re.search(check["pattern"], body)) or
                    ("required_pattern" in check and not re.search(check["required_pattern"], body))):
                issues.append(check["feedback"])
        issues.extend(style_issues(number, section))
        citations = {3: (3, 4, 5, 6, 7, 8, 9)}.get(number, ())
        missing = [f"[{n}]" for n in citations if f"[{n}]" not in body]
        if missing:
            issues.append("원저를 뒷받침하는 문장 말미에 각 번호를 개별 대괄호로 붙인다: " + " ".join(missing))
        if number == 7 and not all(n in body.replace(",", "") for n in ("629", "459", "589", "35")):
            issues.append("누적 후보 629개와 같은 포켓 기준 35/40·459/589를 구분해 적는다.")
        if number == 8 and "별도_신규특허_검증" in validation and not all(word in body for word in ("특허", "0.30")):
            issues.append("새 특허의 검증 범위와 학습 유사도 0.30 양측의 관찰을 기술한다.")
    return issues


def abstract_issues(text, section_one):
    """제출본_점검.py의 초록 검사와 같은 기준으로 본다."""
    if not isinstance(text, str) or not text.strip():
        return ["초록이 비었다. {\"abstract\":\"...\"} 한 키만 반환한다."]
    text = text.strip()
    issues = []
    if not 250 <= len(text) <= 350:
        issues.append(f"초록은 공백 포함 250~350자다. 지금 {len(text)}자이므로 길이를 맞춰 다시 쓴다.")
    parts = re.split(r"(?<=다[.])\s+", text)
    if len(parts) not in (3, 4):
        issues.append(f"초록은 3~4문장이다. 지금 {len(parts)}문장이며 모든 문장이 '다.'로 끝나야 한 문장으로 센다.")
    if re.search(r"Random\s*Forest|(?<![A-Za-z])RF(?![A-Za-z])", text):
        issues.append("초록에는 모델 이름 'Random Forest'와 'RF'를 쓰지 않는다. 정의는 1절에서 한 번 한다.")
    if chains := dot_chains(text):
        issues.append("다음 가운뎃점 나열을 완결 문장으로 풀어 쓴다:" + bullets(chains))
    for full, abbr in ABBREVIATIONS:
        if text.count(full) > 1:
            issues.append(f"초록은 '{full}({abbr})'를 한 번만 정의하고 그 뒤에는 {abbr}만 쓴다.")
    repeated = [s for s in parts if s and s in section_one]
    if repeated:
        issues.append("1절 본문과 똑같은 문장을 쓰지 않는다. 다시 쓸 문장: " + repeated[0][:40])
    return issues


def author_abstract(folder, model, section_one, key, endpoint, service, reasoning_effort):
    """절별 집필이 끝난 뒤 초록을 따로 쓴다.

    1차 기획 요청은 제목과 절 제목만 받고, 절별 요청은 그 절만 쓴다. 그래서 초록을 쓰는 자리가
    어디에도 없었고 단일 실행 재현본에는 초록이 비어 있었다. 1절 본문을 함께 주어 문장 중복을 막는다.
    """
    area = folder / "abstract"
    if (area / "solar-response.json").is_file() and (area / "solar-request.json").is_file():
        saved = json.loads(read(area / "solar-response.json"))
        if saved.get("request_sha256") == file_sha(area / "solar-request.json"):
            try:
                kept = content_object(saved["content"])["abstract"]
            except (ValueError, TypeError, KeyError, AttributeError):
                kept = None
            if kept and not abstract_issues(kept, section_one):
                return
    guide = ("한국어 연구 보고서의 초록을 쓴다. 정확히 JSON 객체 하나만 반환한다: {\"abstract\":\"한 문단\"}. "
             "다른 키·해설·머리글을 넣지 않는다. 한 문단으로 쓰고 각 문장은 '다.'로 끝낸다.")
    material = {
        "분량": "3~4문장, 공백 포함 290~330자(허용 250~350자).",
        "담을 것": [
            "연구 질문 — FECH 결핍형 적혈구생성 프로토포르피린증(EPP)에서 비토퍼틴과 다른 골격의 "
            "사람 글리신 수송체 1(GlyT1) 억제 후보를 선별하는 것.",
            "핵심 결과 — ChEMBL 37 전수 2,921,148개 ID에서 선별해 고정 ADMET과 선별군 중앙값 ADMET 두 기준의 "
            "상위 3개 교집합에 유일하게 남은 CHEMBL4575765를 최우선 검증 후보로 정했고, 말초 표적 목적 지향 설계 "
            "세 Track은 사전 확정 기준에서 각각 0/2,048로 통과자가 없었다는 것.",
            "비주장 범위 — 공개 데이터 기반 계산 가설이며 활성·안전성 실측은 아직 없다는 것.",
        ],
        "쓰지 말 것": "1절 본문의 문장을 그대로 되풀이하지 않는다. 질환·기전 설명을 1절처럼 길게 풀지 않는다.",
        "1절 본문": section_one,
        "용어_규칙": BODY_TERM_RULES,
    }
    corrections = []
    if rate_limited(area):
        corrections = json.loads(json.loads(read(area / "solar-request.json"))["messages"][-1]["content"]).get("추가_검산", [])
    for attempt in range(1, 7):
        if (area / "solar-request.json").exists():
            failed = area / f"previous-{attempt}-{file_sha(area / 'solar-request.json')[:10]}"
            previous, suffix = failed, 1
            while failed.exists():
                suffix += 1
                failed = previous.with_name(f"{previous.name}-{suffix}")
            failed.mkdir(parents=True)
            for filename in ("solar-request.json", "solar-response.json"):
                old = area / filename
                if old.is_file():
                    old.replace(failed / filename)
        req = {"model": model, "temperature": 0, "response_format": {"type": "json_object"},
               "messages": [{"role": "system", "content": guide},
                            {"role": "user", "content": json.dumps({**material, "추가_검산": corrections},
                                                                   ensure_ascii=False)}]}
        receipt = call_solar(area, req, key, endpoint, service, reasoning_effort=reasoning_effort)
        try:
            errors = abstract_issues(content_object(receipt["content"])["abstract"], section_one)
        except (ValueError, TypeError, KeyError, AttributeError, IndexError) as exc:
            errors = [f"JSON 형식 확인: {exc}"]
        if not errors:
            return
        corrections.extend(error for error in errors if error not in corrections)
    raise ValueError(f"초록이 검증을 통과하지 못했습니다: {errors}")


def review_sections(folder, provider, key_env, reasoning_effort=REASONING_EFFORT):
    direct = provider == "upstage"
    service = "Upstage" if direct else "AIMy"
    endpoint = "https://api.upstage.ai/v1/chat/completions" if direct else ENDPOINT
    key = get_key(key_env or ("UPSTAGE_API_KEY" if direct else "AIMY_API_KEY"))
    primary = json.loads(read(folder / "solar-response.json"))
    primary_request = json.loads(read(folder / "solar-request.json"))
    KNOWN_MOLECULE_IDS.update(re.findall(r"CHEMBL\d+", primary_request["messages"][-1]["content"]))
    if primary["request_sha256"] != file_sha(folder / "solar-request.json"):
        raise ValueError("Initial receipt mismatch")
    draft = content_object(primary["content"])
    # 기획 단계 제목이 정의를 다시 쓰면 절 요청이 그 제목을 강제해 약어 검사와 충돌한다.
    for number, planned in enumerate(draft["sections"], 1):
        if number > 1:
            heading = re.sub(r"Random\s*Forest(\(RF\))?", "RF", planned["heading"])
            for full, abbr in ABBREVIATIONS:
                heading = heading.replace(full, abbr)
            planned["heading"] = heading
    docking = docking_review_context(primary_request)
    screening = frozen_section_evidence(primary_request, "3_선별").get("선별_판단근거")
    validation = frozen_section_evidence(primary_request, "8_검증")
    disease = frozen_section_evidence(primary_request, "9_질환별_점검")
    design = frozen_section_evidence(primary_request, "10_목적지향설계")
    review_file = SKILL / "references/section_review.json"
    # 절별 검토 지침의 옛 표기는 용어 규칙과 충돌한다. 해시로 검증하는 파일은 두고 읽은 뒤 바꾼다.
    plan = patched_review(read(review_file), False)
    if validation:
        if len(draft["sections"]) != 10 or not disease or not design:
            raise ValueError("독립 실험과 목적 지향 설계를 포함한 집필의 초고에는 10개 절이 필요합니다.")
        # 이 판의 [3]~[9]는 3절의 선별 기준 원저다. 1절은 [1]과 [2]만 인용한다.
        first = [list(notes) for notes in plan[0]["paragraph_notes"]]
        first[-1] = [note.replace(" 교정 [3]과", " 교정과") for note in first[-1]]
        plan[0] = {**plan[0], "paragraph_notes": first}
        plan[4]["caption_notes"] = [
            "2행×3열 구조 비교도. 상단 활성 우선 선발 세 후보(CHEMBL1314552·CHEMBL1336897·CHEMBL1317922)와 하단 고정 ADMET 기준 적용 후 세 후보(CHEMBL4931612·CHEMBL4575765·CHEMBL3717903)의 2D 구조식과 RF 예측 pIC₅₀ 수치를 보인다",
            "세로형 요약 패널. 상단 고정 ADMET 세 후보의 핵심 부분구조 강조 2D 구조와 우선 측정 항목, 중단 선별·정렬 모델별 CHEMBL4575765 순위표, 하단 같은 실험 183쌍(역전 76쌍, RF 40·Chemprop 36) 한 줄 요약"]
        plan[2]["caption_notes"] = ["ChEMBL 전수에서 활성 우선과 고정 ADMET 두 선발 경로로 갈라지는 분자·골격 수. "
                                    "단계별 수는 이 적용 순서에서의 값이고 순서를 바꾸면 귀속이 달라진다(생존 집합은 동일)."]
        plan.extend([
            {"figs": ["그림 8", "그림 9", "표 4"], "paragraph_notes": [
                ["이 절은 선언된 사후 분석이며 후보 순위도 선별 기준도 다시 계산하지 않았다. 이 구절을 절의 첫 문장에 넣는다.",
                  "기존 골격 분할·후향 분석의 거리별 결과(그림 8)와 새 독립 표본을 명확히 구별한다. 새 분석의 실측 출처, 단위, 구조·문서 중복 제외, 유사도 0.30 양측 표본과 오차, 측정값 형태 및 독립성 한계에서 주요 결과를 선택한다.",
                  "비토퍼틴의 학습 최근접 유사도는 0.519이고 최종 후보 세 개는 0.306~0.329다. 같은 거리가 아니므로 비토퍼틴 회수 결과를 후보에 대한 신뢰로 옮겨 쓸 수 없다."],
                ["그림 9는 같은 두 검정을 Chemprop에도 돌린 결과다. 난수 시드까지 같은 치환 500개. 시험 MAE에서 따라온 치환은 두 모델 모두 0/500이고 p는 0.002다. 같은 치환 검정에서 후향 회수 AUROC 0.588은 500개 중 133개가 따라왔다(p = 0.267). 순위상관은 다르다 — 중원자수 한 변수만 쓴 선형회귀가 시험 46개에서 0.776을 내고, Chemprop의 0.730은 그 아래, RF 0.881의 몫은 그 위로 0.104다. 이 맞물림은 시험 46개의 성질이며 학습에서는 0.435, 검증에서는 -0.002다. 상위 1% 선별은 RF만 귀무를 벗어났다(p = 0.006 대 0.090)."],
                ["표 4의 평균절대오차(MAE) 단위는 pIC₅₀. 빈 지문 예측, 비토퍼틴 회수·DILI와 90% 예측구간을 한계와 함께 간결하게 연결한다."]],
             "caption_notes": ["기존 후향 자료에서 최근접 학습 유사도 구간별 활성 회수. 활성 또는 배경 표본이 부족한 구간 포함.",
                               "같은 치환 500개와 같은 축소 자료를 두 모델에 돌린 결과. 시험 MAE·순위상관의 귀무분포와 중원자수 기준선, 자료량에 따른 두 지표의 변화.",
                               "비중복 실측 자료에서 최근접 학습 유사도 구간별 모분자 수와 RF·Chemprop 평균절대오차(pIC₅₀). 모분자가 있는 구간만 싣는다."]},
            {"figs": ["그림 10"], "paragraph_notes": [
                ["EPP 목표는 말초 적혈구 계열. 그림 10의 BBB 점수와 피부 감작 예측은 추가 측정의 단서다. 일반 피부 감작 점수로 EPP 광독성이나 환자 광과민성을 예측했다고 단정할 수 없다."],
                ["헴 경로 7종의 ChEMBL 대조. 별도 FECH 단독은 PubChem도 포함. E는 근거 부족, C는 시험 비활성. 분모와 제공처를 구분한다. "
                  "별도 FECH 단독 평가의 분모 25,407개는 앞 절의 24,962개와 다른 집단이다 — RF 선별 통과 24,962개와 Chemprop 선별 통과 20,603개의 합집합이며, 이 구절을 분모를 적은 문장에 함께 넣는다. 잔여 FECH·말초 적혈구 PPIX 및 헴·글리신 흡수·시험 용해도를 확인할 다음 측정을 제안한다."]],
             "caption_notes": ["후보와 비토퍼틴의 뇌 노출 예측과 대안 패널. EPP는 말초 질환이므로 높은 BBB 예측은 장점이 아니다."]},
            {"figs": ["그림 11"], "paragraph_notes": [
                ["1~9절의 분자는 ChEMBL 37에 이미 등록된 것 중에서 선별했고, 이 절의 분자는 생성 모델로 새로 만들었다.",
                 "비토퍼틴을 출발점으로 한 Track 1과 1차 후보 2종(CHEMBL4575765·CHEMBL4931612)을 출발점으로 한 Track 2에 같은 예산 2,048회씩. 사전에 확정한 1~6단계를 그대로 적용했고 사후 임계값 완화는 없다.",
                 "엄격 기준 최종 통과는 두 Track 모두 0/2,048이다."],
                ["LO_T1_0640은 BBB를 0.801에서 0.432로 내리고 6단계까지 통과하지만 seed 비토퍼틴에서 온 DILI 0.948 하나에 걸린다.",
                 "LO_T2_0813은 BBB를 0.899에서 0.421로 내리고 고정 ADMET 5종을 모두 통과하지만 seed CHEMBL4931612에서 온 SCScore 4.555 > 3.90 하나에 걸린다.",
                 "두 대표는 5단계 통과자가 0개여서 생존자가 있던 단계까지 되짚어 고른 것이다. 기준을 통과한 분자가 아니며 1차 실측 패널에 들어가지 않는다."],
                ["대조 Track 3은 seed가 처음부터 탈락 분자였다는 반론을 막으려고 두었다. seed 2종에 같은 예산 2,048회와 같은 여섯 단계를 적용했고 8WFJ 도킹만 뺐다.",
                 "두 seed의 성격은 다르다. CHEMBL3717903은 DILI 0.443·SCScore 3.87로 Track 1·2를 막은 두 조건을 모두 통과하는 유일한 1차 후보이고, CHEMBL5005384는 고정 ADMET 5종을 통과하며 BBB 0.709로 다섯 seed 중 가장 낮지만 SCScore는 4.27로 3.90을 넘는다.",
                 "3단계의 TPSA 하한 90 Å²가 가장 많이 걸렀다. Track 1은 876에서 29로, Track 2는 378에서 4로, Track 3은 215에서 11로 줄었다.",
                 "두 대표의 8WFJ 포켓 기하는 15/17과 17/17이고 선언된 사후 주석이다. 7절 표 3의 629개에 합치지 않는다.",
                 "결과는 또 0/2,048이고 단계별 생존은 869 → 215 → 11 → 0이다. 3단계를 넘은 11개가 전부 4단계 SCScore(4.10~4.76 > 3.90)에서 걸리고 그중 6개는 탈락 조건이 SCScore 하나뿐이다.",
                 "2단계 생존 215개에서 TPSA 90~135를 만족하는 11개와 SCScore ≤ 3.90을 만족하는 34개의 교집합은 0개다. CHEMBL3717903 갈래는 542 → 62 → 0으로 3단계 TPSA에서 전멸하고 11개는 전부 CHEMBL5005384 갈래에서 나왔다.",
                 "단순 유사도 기반 생성만으로는 말초 제한(TPSA 90~135 Å², BBB < 0.50)과 합성 접근성(SCScore ≤ 3.90)을 동시에 달성하지 못했고 seed를 바꿔도 달라지지 않았다. 로컬 CPU 자원 제약으로 사전학습 Mol2Mol 샘플링에 한정했으며 다목적 RL은 후속 과제다."]],
             "caption_notes": ["패널 A는 세 Track 생성물의 BBB(가로)와 RF 예측 pIC₅₀(세로) 분포에 seed 5종의 위치와 BBB 0.50·RF 7.50 기준선을 겹친 것이고, 패널 B는 Track 1·2 대표 2종의 구조와 seed 대비 변화·단일 병목이다. 엄격 기준 통과는 세 Track 모두 0/2,048."]},
        ])
    save(folder / "section-start.json", {"primary_request_sha256": primary["request_sha256"], "review_plan_sha256":file_sha(review_file)})

    def edit(task):
        idx, rule = task
        if idx == 7:
            rule = docking_review_rule(rule, docking)
        first_paragraph_note = None
        if validation and idx == 1:
            rule = dict(rule)
            rule["paragraph_notes"] = [
                ["첫 문장은 글자 그대로 이 형태로 쓴다: 'CHEMBL4575765를 적혈구생성 프로토포르피린증(EPP)에서 사람 글리신 수송체 1(GlyT1)을 억제할 첫 실험 후보로 제시한다.' 영문 풀이(erythropoietic …, glycine transporter 1)를 괄호에 넣지 않는다.",
                 "Random Forest(RF) 기준 고정 ADMET 2위, 선별군 중앙값 기준 1위이며 두 기준의 상위 3개 목록에 공통으로 남은 유일한 분자다.",
                 "첫 검증 질문은 같은 조건에서 사람 GlyT1과 GlyT2의 글리신 흡수 IC₅₀를 비교하는 것이다. 이 문단에는 기전 사슬을 쓰지 않는다."],
                ["이 문단에서만 기전을 한 번 설명한다: EPP는 페로킬라테이스(FECH) 결핍으로 적혈구계에 프로토포르피린 IX(PPIX)가 쌓이는 병이다. "
                 "글리신(glycine)은 헴(heme) 합성에 쓰이는 아미노산이고 GlyT1이 적혈구 전구세포에 글리신을 공급한다.",
                 "비토퍼틴(bitopertin)을 투여한 환자 유래 세포에서 PPIX가 감소했다 [1]. AURORA 무작위시험에서도 전혈 유리 PPIX가 위약보다 감소했다 [2]. "
                 "CHEMBL4575765의 효과는 실측 전이며 문헌의 관찰과 이번 연구의 예측을 구별한다."],
                ["'표 1'이라는 말은 이 문단에서 단 한 번만 쓴다: '표 1은 사람 GlyT1 야생형과 FECH E343K 변이의 구조 및 결합 물질을 보여준다.' 다음 문장부터는 '표 1'이나 '이 표'를 쓰지 않는다. 검토만 한 대안 표적(FECH)과 선택한 표적(GlyT1)을 구분하고, "
                 "FECH 스플라이싱 교정과 저분자 효소 활성 회복은 서로 다른 접근이라고 적는다. 표 1은 이 문단에서 한 번만 인용하고 같은 내용을 되풀이하지 않는다. 1~2문단의 기전을 다시 풀지 않는다."]]
            first_paragraph_note = (
                "첫 문장에 반드시 CHEMBL4575765가 들어가고, EPP에서 사람 GlyT1을 억제할 첫 실험 후보로 제시하는 데까지만 쓴다. "
                "이유(고정 ADMET 2위·중앙값 1위·상위 3개 공통 유일)와 첫 검증 질문(GlyT1·GlyT2 흡수 IC₅₀ 비교)은 다음 문장에 나눈다. "
                "첫 문단에는 FECH·PPIX·글리신·헴을 쓰지 않는다. 표 1은 마지막 문단에서 인용한다. title은 ChEMBL과 GlyT1 억제 후보 선별을 담은 짧은 제목.")
        if validation and idx in (2, 5):
            rule = dict(rule)
            if idx == 5 and rule.get("print_layout"):
                # 10절판 5절은 구조 해석까지 담으므로 인쇄 예산을 네 문단으로 넓힌다.
                layout = dict(rule["print_layout"])
                layout["system"] = layout["system"].replace(
                    "제목, 본문 3문단, 캡션 두 개를", "제목, 본문 4문단, 캡션 두 개를").replace(
                    "본문 전체 360자 안팎", "본문 전체 {}~{}자".format(*SECTION_CHARS[5])).replace(
                    "표기량과 가독성을 위해 그림 5 설명은 60자 이내, 다음은 140자 이내, 마지막은 160자 이내. ", "").replace(
                    "네 문장 정도로 압축한다", "문단마다 세 문장 정도로 압축한다")
                layout["request"] = layout["request"].replace(
                    "3문단을 합해 최대 380자", "4문단을 합해 {}~{}자".format(*SECTION_CHARS[5]))
                layout["checks"] = [*layout["checks"],
                    "구조 해석을 두 문단으로 나눈다. 코어 공유와 Murcko 골격이 갈리는 이유를 한 문단, 구조에서 읽히는 물성 경향과 포켓 접촉 수를 다른 문단에 둔다."]
                rule["print_layout"] = layout
            if idx == 2:
                rule["paragraph_notes"] = [
                    ["검증 MAE는 RF 0.781, Chemprop 0.786이고 차이는 Chemprop − RF = +0.005, 95% 짝지은 골격 재표집 구간은 −0.068~+0.141이라 우열을 가릴 수 없다. 같은 차이를 가릴 수 없다는 두 번째 근거는 라벨 섞기다 — 학습 213개의 라벨을 섞은 모델 500개 중 42개가 검증 MAE 0.781을 따라왔다(p = 0.086). 시험 MAE는 RF 0.981, Chemprop 1.063. 사전에 확정한 규칙대로 RF를 순위 모델로 썼다(그림 1). 평가에 쓴 305개 실측값(학습 213·검증 46·시험 46)은 문헌에서 모은 값이며 이 연구의 직접 측정값이 아니다.",
                     "개발 259분자에서 문헌 15편을 한 편씩 보류한 전체 MAE는 학습 중앙값 기준선 0.907, RF 0.932, Chemprop 1.009다.",
                     "두 모델을 앙상블하지 않았다. 저장된 예측으로 단순 평균을 사후 재집계하면 시험 MAE 1.021(RF 0.981), 순위상관 0.826(RF 0.881), 외부 특허 특이도 0.00(Chemprop 1.00)으로 어느 축에서도 단일 모델을 이기지 못한다. 새 학습이나 후보 순위 재계산은 없다."],
                    ["같은 골격 분할의 대조 모델 세 종: 검증 MAE는 LightGBM 0.676 < RF 0.781 < Chemprop 0.786 < ChemBERTa-2 0.802 < AttentiveFP 0.822이고, 시험 MAE는 LightGBM 1.160으로 RF 0.981보다 나쁘다. 셋은 전수에 쓰지 않고 통과 모분자 24,962개와 외부 특허 49개에만 적용한 사후 비교다.",
                     "최종 세 후보의 24,962개 안 순위는 RF에서 109·110·114위지만 다른 네 모델에서는 130~22,672위로 흩어진다."],
                    ["합성 접근성은 SCScore·RAscore·SAscore로 25,685행을 채점했다. RAscore ≥0.5는 통과군 24,962개 중 24,351개(97.6%)를 남겨 거른 조건이 아니다. 최종 세 후보는 RAscore 0.999 이상이지만 SCScore는 4.46·4.07·3.87로 통과군 75백분위 3.90을 두 후보가 넘는다.",
                     "SAscore는 보조 참고값이다. 통과군 중앙값 2.33·75백분위 2.70에 대해 후보는 3.42·2.22·2.13이다.",
                     "같은 대조군 4개에서 AutoDock Vina와 GNINA의 AUROC는 모두 0.50이고 두 엔진 점수의 순위상관은 1.00이다. 엔진을 바꿔도 판별력은 생기지 않았다."],
                    ["전수 적용 CPU는 추정값이다. RF 16,886초, Chemprop 6,338초로 RF가 약 2.7배 비싸다. 표본 49,152행 실측(RF 286.4초, Chemprop 107.5초)에서 환산했다. GNINA 기본 앙상블은 메모리 부족 3건으로 단일 CNN을 썼다(그림 2)."]]
            else:
                rule["paragraph_notes"] = [
                    ["고정 ADMET 다섯 조건을 모두 통과한 세 후보 가운데 CHEMBL4575765는 고정 기준 2위, 같은 항목의 임계값을 선별군 중앙값으로 바꾸면 1위로, 두 상위 3개 목록의 교집합에 남은 유일한 분자다. 같은 RF 선별 모집단을 Chemprop으로 정렬하면 고정 243위·중앙값 309위이고, 선별과 정렬을 모두 Chemprop으로 하면 고정 668개 중 245위·중앙값 930개 중 421위다. CHEMBL4575765의 최근접 학습 유사도는 0.315다. 사후 하한 0.32에서는 고정·중앙값 양쪽 기준 모두 탈락한다. 고정 기준 1위인 CHEMBL4931612의 Ames 예측은 0.497로 고정 경계 0.5에 가장 가까워 임계값을 중앙값으로 바꾸면 이 항목에서 탈락한다. CHEMBL4575765의 Ames 예측은 0.098이다. 세 후보의 예측 활성 차이 0.023은 시험 MAE 0.981보다 작다(그림 6).",
                     "사후 강건성 감사에서 이 교집합은 흔들리지 않았다. CHEMBL4575765는 고정 ADMET 문턱 섭동 11종(동시 0.45·0.50·0.55 세 가지와 hERG·Ames·DILI·CYP3A4 개별 0.45·0.55 여덟 가지) 전부에서 두 기준의 교집합에 남았고, 상위 5개(교집합 2개)와 상위 10개(교집합 5개)로 넓혀도 교집합 1위를 유지했으며, 부트스트랩 1,000회 중 1,000회(100.0%)에서 중앙값 기준 1위이자 상위 3개 유일 교집합이었다. 모델·ADMET 예측 안에서의 강건성이며 활성의 근거가 아니다. 선언된 사후 감사이며 순위는 유지했다."],
                    ["CHEMBL4575765와 CHEMBL3717903은 다이하이드로벤조퓨란-카복사마이드 코어를 공유하고 아마이드 질소 쪽에서 갈린다. 앞은 N-메틸피페리딘 고리, 뒤는 가지 달린 알킬 사슬이다.",
                     "두 분자의 Murcko 골격이 갈리는 이유는 치환기가 아니라 고리계 수의 차이다. 앞은 고리계가 둘이어서 연결부인 카보닐·아마이드까지 골격에 남고, 뒤는 고리계가 하나뿐이라 아마이드 전체가 비고리 치환기로 떨어져 다이하이드로벤조퓨란만 남는다.",
                     "CHEMBL4931612만 이환식 피롤로피리딘에 하이드록시메틸과 트리플루오로메틸벤조일이 붙은 다른 골격이다(그림 5)."],
                    ["구조에서 읽히는 경향은 물성 예측으로 이어진다. 세 후보의 TPSA는 32.8~60.9 Å²로 비토퍼틴 79.8보다 낮고, CHEMBL4575765는 염기성 3차 아민까지 가져 BBB 예측이 0.968이다.",
                     "입체중심 2개를 가진 이환식 CHEMBL4931612는 SCScore 4.46으로 가장 높고, 고리 하나에 사슬뿐인 CHEMBL3717903이 3.87로 가장 낮다. 측정값이 아니라 구조에서 읽히는 경향이다."],
                    ["포켓 접촉은 기하 관찰에 그친다. 보관된 GNINA 상위 자세에서 ALX-5407 접촉 잔기 17개와 겹치는 수는 CHEMBL3717903 9개, CHEMBL4575765 7개, CHEMBL4931612 2개이고, 사전에 확정한 기준 9개 이상을 넘는 것은 첫 하나뿐이다. 같은 기준의 배경 통과율은 589개 중 459개다.",
                     "대조군 AUROC 0.50이므로 접촉 잔기 수는 활성의 근거가 아니며 후보 순위에 들어가지 않았다. 비토퍼틴에는 8WFJ 자세가 없어 포켓에서 비교하지 않는다."]]
        if validation and idx in (3, 7, 8, 9, 10):
            # Concentrate the final section requests on facts the final exhibits support.
            # The initial authenticated request keeps the complete experiment snapshot.
            rule = dict(rule)
            if idx == 3:
                rule["paragraph_notes"] = [
                    ["그림 3. 등록 ID 2,921,148 → 구조를 처리해 두 모델로 점수를 낸 ID 2,897,798 → 기준약·기측정 분자·범위 밖 구조·중복을 제외한 모분자 2,595,427. 이후에 RF pIC₅₀≥6.5, 비토퍼틴과 다른 골격·유사도≤0.45를 적용했다."],
                    ["Martin 등(2002) [5]의 유사도-활성 관찰은 비토퍼틴과 다른 골격·Tanimoto ≤0.45 기준의 근거. 골격 정의는 Bemis·Murcko(1996) [6].",
                     "Sahigara 등(2013) [8]은 적용 영역을 다루고, 0.30은 이 프로젝트가 선언한 허용적 하한. 2,528,290→51,247(−97.97%). 학습 5백분위 0.631은 사후 요약."],
                    ["Lipinski(1997) [3]에서 500 Da·logP 5, 이번 범위는 550 Da와 logP −1~5. Veber(2002) [4]의 쥐 경구 흡수에서 극성표면적 상한 140 Å². Delaney(2004) [7]는 ESOL 계산법, −5는 이번 하한. 전수에서 ESOL만 미달 16,888개. 별도의 실측 활성 특허 46개 재현에서는 5개가 ESOL만 미달했다. 두 수의 모집단을 구별한다."],
                    ["24,962개에서 활성 우선 16,697개와 고정 ADMET 1,571개로 갈라진다. 고정 ADMET 경로는 골격당 3개 상한을 적용하면 996개(749골격)가 남고, 그중 상위 3개를 선발했다. 고정 ADMET 예측 도구인 ADMET-AI의 원저는 Swanson 등(2024) [9]이다. 별도 후향 시험은 실측 활성 70개 중 RF 상위 1%에 19개, 기존 필터 통과 2개.",
                     "RF 활성 기준은 전수의 97.4%를 통과시켰다. 아무 비트도 켜지지 않은 빈 지문의 예측이 6.798로 활성 하한 6.5보다 높기 때문이다."],
                    # 양성 대조 감사는 선언된 사후 점검이며 선별 결과도 후보 순위도 바꾸지 않았다.
                    ["아래 양성 대조 감사는 선언된 사후 점검이며 선별 결과도 후보 순위도 다시 계산하지 않았다. 문단을 '이 문단은'으로 시작하지 않는다.",
                     "학습 213개의 LOO 최근접 유사도 5백분위 0.631을 하한으로 적용하면 물성 통과가 4개, 고정 ADMET 통과가 0개가 된다. 그 4개는 전원 hERG 0.5 이상이다. 하한을 0.35로만 올려도 최종 후보 3개(유사도 0.306·0.315·0.329)가 전원 탈락한다. 0.631이 옳은 하한이라는 뜻으로 쓰지 않는다.",
                     "전체 깔때기에 기존 실측 양성 대조군을 통과시키면 강력 GlyT1 억제제 0/121, 보관 실측 0/183, 비토퍼틴 0/1로 세 집단 모두 0.0%가 남는다.",
                     "문헌 기준은 거의 거르지 않는다. 배경 단독 탈락률이 Lipinski 0.00%, Veber 0.36%다. 제거를 주도한 것은 프로젝트 운영값 ESOL ≥ −5(121개 중 91.7% 탈락)와 도구 기본값을 포함한 고정 ADMET 5종(121개 중 100% 탈락)이다.",
                     "그러므로 이 깔때기는 기존 문헌 GlyT1 화학군과 겹치지 않는 영역만 남기는 운영 선별이며, 통과가 활성의 증거는 아니다. (개별 관문을 실패나 역행으로 규정하지 말고 중립적 사실로 적되, 이 괄호 안 지시는 본문에 옮기지 않는다.)"]]
            elif idx == 7:
                rule["paragraph_notes"] = [
                    ["표 3. 9J8D에서는 실측 강·약 대조군 6개와 별도의 예비 후보 5개를 도킹했다. 8WFJ에서는 원래 리간드 RMSD 1.52 Å, 실측 대조군 4개의 강·약 AUROC 0.50. 기준 미달로 F-1의 예정된 후보 도킹을 시작하지 않고 종료했다. 이후 다른 질문으로 탐색을 확대했다.",
                     "같은 대조군 4개를 AutoDock Vina로도 도킹했다. Vina의 AUROC도 0.50, 짝지은 강·약 비교 1/2이고 두 엔진 점수의 순위상관은 1.00이다. 기준 리간드 자세는 Vina 1.45 Å, GNINA 1.52 Å로 둘 다 2 Å 기준을 통과했다. 자세 재현은 되고 활성 판별은 안 되며, 엔진을 바꿔도 같았다."],
                    ["첫 67개는 RF 1위 예측 IC₅₀의 2배 이내, 24골격. 미선정 분자의 1.43%에만 Tc≥0.50 이웃. 미선정의 절반에 대표를 제공하도록 512개 추가해 579개. 실제 대표율 50.02%. 구조 대표성과 활성 회수는 다른 질문이다."],
                    ["579개 밖의 고정 ADMET 최종 3개, 네 선발안에서 신규 7개, RF–Chemprop 순위 엇갈림 40개. 고유합 629개. 마지막 40개의 사전 포켓 기준 통과 35/40(87.5%), 보관해둔 자세의 같은 기준 사후 대조 459/589(77.9%)."],
                    ["CHEMBL4545680은 Chemprop으로 정렬했을 때의 고정 ADMET 1위다. RF로 정렬한 패널에는 들어오지 않는다.",
                     "별도 동일 실험 183쌍에서 엇갈린 76쌍, RF 40·Chemprop 36. CHEMBL4575765와 CHEMBL4545680의 GlyT1 흡수 실측값 미확인. 두 후보의 사람 GlyT1 및 GlyT2 흡수 IC₅₀는 후속 측정."]]
            elif idx == 8:
                archive = validation["새_독립_검증"]
                notes = [
                    [f"그림 8은 기존 알려진 활성의 거리층별 회수. 새 표 4 보관 자료 {archive['included_parents']}개는 원래 모델에서 보류됐고 별도 확장 학습에 쓰였다. 전체 0.30 양쪽 RF MAE 0.59→0.71 pIC₅₀. 양쪽 표본이 있는 두 실험을 각각 보면 RF 오차 0.85→0.70(10·26개), 0.55→0.39(106·2개)로 방향이 반대다. 합산값으로 0.30을 정당화하기 어렵다."],
                    ["두 모델 모두 실제 시험 오차를 따라온 라벨 치환 0/500(p=0.002). 3절에서 설명한 빈 지문 기준선 때문에 활성 문턱만으로는 활성을 장담할 수 없다.",
                     "같은 패널 상위 1%에서 RF는 실측 활성 19개(p=0.006)를 건졌지만 Chemprop은 1개(p=0.090)에 그쳤고 Chemprop 패널 AUROC는 0.413이다. 선별 능력은 모델을 바꾸면 사라졌다. 비토퍼틴은 RF 상위 0.078%지만 DILI 점수 0.963.",
                     "학습 213개를 20~100%로 줄여 가며 분자 수와 골격 수 두 갈래로 다시 학습했다. 자료를 늘리면 두 모델의 시험 MAE가 함께 내려가지만, Chemprop의 순위상관은 43개 0.746에서 213개 0.730으로 평탄해 중원자수 한 변수 기준선 0.776을 끝내 넘지 못한다(그림 9).",
                     "후보에서 켜진 비트 중 학습에 있던 것이 84.6~90.2%이고 비토퍼틴은 90.0%다. 낯선 것은 조각이 아니라 조합이다. 점수를 올린 기여 1·2위는 네 분자 모두 흔한 지방족 탄소와 카보닐이어서, 상위에 온 이유는 통찰이 아니라 깎일 특징이 없었다는 것이다.",
                    "90% 예측구간 16개는 후보 4개(고정 ADMET 세 후보와 Chemprop 정렬 1위 CHEMBL4545680) × 구간 방법 2종(분자 절대·골격 절대) × 모델 2종(RF·Chemprop)이며 16개 모두 활성 하한 6.5를 포함했다. 어느 조합에서도 활성 여부를 가릴 수 없다."]]
                if patent := validation.get("별도_신규특허_검증"):
                    notes.insert(1, [f"Albany 특허 문서에서 중복 제외 후 {patent['included_parents']}개. 분포는 표 4, 모두 0.40 이상. 앞선 개발 논문 두 편과 일부 연구진이 겹친다. 0.30의 양쪽 오차나 독립 연구기관 성능 검증에는 사용할 수 없다."])
                if "공개_용해도_실측_대조" in validation:
                    notes.append(["고정 최종 3개와 이전 ESOL 탈락 활성 5개에 대해 AqSolDB·ChEMBL에서 실측 수용해도 0건. 시험 조건에서 용해도와 흡수 억제 동시 측정 필요."])
                rule["paragraph_notes"] = notes
            elif idx == 9:
                rule["paragraph_notes"] = [
                    ["EPP 후보의 목표 조직은 말초 적혈구 계열. 뇌혈관장벽 통과 예측 점수는 비토퍼틴 0.801, 최종 세 후보 0.899~0.976. 일반 피부 감작 예측은 후보 0.387~0.616, 비토퍼틴 0.095. EPP 광과민성 직접 측정은 미수행.",
                     "BBB < 0.8 대안 패널은 분자 317개이고 그 안의 서로 다른 Murcko 골격은 265종이며 1위는 원래 4위였던 CHEMBL5005384다. 이 패널로 바꾸면 포기하는 예측 활성은 0.048 pIC₅₀다. 선별 기준을 바꾸지 않고 사후에 제시한 패널이다(그림 10)."],
                    ["그림 10의 ChEMBL 헴 경로 7개 효소×최종 후보 3개 = 21건 모두 E(근거 부족). FECH 기능 저하는 PPIX 축적 위험. 상류 효소 억제도 헴 생성을 저해할 수 있음. "
                     "이 문단은 관찰과 다음 측정 제안으로 닫는다: 후보별 FECH 활성, 적혈구 PPIX, 헴 측정을 제안한다. 근거에 없는 해석은 쓰지 않는다."],
                    ["사전에 확정한 등급 정의: A는 기능적 억제 IC₅₀ 또는 Ki의 양성값, B는 단일 농도 1차 양성, C는 비활성 명시, D는 Tanimoto 0.70 이상 유사체에 A 또는 B, E는 근거 부족. A와 B는 합치지 않는다.",
                     "별도 FECH 단독(PubChem+ChEMBL), 25,407개 분모 B 1·C 31·D 3·E 25,372. C는 시험 비활성, E는 자료 부족. 최종 3개 FECH E는 안전성 미확인."],
                    ["공개 학습 자료 305개와 학습 화학과의 거리 때문에 예측만으로 고활성을 보장할 수는 없다. 그래도 학습 유사도 하한 0.30, 고정 ADMET 다섯 조건, 비토퍼틴 비유사와 다른 골격, RAscore 0.999 이상(SCScore 3.87~4.46은 통과군 중·상위권)을 동시에 만족한 분자가 세 개이며, 이들을 1차 가설 검증 패널로 제안한다. 고정·중앙값 두 ADMET 기준 상위 3개의 교집합에 남은 분자는 CHEMBL4575765 하나이므로 최우선 측정 대상으로 적는다. 첫 측정은 CHEMBL4575765의 사람 GlyT1·GlyT2 흡수 IC₅₀다."]]
        section = draft["sections"][idx-1]
        area = folder / "sections" / f"{idx:02d}"
        layout_prompt = rule.get("print_layout")
        errors = []
        # Replaying an interrupted job preserves previously authenticated sections.
        if (area / "solar-response.json").is_file():
            recorded = json.loads(read(area / "solar-response.json"))
            if recorded["request_sha256"] != file_sha(area / "solar-request.json"):
                raise ValueError(f"Section {idx}: saved receipt differs")
            messages = json.loads(read(area / "solar-request.json"))["messages"]
            user_input = json.loads(messages[-1]["content"])
            try:
                saved_section = content_object(recorded["content"])
            except (TypeError, ValueError):
                saved_section = None
            matches_layout = not layout_prompt or (
                messages[0]["content"] == layout_prompt["system"]
                and user_input.get("요청") == layout_prompt["request"]
                and user_input.get("추가_검산", [])[:len(layout_prompt["checks"])] == layout_prompt["checks"]
            )
            errors = section_issues(idx, saved_section, rule["figs"], docking, validation,
                                    user_input.get("추가_검산", []))
            if (matches_layout and user_input.get("문단별_실험_노트") == rule["paragraph_notes"] and user_input.get("캡션별_도표내용") == rule["caption_notes"]
                    and (idx != 7 or user_input.get("도킹_원자료") == docking)
                    and (idx != 3 or user_input.get("선별_판단근거") == screening)
                    and user_input.get("주제") == section["heading"]
                    and not errors):
                return
        guide = ("너는 한국어 과학 보고서의 저자다. 검산된 관찰 메모로 완결된 본문을 새로 쓴다. "
                 "연구자의 선택과 판단이 드러나게 자연스럽게 써라. 그림에 있는 모든 수를 외우듯 나열할 필요는 없다. "
                 "분량과 문단 수는 추가_검산의 글자 수 지시를 따른다. 문장마다 새 사실 하나. 임상 및 후보 실측 여부에 유의한다. "
                 "반드시 JSON 한 개를 출력한다. heading, paragraphs(문단 배열), captions(캡션 문자열 배열)가 필요하다.")
        material = {
            # 자리표시자를 그대로 보내면 모델이 그 문자열을 제목으로 받아쓴다("5. 짧은 절 제목").
            # 그 문구 자체가 제출 게이트의 금지어이므로 기획 단계에서 정한 제목을 그대로 넘긴다.
            "heading_format":f"{idx}. 로 시작하는 짧은 제목. 이 절의 제목은 \"{draft['sections'][idx-1]['heading']}\"이다.",
            "figures":rule["figs"],
            "문단별_실험_노트":rule["paragraph_notes"],
            "캡션별_도표내용":rule["caption_notes"],
            "요청": ("문단별 실험 노트에는 문단 순서대로 사실만 있다. 각 묶음의 사실에서 가장 중요한 것을 뽑아 "
                  "학부생이 읽는 논문 문단 하나로 표현한다. 숫자와 분모, 통과 여부를 정확히 유지한다. "
                  "근거를 보탤 수 없는 주장이나 글쓰기 지시는 본문에 넣지 않는다. 모든 도표 번호를 해당 문단에서 자연스럽게 인용한다. "
                  "각 캡션은 캡션별 도표내용에서만 작성하며 '그림 N. ' 또는 '표 N. ' 뒤에 패널 구성이나 비교 축이 드러나는 "
                  "한 줄로 구체적으로 쓴다(36~90자, 길어도 110자. 그림 3의 순서 경고 문장은 예외)."),
        }
        if idx == 1:
            guide += ' 첫 절은 title을 포함한 JSON {"title":"전체 논문 제목","heading":"1. 첫 절 제목","paragraphs":[],"captions":[]}으로 출력한다. glycine과 heme만 첫 언급에 영문을 괄호 안에 쓴다(글리신(glycine), 헴(heme)). EPP·GlyT1·FECH·PPIX는 영문 풀이 없이 한글 풀네임(약어)만 쓴다.'
            material["첫_문단"] = first_paragraph_note or ("첫 문장에 반드시 CHEMBL4575765가 들어간다. 첫 문장은 EPP(적혈구생성 프로토포르피린증)에서 "
                                 "사람 글리신 수송체 1(GlyT1)을 억제할 첫 실험 후보로 "
                                 "CHEMBL4575765를 제시하는 데까지만 쓰고, 이유와 첫 검증 질문은 다음 문장에 나눈다. 질환과 표적의 짧은 풀이, 두 수송체의 후속 측정, "
                                 "RF 순위를 첫 문단에 담고 FECH는 넣지 않는다. "
                                 "고정 기준 2위, 중앙값 기준 1위, 두 상위 세 목록에 공동 포함된 유일한 분자. "
                                 "표 1에는 GlyT1 야생형과 FECH 변이의 구조 정보만 있다. 두 단백질을 비교하는 마지막 문단에서 표 1을 인용한다. "
                                 "각 문헌 [1] [2] [3]은 관련 문장 말미에 표기. title은 ChEMBL과 GlyT1 억제 후보 선별을 담은 짧은 전체 제목.")
        if idx == 7 and docking:
            material["도킹_원자료"] = docking
            if not validation:
                material["요청"] += (" 표 3의 8WFJ 0개는 F-1 대조검증 단계 수로 표현한다. 별도 탐색 자료가 있으면 "
                                  "기존 완료 수, 추가 목표, 전체 검증완료/전체 목표 및 고정 ADMET 최종 후보와의 겹침을 본문에 짧게 쓴다.")
        if idx == 3 and screening:
            material["선별_판단근거"] = screening
            material["근거의_사용"] = "0.30과 사후 5백분위 0.631의 의미를 구분한다. 물성 제한의 이유와 이를 뒷받침한 원저를 저자·연도로 연결한다."
            if validation:
                material["근거의_사용"] += (" 관련 문장에 Lipinski [3], Veber [4], Martin [5], Bemis·Murcko [6], Delaney [7], "
                                        "Sahigara [8], Swanson [9] 각각의 번호를 대괄호로 붙인다. "
                                        "ESOL 단독 미달 수와 제외된 기존 특허 활성체의 수를 밝힌다.")
        if idx == 7 and docking and "후속_도킹_선정근거" in docking:
            material["근거의_사용"] = ("도킹 원자료의 후속 도킹 선정근거로 67개가 편중된 이유, 대표성 확장, "
                                    "최종 후보·선발 조건·모델 불일치의 서로 다른 추가분과 고유 누계를 설명한다. "
                                    "구조 대표성의 한계를 활성 회수와 구분해 설명한다.")
            if validation:
                material["근거의_사용"] += " 35/40과 459/589를 같이 쓰고 추가 3·7·40개, 누적 629개를 구별한다."
        if validation and idx in (2, 5):
            guide += (" 이 절의 분량은 추가_검산에 적힌 글자 수를 따른다. 문단별 실험 노트의 필수 항목을 모두 담되 문단마다 3~4문장으로 압축한다."
                      " 앞 절에서 설명한 내용을 다시 요약하지 않는다.")
        if idx in (8, 9, 10):
            guide += " 이 절은 추가_검산에 적힌 글자 수로 핵심 수치와 한계를 해석한다. 문서별·분자별 근거와 한계를 구분한다."
            if idx == 8:
                material["구간별_실측"] = {k: v["intervals"] for k, v in validation.items()
                                         if isinstance(v, dict) and "intervals" in v and isinstance(v["intervals"], list)}
            if idx == 8:
                material["새_근거_사용"] = ("원래 모델 개발에서 보류된 보관 자료와 이번에 새로 감사한 특허를 분리한다. "
                    "기존 보관 측정값은 별도 확장 모형에 이미 쓰인 이력, 신규 특허는 Cioffi 계열 연구진과 개발 문헌 겹침을 밝힌다. "
                    "두 구간에 걸치는 단일 실험이 있는지 밝힌다. 공개 용해도는 조회한 8개 구조·두 자료의 범위에서만 해석한다.")
        if validation and idx in (3, 7, 8, 9, 10):
            guide = ("독자가 쉽게 읽는 한국어 연구 보고서를 쓴다. 다음 실험 메모를 주제별 문단으로 정리한다. "
                     "간결한 제목과 11pt에서 읽기 쉬운 문장으로 쓴다. 고유 명칭은 '비토퍼틴'으로 표기한다. "
                     "구현·집필 용어를 피하고, 후보의 실측되지 않은 효과는 미래형으로만 적는다. "
                     "분량은 추가_검산의 글자 수 지시를 따른다. 각각의 도표를 본문에서 번호로 한 번 인용한다. 형식은 단일 JSON 객체 "
                     '{"heading":"제목","paragraphs":["문단"],"captions":["도표 캡션"]}이다. 다른 출력은 넣지 않는다.')
        if validation:
            material["도판_작성_지침"] = caption_guidance(rule["figs"])
        # The broad draft supplies only the topic. The revised prose is authored from verified facts.
        material["주제"] = section["heading"]
        layout_checks = []
        if layout_prompt:
            guide = layout_prompt["system"]
            material["요청"] = layout_prompt["request"]
            layout_checks = layout_prompt["checks"]
        if len(rule["figs"]) > 1:
            layout_checks = [*layout_checks, "각 도표 번호를 본문에서 한 번 이상 인용한다. captions 배열은 다음 번호와 내용의 순서다: "
                             + " / ".join(f"{label}. {note}" for label, note in
                                          zip(rule["figs"], rule["caption_notes"], strict=True))]
        if validation:
            layout_checks = [*layout_checks, *(entry["instruction"] for entry in
                             reproduction_review().get(str(idx), []) if "instruction" in entry)]
        # SKILL.md에만 있던 용어·금칙 규칙과 제출 필수 토큰을 사용자 메시지로 함께 보낸다.
        if validation:
            material["용어_규칙"] = BODY_TERM_RULES
            if idx in SUBMISSION_TOKENS:
                layout_checks = [*layout_checks,
                                 "각 줄은 '대상(분자 ID·집단) | 지표명 | 수치'다. 각 수치·키워드의 표기(자릿수·쉼표·부호·단위)는 변형 없이 "
                                 "유지하되, 가운뎃점으로 이어 붙이지 말고 각각 주어와 서술어가 갖춰진 완결 문장 안에 풀어 쓴다. "
                                 "값이 다른 대상의 것으로 읽히지 않게 한 문장 안에 대상과 값을 함께 둔다:"
                                 + bullets(dict(SUBMISSION_FACTS[idx]).get(token, token) for token in SUBMISSION_TOKENS[idx])]
            if idx == 3:
                layout_checks = [*layout_checks,
                                 "자료·실행 환경을 한 구절로 밝힌다: ChEMBL 37 공개 스냅샷, Python 3.14.6, CPU 전용 실행. "
                                 "[9]는 ADMET-AI 원저이므로 고정 ADMET 문장에 붙이고 Chemprop에 붙이지 않는다. "
                                 "유사도 하한 0.30 대 사후 5백분위 0.631의 반사실과 0.35에서 최종 후보 전원 탈락, "
                                 "양성 대조군 종단 통과율(강력 억제제 0/121, 보관 실측 0/183, 비토퍼틴 0/1)을 중립적 사실로 적는다."]
            if idx == 8:
                layout_checks = [*layout_checks,
                                 "1문단에 '시험 MAE'와 '시험 오차'를 한 문장에 겹쳐 쓰지 않는다. 라벨 섞기 결과는 "
                                 "'라벨을 섞은 모델 500개 중 시험 MAE를 따라온 수는 두 모델 모두 0개(p = 0.002)다'로 한 번만 쓴다.",
                                 "첫 문장에 '선언된 사후 분석이며 후보 순위도 선별 기준도 다시 계산하지 않았다'를 넣는다. "
                                 "비토퍼틴 학습 최근접 유사도 0.519와 후보 0.306~0.329를 병기하고, "
                                 "후향 회수 AUROC 0.588을 500개 중 133개가 따라왔다(p = 0.267)를 "
                                 "시험 MAE 0/500(p = 0.002) 옆에 함께 적는다. 0.30 인접 두 구간([0.20, 0.30)·[0.30, 0.40))을 구별한다."]
            if idx == 9:
                layout_checks = [*layout_checks,
                                 "별도 FECH 단독 평가의 분모 25,407개는 RF 선별 통과 24,962개와 Chemprop 선별 통과 20,603개의 "
                                 "합집합이라고 같은 문장에 적는다. 그림 10은 뇌 노출 예측과 BBB < 0.8 대안 패널만 가리키며 "
                                 "헴 경로 오프타깃과 섞지 않는다. P-gp는 쓰지 않는다. "
                                 "헴 경로 21건이 모두 E 등급이라는 문단은 '이러한 결과는 ~를 의미한다' 같은 해석 없이, "
                                 "FECH 기능 저하와 상류 효소 억제 배경 두 문장과 후보별 FECH 활성·적혈구 PPIX·헴 측정 제안 한 문장으로 닫는다."]
            if idx == 10:
                layout_checks = [*layout_checks,
                                 "실제 제약이 2단계 유사도 창이었음을 적는다 — 손설계 분자 28개 중 6개가 "
                                 "TPSA 90~135와 SCScore ≤ 3.90을 동시에 만족하나 전원 2단계에서 탈락한다. "
                                 "개별 설계 분자의 ID와 물성값은 쓰지 않고 28개와 6개만 남긴다. "
                                 "SCScore ≤ 3.90은 ChEMBL 선별 통과군 24,962개의 75백분위이며, 실측 강력 억제제 121개의 "
                                 "SCScore 중앙값은 4.57이고 94개(77.7%)가 3.90을 넘고 비토퍼틴은 4.307이라고 적는다. "
                                 "마지막 문단은 2~3문장으로 닫는다: 공개 학습 자료 305개와 CPU 자원 제약을 포함한 통합 한계, "
                                 "본 결과는 공개 데이터 기반 계산 가설이며 임상적 안전성·효능 입증이나 처방 근거가 아니라는 것, "
                                 "1차 검증은 사람 GlyT1·GlyT2 흡수 IC₅₀와 용해도 실측이라는 것."]
        if validation:
            layout_checks = [*layout_checks, length_guidance(idx), (
                "이 절은 1절이다. 'Random Forest(RF)', 'EPP', 'GlyT1', 'FECH', 'PPIX'를 풀네임(약어) 형태로 각각 한 번만 쓰고 "
                "정의보다 앞에서 약어를 쓰지 않는다. 글리신(glycine)과 헴(heme)의 영문 병기도 한 번이다." if idx == 1
                else "Random Forest(RF), EPP, GlyT1, FECH, PPIX는 1절에서 정의했다. 이 절의 본문과 캡션에서는 약어만 쓴다.")]
            if idx == 5:
                layout_checks = [*layout_checks,
                                 "원자료 노트에 있으면 이중 ADMET 수치를 빠뜨리지 않는다: 같은 RF 선별 모집단의 Chemprop 정렬 순위 고정 243위·중앙값 309위, "
                                 "Chemprop 선별·정렬의 고정 668개 중 245위·중앙값 930개 중 421위, 사후 하한 0.32에서 고정·중앙값 양쪽 모두 탈락. "
                                 "분모 668개·930개는 선별 모집단 크기로 쓴다.",
                                 "이 절에서만 Ames 예측을 분자 ID를 주어로 한 별도 문장 두 개로 쓴다: CHEMBL4931612의 Ames 예측 0.497, "
                                 "CHEMBL4575765의 Ames 예측 0.098. '이 분자의'로 이어 쓰지 않는다."]
        corrections = list(errors)
        if rate_limited(area):
            sent = json.loads(json.loads(read(area / "solar-request.json"))["messages"][-1]["content"]).get("추가_검산", [])
            if sent[:len(layout_checks)] == layout_checks:
                corrections = sent[len(layout_checks):]
        # 필수 수치가 많은 절(3·8·9절)은 매 시도마다 다른 항목을 빠뜨려 3회로는 수렴하지 않는다.
        # 교정 지시는 시도마다 누적되므로 횟수를 늘리면 남은 항목만 좁혀 간다.
        # 빈 응답 재시도도 이 횟수를 함께 쓴다.
        attempt, empty_budget = 0, 4
        while attempt < MAX_ATTEMPTS[0]:
            attempt += 1
            if (area / "solar-request.json").exists():
                failed = area / f"previous-{attempt}-{file_sha(area / 'solar-request.json')[:10]}"
                previous = failed
                suffix = 1
                while failed.exists():
                    suffix += 1
                    failed = previous.with_name(f"{previous.name}-{suffix}")
                failed.mkdir()
                for filename in ("solar-request.json", "solar-response.json"):
                    old = area / filename
                    if old.is_file():
                        old.replace(failed / filename)
            req = {"model":primary_request["model"], "temperature":0, "messages":[
                  {"role":"system","content":guide},
                  {"role":"user","content":json.dumps({**material, "추가_검산":[*layout_checks, *corrections]},ensure_ascii=False)}]}
            if validation:
                req["response_format"] = {"type": "json_object"}
            receipt = call_solar(area, req, key, endpoint, service, reasoning_effort=reasoning_effort)
            try:
                authored = content_object(receipt["content"])
                errors = section_issues(idx, authored, rule["figs"], docking, validation,
                                        [*layout_checks, *corrections])
                errors = [*errors, *submission_gaps(idx, authored, validation)]
            except (ValueError, TypeError, KeyError, AttributeError, IndexError) as exc:
                # 빈 응답·형식 오류는 이 절만 다시 집필해 넘긴다. 여기서 예외가 새어 나가면
                # 다른 절이 모두 통과해도 실행 전체가 중단된다.
                errors = [f"JSON 형식 확인: {exc}"]
                if "비어 있습니다" in str(exc) and empty_budget:
                    # 추론만 하고 본문을 비운 응답은 집필 실패가 아니다. 재시도 횟수를 쓰지 않고 같은 요청으로 다시 받는다.
                    empty_budget -= 1
                    attempt -= 1
                    continue
            if not errors:
                return
            corrections.extend(error for error in errors if error not in corrections)
        raise ValueError(f"Section {idx} failed validation: {errors}")

    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(edit, enumerate(plan, 1)))
    if validation:
        # 초록은 절별 집필이 끝난 뒤에 쓴다. 1절 본문이 있어야 문장 중복을 피할 수 있다.
        # 총량 보정이 초록 길이까지 세므로 보정보다 먼저 쓰고, 1절이 바뀌면 다시 확인한다.
        def abstract():
            first = content_object(json.loads(read(folder / "sections/01/solar-response.json"))["content"])
            author_abstract(folder, primary_request["model"], "\n".join(first["paragraphs"]),
                            key, endpoint, service, reasoning_effort)
            return content_object(json.loads(read(folder / "abstract/solar-response.json"))["content"])["abstract"]

        compress_total(folder, plan, edit, len(abstract().strip()))
        abstract()
    completion = {
        "primary_request_sha256": primary["request_sha256"], "review_plan_sha256":file_sha(review_file),
        "sections":[{"path":f"sections/{n:02d}", "response_sha256":file_sha(folder/f"sections/{n:02d}/solar-response.json")}
                    for n in range(1,len(plan)+1)]}
    if validation:
        completion["abstract_response_sha256"] = file_sha(folder / "abstract/solar-response.json")
    save(folder / "section-completion.json", completion)


def compress_total(folder, plan, edit, abstract_chars=0):
    """본문 합계가 예산을 넘으면 목표보다 가장 길어진 절을 좁힌 상한으로 다시 쓴다. 사람이 고치는 단계가 아니라 같은 실행 안의 재집필이다.

    다시 쓴 응답이 검사를 통과하지 못하면 원래 응답으로 되돌린다."""
    def length(n):
        saved = json.loads(read(folder / f"sections/{n:02d}/solar-response.json"))
        return sum(len(p) for p in content_object(saved["content"])["paragraphs"])

    lengths = {n: length(n) for n in range(1, len(plan) + 1)}
    tried = set()
    log = []
    while abstract_chars + sum(lengths.values()) > BODY_BUDGET:
        pending = {n: lengths[n] - SECTION_TARGET[n] for n in lengths if n not in tried
                   and lengths[n] > SECTION_TARGET[n] * 1.03}
        if not pending or len(tried) >= COMPRESS_SECTIONS:
            break
        n = max(pending, key=pending.get)
        tried.add(n)
        area = folder / "sections" / f"{n:02d}"
        backup = folder / "sections" / f"{n:02d}-총량보정전"
        backup.mkdir(exist_ok=True)
        for name in ("solar-request.json", "solar-response.json"):
            shutil.copy2(area / name, backup / name)
        # 목표의 +3%는 필수 수치가 많은 절에서 닿지 못한다. 지금 길이의 8% 감축을 현실적인 상한으로 삼는다.
        HI_OVERRIDE[n] = max(round(SECTION_TARGET[n] * 1.03), round(lengths[n] * 0.92))
        MAX_ATTEMPTS[0] = COMPRESS_ATTEMPTS
        before = lengths[n]
        try:
            edit((n, plan[n - 1]))
            outcome = "재집필 채택"
        except ValueError:
            for name in ("solar-request.json", "solar-response.json"):
                shutil.copy2(backup / name, area / name)
            outcome = "검사 실패로 원래 응답 유지"
        except RuntimeError:
            # 요청 한도 등으로 중단되면 원래 응답을 되돌려 놓고 finish가 이어받게 한다.
            for name in ("solar-request.json", "solar-response.json"):
                shutil.copy2(backup / name, area / name)
            raise
        finally:
            HI_OVERRIDE.pop(n, None)
            MAX_ATTEMPTS[0] = 8
        lengths[n] = length(n)
        log.append({"section": n, "before": before, "after": lengths[n], "outcome": outcome})
        print(f"총량 보정 {n}절: {before}자 -> {lengths[n]}자 ({outcome}), 합계(초록 포함) {abstract_chars + sum(lengths.values())}자", flush=True)
    save(folder / "length-compression.json", {"budget": BODY_BUDGET, "abstract_chars": abstract_chars,
                                             "final_total": abstract_chars + sum(lengths.values()), "steps": log})


def final_sections(folder, written, receipt):
    handoff = json.loads(read(folder / "section-completion.json"))
    if handoff["primary_request_sha256"] != receipt["request_sha256"] or len(handoff["sections"]) != len(written["sections"]):
        raise ValueError("Section list does not match initial fresh request")
    output = []
    for index, item in enumerate(handoff["sections"],1):
        if item["path"] != f"sections/{index:02d}":
            raise ValueError("Unexpected section directory")
        area = folder / item["path"]
        response = json.loads(read(area / "solar-response.json"))
        if (response["request_sha256"] != file_sha(area / "solar-request.json")
                or item["response_sha256"] != file_sha(area / "solar-response.json")
                or response["model"] != receipt["model"] or response["finish_reason"] != "stop"):
            raise ValueError(f"Section {index} has inconsistent Solar provenance")
        section = content_object(response["content"])
        if index == 1:
            written["title"] = section.pop("title")
        output.append({key:section[key] for key in ("heading","paragraphs","captions")})
    written["sections"] = output
    area = folder / "abstract"
    if "abstract_response_sha256" in handoff:
        response = json.loads(read(area / "solar-response.json"))
        if (response["request_sha256"] != file_sha(area / "solar-request.json")
                or handoff["abstract_response_sha256"] != file_sha(area / "solar-response.json")
                or response["model"] != receipt["model"] or response["finish_reason"] != "stop"):
            raise ValueError("초록의 Solar 기록이 일치하지 않습니다")
        written["abstract"] = content_object(response["content"])["abstract"].strip()



def unpack_response(folder):
    receipt = json.loads(read(folder / "solar-response.json"))
    if receipt["request_sha256"] != hashlib.sha256((folder / "solar-request.json").read_bytes()).hexdigest():
        raise ValueError("저장한 집필 요청의 해시가 응답 기록과 다릅니다.")
    authored = content_object(receipt["content"])
    if "assembly" in receipt:
        assembly = receipt["assembly"]
        written = assembly["previous_manuscript"]
        display = assembly["exhibits_and_refs"]
        if set(authored) != set(assembly["corrected_slots"]):
            raise ValueError("교정한 문단 목록이 요청과 다릅니다.")
        for slot, paragraph in authored.items():
            if slot in ("title", "abstract"):
                if not isinstance(paragraph, str) or not paragraph.strip():
                    raise ValueError(f"교정한 {slot}이 비었습니다.")
                written[slot] = paragraph
                continue
            page, field = slot.split(":")
            section = written["sections"][int(page) - 1]
            if field == "paragraphs":
                if not isinstance(paragraph, list) or not paragraph or not all(isinstance(p, str) and p.strip() for p in paragraph):
                    raise ValueError(f"교정된 본문에는 문단 배열이 필요합니다: {slot}")
                section["paragraphs"] = paragraph
                continue
            if isinstance(paragraph, dict):
                # Solar sometimes answers each evidence field separately. Keep its
                # complete lead sentence per finding. '분석' names the section.
                sentences = []
                for label, statement in paragraph.items():
                    if label == "분석":
                        continue
                    if not isinstance(statement, str) or not statement.strip():
                        raise ValueError(f"비어 있는 근거별 문장: {slot}/{label}")
                    sentences.append(re.split(r"(?<=[.!?])\s+", statement.strip(), maxsplit=1)[0])
                paragraph = " ".join(sentences)
            if not isinstance(paragraph, str) or not paragraph.strip():
                raise ValueError(f"비어 있는 교정 결과: {slot}")
            if field.startswith("caption."):
                section["captions"][int(field.split(".")[1])] = paragraph
            elif field in ("caption", "heading"):
                section[field] = paragraph
            elif int(field) == len(section["paragraphs"]):
                section["paragraphs"].append(paragraph)
            else:
                section["paragraphs"][int(field)] = paragraph
    else:
        written = authored
        if (folder / "section-completion.json").is_file():
            final_sections(folder, written, receipt)
        elif (folder / "section-start.json").is_file() or (folder / "sections").is_dir():
            raise ValueError("절별 집필이 완료되지 않았습니다. 같은 기록 폴더로 finish를 실행하세요.")
        payload = json.loads(read(folder / "solar-request.json"))
        display = json.loads(payload["messages"][-1]["content"].rsplit("\n쪽 순서대로 삽입할 표·그림과 참고문헌:\n", 1)[1])
    layout, refs, *saved_options = display
    # Six-section editions made before layout options placed their references on page one.
    legacy_options = {"references_after_section": 1} if all(isinstance(ex, list) for ex in layout) else {}
    options = saved_options[0] if saved_options else legacy_options
    return receipt, written, apply_height_budget(layout), refs, options


def typeset(folder, docx):
    receipt, written, layout, refs, options = unpack_response(folder)
    written["authoring_model"] = f"Solar Pro 4 ({receipt['model']}, {receipt.get('provider', 'AIMy')})"
    sections = written["sections"]
    if len(sections) != len(layout):
        raise ValueError(f"Solar 응답의 {len(sections)}절과 요청한 {len(layout)}절이 일치하지 않습니다.")
    # Reuse the exact cited assets and numeric tables sent to this generation.
    for section, exhibit in zip(sections, layout, strict=True):
        if isinstance(exhibit, list):
            captions = section.pop("captions")
            if not isinstance(captions, list) or len(captions) != len(exhibit):
                raise ValueError(f"본문 도표와 캡션 수가 다릅니다: {section['heading']}")
            for item, caption in zip(exhibit, captions, strict=True):
                display = next(iter(item.values()))
                display["caption"] = caption
                closing = display.pop("closing_page", None)
                if closing and len(section["paragraphs"]) == closing["paragraph_index"] + 2:
                    section["closing_page"] = closing
            section["exhibits"] = exhibit
            continue
        kind, item = next(iter(exhibit.items()))
        item["caption"] = section.pop("caption")
        section[kind] = item
    written["references"] = refs
    written.update(options)
    manuscript = folder / "manuscript.json"
    save(manuscript, written)
    subprocess.run([sys.executable, "-X", "utf8", str(SKILL / "scripts/render_docx.py"),
                    str(manuscript), str(docx)], cwd=ROOT, check=True)


def export_pdf(docx, pdf):
    if pdf.suffix.lower() != ".pdf":
        raise ValueError("PDF 출력 파일은 .pdf 확장자가 필요합니다.")
    pdf.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=pdf.parent) as work:
        output = Path(work) / docx.with_suffix(".pdf").name
        if os.name == "nt":
            import win32com.client
            word = win32com.client.DispatchEx("Word.Application")
            word.Visible = False
            word.DisplayAlerts = 0
            try:
                document = word.Documents.Open(str(docx), ReadOnly=True, AddToRecentFiles=False, Visible=False)
                try:
                    document.ExportAsFixedFormat(str(output), 17)
                finally:
                    document.Close(False)
            finally:
                word.Quit()
        else:
            office = shutil.which("soffice") or shutil.which("libreoffice")
            if not office:
                raise ValueError("PDF 생성에는 LibreOffice가 필요합니다.")
            profile = (Path(work) / "profile").as_uri()
            subprocess.run([office, f"-env:UserInstallation={profile}", "--headless", "--convert-to", "pdf",
                            "--outdir", work, str(docx)], check=True)
        if not output.is_file() or not output.read_bytes().startswith(b"%PDF-"):
            raise ValueError("내보낸 PDF가 비어 있거나 PDF 형식이 아닙니다.")
        output.replace(pdf)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("auto", "generate", "finish", "render"))
    parser.add_argument("--records", type=Path, help="작성 기록 폴더 (auto 외에는 필수, 최종 제출 기록 폴더는 지정 불가). auto(키 보유 시) 기본값은 새 타임스탬프 폴더")
    parser.add_argument("--docx", type=Path, default=ROOT / "report/재현본.docx",
                        help="조판한 DOCX 출력 경로 (기본값: report/재현본.docx, 최종 제출본 덮어쓰기 방지)")
    parser.add_argument("--pdf", type=Path, help="조판한 DOCX를 열어 PDF로도 내보낼 경로 (예: report/재현본.pdf; auto는 생략 시 --docx와 같은 이름의 .pdf)")
    parser.add_argument("--feedback", type=Path)
    parser.add_argument("--provider", choices=("aimy", "upstage"), default=None,
                        help="API 공급자 (generate/finish 기본값: aimy, auto는 UPSTAGE_API_KEY 우선 자동 감지)")
    parser.add_argument("--reasoning-effort", choices=REASONING_EFFORT_CHOICES, default=REASONING_EFFORT,
                        help="추론 강도 (기본값: max, off 지정 시 요청에서 생략)")
    parser.add_argument("--key-env", help="선택한 서비스의 API 키를 보관한 환경 변수 이름")
    parser.add_argument("--base", type=Path, help="검토를 마친 전체 집필 응답으로부터 지정한 문단만 다시 집필")
    args = parser.parse_args()
    action = args.action
    if action == "auto":
        detected_provider, detected_env = resolve_auto_mode(args.provider, args.key_env)
        if args.pdf is None:
            args.pdf = args.docx.with_suffix(".pdf")
        if detected_provider:
            action = "generate"
            args.provider = detected_provider
            args.key_env = detected_env
            if args.records is None:
                args.records = fresh_records_dir()
            print(f"[auto] API 키({detected_env}) 감지 → {detected_provider} solar-pro4 클린 런 실행 (기록 폴더: {args.records})", flush=True)
        else:
            sys.exit("API 키가 없어 자동 생성을 중단합니다. 에이전트가 SKILL.md와 원자료로 새 원고 JSON을 작성한 뒤 render_docx.py로 조판하세요.")
    elif args.provider is None:
        args.provider = "aimy"
    if args.records is None:
        parser.error("--records로 작업 기록 폴더를 지정하세요. render도 그 폴더의 manuscript.json을 다시 씁니다.")
    if args.records.exists() and SUBMITTED_RECORDS.exists() and args.records.samefile(SUBMITTED_RECORDS):
        parser.error("최종 제출 기록 폴더의 manuscript.json은 덮어쓰지 않습니다. 기록을 다른 폴더에 복사해 --records로 지정하세요.")
    if action == "generate":
        generate(args.records, args.feedback, args.base, args.provider, args.key_env,
                 reasoning_effort=args.reasoning_effort)
    if action in ("generate", "finish") and not args.base:
        review_sections(args.records, args.provider, args.key_env,
                        reasoning_effort=args.reasoning_effort)
    typeset(args.records.resolve(), args.docx.resolve())
    if args.pdf:
        export_pdf(args.docx.resolve(), args.pdf.resolve())
