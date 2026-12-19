"""제출본 품질 게이트: 형식·금지어·필수 내용 11건·쪽수. 원고를 수정하지 않고 검사만 한다."""
import argparse
import json
import re
from pathlib import Path

# skill/epp-glyt1-report/scripts/ 에 있으므로 저장소 루트는 네 단계 위다.
# 검사 대상은 반드시 명시한다. 새 원고를 쓰고도 기존 제출본의 통과 결과를 받는 일을 막는다.
parser = argparse.ArgumentParser(description=__doc__)
target = parser.add_mutually_exclusive_group()
target.add_argument("root", nargs="?", help="검사할 원고가 든 루트 경로 (새 원고는 임시 사본 루트)")
target.add_argument("--submission", action="store_true", help="이 저장소의 기존 제출본을 검사")
args = parser.parse_args()
if not (args.root or args.submission):
    parser.error("검사 대상이 없습니다. 새 원고는 사본 루트 경로를, 기존 제출본은 --submission을 지정하세요.")
ROOT = Path(__file__).resolve().parents[3] if args.submission else Path(args.root).resolve()
print(f"검사 대상: {ROOT / 'report'}")
MAN = ROOT / "report/manuscript.json"
PDF = ROOT / "report/EPP_GlyT1_가상스크리닝_보고서.pdf"
DOCX = ROOT / "report/EPP_GlyT1_가상스크리닝_보고서.docx"

man = json.loads(MAN.read_text(encoding="utf-8"))
sections = man["sections"]
prose_parts = [man.get("title", ""), man.get("abstract", "")]
for s in sections:
    prose_parts.append(s["heading"])
    prose_parts.extend(s["paragraphs"])
    for ex in s.get("exhibits", []):
        for item in ex.values():
            prose_parts.append(item.get("caption", ""))
    for key in ("figure", "table"):
        if key in s:
            prose_parts.append(s[key].get("caption", ""))
prose = "\n".join(prose_parts)
body = "\n".join(p for s in sections for p in s["paragraphs"])

fails, notes = [], []


def check(ok, label, detail=""):
    (notes if ok else fails).append(f"{'PASS' if ok else 'FAIL'} · {label}{(' · ' + detail) if detail else ''}")


# 1. 형식·분량
check(len(sections) == 10, "1~10절", f"{len(sections)}절")
figs = sum(1 for s in sections for ex in s.get("exhibits", []) for k in ex if k == "figure") + \
       sum(1 for s in sections if "figure" in s)
tabs = sum(1 for s in sections for ex in s.get("exhibits", []) for k in ex if k == "table") + \
       sum(1 for s in sections if "table" in s)
check(figs == 11, "그림 11장", f"{figs}장")
check(tabs == 4, "표 4개", f"{tabs}개")
refs = man.get("references", [])
check(len(refs) == 9 and all(f"[{n}]" in refs[n - 1] for n in range(1, 10)), "참고문헌 [1]~[9]", f"{len(refs)}건")
cited = [f"그림 {n}" for n in range(1, 12)] + [f"표 {n}" for n in range(1, 5)]
missing_cite = [c for c in cited if c not in body]
check(not missing_cite, "본문에서 모든 도표 인용", ",".join(missing_cite))

if PDF.is_file():
    import pypdf
    pages = len(pypdf.PdfReader(str(PDF)).pages)
    check(pages <= 20, "PDF 쪽수 20쪽 이하 (권장 13~14쪽)", f"{pages}쪽")
else:
    check(False, "PDF 존재")

# 본문 11pt 문단(초록 포함)의 글자 수 — 상한을 넘으면 권장 쪽수를 지킬 수 없다.
# 글자 수는 문단 사이 줄바꿈을 세지 않는다(SKILL.md의 계수 명령과 같은 기준). 줄바꿈을 세면 문단 수만큼 더 나온다.
body_chars = sum(len(p) for s in sections for p in s["paragraphs"]) + len(man.get("abstract", ""))
check(body_chars <= 14500, "본문 11pt 글자 수 14,500자 이하 (목표 12,800~14,500, 줄바꿈 제외)", f"{body_chars}자")

if DOCX.is_file():
    import docx
    sizes = {st.name: st.font.size.pt for st in docx.Document(str(DOCX)).styles
             if st.name in ("Normal",) and st.font.size}
    check(sizes.get("Normal") == 11, "본문 11pt", str(sizes))
else:
    check(False, "DOCX 존재")

# 1b. 9pt 미만 글자 0자 — 도표 아래 «원자료» 줄까지 포함해 문서 전체를 본다.
if PDF.is_file():
    try:
        import pymupdf as _fitz
    except ImportError:
        notes.append("글자 크기 검사 건너뜀 (pymupdf 없음)")
    else:
        tiny = 0
        with _fitz.open(str(PDF)) as document:
            for page in document:
                for chunk in page.get_text("dict")["blocks"]:
                    for line in chunk.get("lines", []):
                        for span in line["spans"]:
                            if round(span["size"], 1) < 9:
                                tiny += len(span["text"].replace(" ", ""))
        check(tiny == 0, "9pt 미만 텍스트 0자", f"{tiny}자")

# 2. 금지어·누출 0건
banned = {
    "동결": r"동결",
    "씨앗": r"씨앗",
    "시드": r"시드",
    "랜덤 포레스트": r"랜덤\s*포레스트",
    "파레토": r"파레토",
    "한글 트랙": r"트랙",
    "활성 의견": r"활성\s*의견",
    "메타 지시문(짧은 절 제목)": r"짧은 절 제목",
    "메타 지시문(이 절에 들어간다)": r"이 절에 들어간다",
    "메타 지시문(원문/교정)": r"지시한 부분 외에는|출력 값은",
    # 집필 지시문이 본문 문장으로 새어 나온 사례가 실제로 있었다(10절 4문단).
    # 독자에게 내리는 현재형 지시문과 자기지시 표현을 모두 막는다.
    "집필 지시문(쓰지 않는다)": r"쓰지 않는다",
    "집필 지시문(기재하지 않는다)": r"기재하지 않는다",
    "집필 지시문(언급하지 않는다)": r"언급하지 않는다",
    "자기지시(이 문단은)": r"이 문단은",
    "내부 파일명": r"\b0\d[a-z]?_[가-힣A-Za-z]|\.png|\.csv|\.json|\.gz",
    "내부 경로": r"experiment/|report/|skill/",
    "임시 기호 [L1]~[L7]": r"\[L[1-7]\]",
    "내부 실험 태그": r"W13 재분석|ro5_cap3",
}
for label, pattern in banned.items():
    hits = re.findall(pattern, prose)
    check(not hits, f"금지어 0건: {label}", f"{len(hits)}건 {hits[:3]}")

# 2b. 도판 내부 글자의 금지어 0건 — 본문·캡션만 보면 그림 안쪽을 놓친다.
figure_banned = {k: v for k, v in banned.items()
                 if k in ("씨앗", "시드", "랜덤 포레스트", "파레토", "한글 트랙")}
try:
    import pymupdf
except ImportError:
    notes.append("도판 금지어 검사 건너뜀 (pymupdf 없음)")
else:
    targets = []
    for s in sections:
        for ex in s.get("exhibits", []):
            fig = ex.get("figure")
            if fig:
                targets.append(ROOT / fig["path"])
    targets += sorted((ROOT / "report/그림").glob("*.png"))
    dirty = []
    for png in targets:
        pdf = png.with_suffix(".pdf")
        if not pdf.is_file():
            continue
        drawn = "".join(pg.get_text() for pg in pymupdf.open(pdf))
        drawn = re.sub(r"\s+", " ", drawn)
        for label, pattern in figure_banned.items():
            if re.search(pattern, drawn):
                dirty.append(f"{pdf.name}:{label}")
    check(not dirty, "도판 내부 금지어 0건", f"{len(dirty)}건 {dirty[:3]}")

s10 = "\n".join(sections[9]["paragraphs"])
check(not re.search(r"(대표|LO_T1_0640|LO_T2_0813)[^.]{0,40}후보", s10)
      and "대표 후보" not in s10, "10절 파레토 대표를 '후보'로 부르지 않음")

# 3. 필수 내용 11건 (기존 6건 + 이번 보완 3건)
s2 = "\n".join(sections[1]["paragraphs"])
s3 = "\n".join(sections[2]["paragraphs"])
s5 = "\n".join(sections[4]["paragraphs"])
s7 = "\n".join(sections[6]["paragraphs"])
s8 = "\n".join(sections[7]["paragraphs"])
s9 = "\n".join(sections[8]["paragraphs"])
required = [
    ("2절 앙상블·SAscore·CPU", s2, ["1.021", "0.826", "0.00", "SAscore", "2.33", "16,886", "6,338"]),
    ("3절 996개·97.4%·6.798", s3, ["996", "97.4", "6.798"]),
    ("5절 코어·Murcko·물성·포켓", s5, ["Murcko", "TPSA", "SCScore", "17"]),
    ("7절 표 3 6행", s7, ["629", "579", "459", "589", "35"]),
    ("8절 학습 곡선·비트 기여도", s8, ["0.746", "0.730", "0.776", "84.6", "90.2"]),
    ("9·10절 대안 패널·TPSA 병목·포켓 기하", s9 + "\n" + s10, ["317", "265", "0.048", "876", "29", "378", "215", "11", "15/17", "17/17"]),
    ("보완1 · 2절 라벨 섞기 42/500 p=0.086", s2, ["42", "500", "0.086", "0.781"]),
    ("보완2 · 8절 사후분석 선언·비토퍼틴 0.519·AUROC 0.588 133/500", s8,
     ["사후", "0.519", "0.306", "0.329", "0.588", "133", "0.267"]),
    ("보완3 · 9절 분모 25,407 = 24,962 ∪ 20,603", s9, ["25,407", "24,962", "20,603", "합집합"]),
    # 10절 진단 2건: 실제 제약이 2단계였다는 것과 4단계 관문의 모집단.
    # 24,962는 SCScore 75백분위의 모집단이다 — 고정 ADMET 패널 996개와 섞이면 안 된다.
    ("보완4 · 10절 실제 제약 2단계 · 손설계 28개 중 6개", s10, ["28", "6", "2단계"]),
    ("보완5 · 10절 4단계 관문 모집단 24,962 · 중앙값 4.57 · 77.7%", s10,
     ["24,962", "75백분위", "4.57", "77.7", "121", "4.307"]),
]
for label, text, tokens in required:
    missing = [t for t in tokens if t not in text]
    check(not missing, f"필수 내용: {label}", "누락 " + ",".join(missing))

first8 = sections[7]["paragraphs"][0].split(".")[0]
check(re.search(r"사후", first8) is not None, "8절 첫 문장에 사후 분석 선언", first8[:60])

# 4. 학술 완결성 3요소 — 요약 · 3절 자료·실행 환경 메타데이터 · 10절 마감
abstract = man.get("abstract", "")
check(isinstance(abstract, str) and 250 <= len(abstract) <= 350, "초록 250~350자", f"{len(abstract)}자")
check(len(re.split(r"(?<=다[.])\s+", abstract.strip())) in (3, 4), "초록 3~4문장",
      str(len(re.split(r"(?<=다[.])\s+", abstract.strip()))))
s1 = "\n".join(sections[0]["paragraphs"])
overlap = [sentence for sentence in re.split(r"(?<=다[.])\s+", abstract.strip()) if sentence and sentence in s1]
check(not overlap, "초록과 1절 문장 중복 없음", str(overlap[:1]))
check(all(token in s3 for token in ("ChEMBL 37", "Python 3.14.6", "CPU")), "3절 자료·실행 환경 메타데이터")
closing = sections[9]["paragraphs"][-1]
check(all(token in closing for token in ("계산 가설", "처방", "IC₅₀", "용해도")), "10절 비임상·안전성 범위 마감")
check(all(token in closing for token in ("305", "CPU")), "10절 통합 한계 요약")

# 5. 역검사 — 제목 직후의 재현성 선언줄은 더 이상 넣지 않는다.
if PDF.is_file():
    first = re.sub(r"\s+", " ", pypdf.PdfReader(str(PDF)).pages[0].extract_text())
    leftover = [token for token in ("생성 모델 solar-pro4-260806", "참조 스킬 skill/epp-glyt1-report/SKILL.md",
                                    "사람이 수정하지 않았다") if token in first]
    check(not leftover, "제목 직후 재현성 선언줄 없음", ",".join(leftover))

# 6. 값-주어 결합·약어 정의·가운뎃점 나열 — 주어를 바꿔 적으면 반대 뜻이 되는 값과 문서 전체 약어 규칙을 본다.
REFERENCES = Path(__file__).resolve().parents[1] / "references"
# 동결 제출본은 이 수치를 싣기 전 판이다. --submission에서 수치가 아예 없을 때만 WARN으로 두고,
# 수치가 있는데 주어가 빠졌거나 새 원고(root 지정)를 검사할 때는 그대로 FAIL이다.
BASELINE_ABSENT = {("CHEMBL4575765", "0.098")}
baseline_warns = 0
for rule in json.loads((REFERENCES / "value_bindings.json").read_text(encoding="utf-8"))["bindings"]:
    text = "\n".join(sections[rule["section"] - 1]["paragraphs"])
    hits = [part for part in re.split(r"(?<=[.!?])\s+|\n", text)
            if re.search(r"(?<![\d.,])" + re.escape(rule["value"]) + r"(?!\d)", part)]
    bad = [part for part in hits if rule["subject"] not in part]
    if args.submission and not hits and (rule["subject"], rule["value"]) in BASELINE_ABSENT:
        notes.append(f"WARN · 값-주어 결합: {rule['label']} · 0문장 · 동결 제출본 기준선 예외")
        baseline_warns += 1
        continue
    check(bool(hits) and not bad, f"값-주어 결합: {rule['label']}", f"{len(hits)}문장" + (f" · 주어 누락 {bad[0][:40]}" if bad else ""))

rf_total = len(re.findall(r"Random\s*Forest", prose))
check(rf_total == 1 and "Random Forest(RF)" in "\n".join(sections[0]["paragraphs"]),
      "Random Forest(RF) 병기는 1절 본문 1회", f"{rf_total}회")
check(not re.search(r"Random\s*Forest|(?<![A-Za-z])RF(?![A-Za-z])", abstract), "초록에 Random Forest·RF 없음")
# (a) 체크리스트식 가운뎃점 나열 — 본문·캡션·초록과 docx 전체를 본다. 그림·표 아래 «원자료» 줄(`원자료  경로 · 경로`)의 '·'는
# 정상 구분자이므로 제외한다(render_docx.py의 source_line이 넣는 줄).
CHAIN = r"[^\s·]+(?:\s*·\s*[^\s·]+){2,}"


def listing_chains(text):
    return [m.group() for m in re.finditer(CHAIN, text)
            if re.search(r"\s·|·\s", m.group()) and len(m.group().split("·")) >= 3]  # hERG·Ames·DILI처럼 붙여 쓴 병렬 표기는 제외


docx_lines = []
if DOCX.is_file():
    import docx as _docx
    document = _docx.Document(str(DOCX))
    docx_lines = [p_.text for p_ in document.paragraphs] + [c.text for t_ in document.tables for r_ in t_.rows for c in r_.cells]
docx_prose = [line for line in docx_lines if not line.startswith("원자료") and "experiment/" not in line]
chains = listing_chains(prose) + [c for line in docx_prose for c in listing_chains(line)]
check(not chains, "(a) 체크리스트식 가운뎃점 나열 0건(원자료 줄 제외)", f"{len(chains)}건 {chains[:2]}")

# (b) docx 전체의 Random Forest 풀네임도 1회
docx_text = "\n".join(docx_lines)
check(len(re.findall(r"Random\s*Forest", docx_text)) == 1, "(b) docx의 Random Forest 풀네임 1회")

# (e) 총량·문단 수와 절별 분포
total_chars = body_chars  # 위 상한 검사와 같은 집계(초록 포함, 줄바꿈 제외)
check(12800 <= total_chars <= 14500, "(e) 본문 11pt 글자 수 목표 12,800~14,500자(초록 포함, 줄바꿈 제외)", f"{total_chars}자")
notes.append("참고 · 절별 글자/문단 " + " ".join(f"{i}절 {sum(map(len, s_['paragraphs']))}/{len(s_['paragraphs'])}"
                                              for i, s_ in enumerate(sections, 1))
             + f" · 초록 {len(abstract)}자 · 문단 합계 {sum(len(s_['paragraphs']) for s_ in sections)}개")

# 권장(advisory) — 알리기만 하고 실패 건수·종료 코드에는 넣지 않는다. 표 셀까지 보도록 원고와 docx를 함께 본다.
warnings = []
typo = [line for line in (prose.split("\n") + docx_lines) if "수용도" in line]
if typo:
    warnings.append(f"WARN · '수용도' 오기 의심('수용해도'로 쓴다) · {len(set(typo))}곳 · …{typo[0][max(0, typo[0].find('수용도') - 25):typo[0].find('수용도') + 25]}…")
meta = [f"{i}절" for i, s_ in enumerate(sections, 1) for p_ in s_["paragraphs"] for _ in re.findall(r"이 비교는", p_)]
if meta:
    warnings.append(f"WARN · '이 비교는' 메타 설명 {len(meta)}건({', '.join(dict.fromkeys(meta))}) · 사실 전달에 필요한 문장만 남긴다")

# 권장 안내(하드 게이트 아님): 분량 과포화, 이중 ADMET 수치, 문체 세 가지.
if body_chars > 13800:
    warnings.append(f"WARN · 본문 {body_chars}자(초록 포함) — 13,800자를 넘으면 권장 13~14쪽을 지키기 어렵다 · 3·5·8·10절을 목표 +10% 안으로 줄인다")
if PDF.is_file() and pages > 14:
    warnings.append(f"WARN · {pages}쪽 — 권장 13~14쪽을 넘었다(하드 상한은 20쪽)")
s5_text = "\n".join(sections[4]["paragraphs"])
lost = [t for t in ("309", "421", "668", "930", "0.32") if not re.search(r"(?<![\d.])" + re.escape(t) + r"(?!\d)", s5_text)]
if lost:
    warnings.append(f"WARN · 5절 이중 ADMET 수치 누락 {','.join(lost)} · 중앙값 기준 Chemprop 순위(309·421위), 선별 모집단(668·930개), 사후 하한 0.32 양쪽 탈락을 남긴다")
double = [m.group()[:50] for p_ in sections[3]["paragraphs"] for m in re.finditer(r"이유는[^.!?]{0,150}때문이다", p_)]
if double:
    warnings.append(f"WARN · 4절 이중 이유 {len(double)}건('…이유는 …때문이다') · …{double[0]}…")
awkward = [m.group()[:50] for p_ in sections[4]["paragraphs"]
           for m in re.finditer(r"(?<!\d)24[35](?:와|과)\s*24[35]는[^.!?]*|[^.!?]*함께\s*적어야\s*한다", p_)]
if awkward:
    warnings.append(f"WARN · 5절 비교 문장 어색 {len(awkward)}건 · …{awkward[0].strip()}… · 두 값을 바로 대비해 쓴다")
confirmed = [m.group() for p_ in sections[9]["paragraphs"] for m in re.finditer(r"[^.!?]*확인했다", p_)]
if confirmed:
    warnings.append(f"WARN · 10절 '확인했다' {len(confirmed)}건 · …{confirmed[0].strip()[-40:]} · 실측이 없는 절이므로 값이 나온 단계·표를 주어로 쓴다")

captions = [item.get("caption", "") for s_ in sections for ex in s_.get("exhibits", []) for item in ex.values()]
captions += [s_[k].get("caption", "") for s_ in sections for k in ("figure", "table") if k in s_]
long_captions = [c for c in captions if len(c) > 130 and not c.startswith("그림 3.")]
if long_captions:
    warnings.append(f"WARN · 130자 넘는 캡션 {len(long_captions)}개 · {long_captions[0][:30]}… · 36~90자를 권장한다")
for label, pattern, text in (
    ("편집 과정·인용 지침·없는 시각 요소 노출", r"값만 남겨|범위로 줄였|원저를 인용하지 않|이 문단에서만|좌표축(?:은|이)? ?없", prose),
    ("명사구로 끝난 문장", r"(?:감소|증가|통과|미달) ?(?:\[\d\])?\.(?=\s|$)", body),
    ("265를 '골격 기반' 분자 수로 적음", r"265개(?:가|는)? ?골격 ?기반", prose),
    ("0.306~0.329를 하한·상한으로 적음", r"(?:하한|상한)(?:은|는|이)? ?0\.3(?:06|29)", prose),
):
    hit = re.search(pattern, text)
    if hit:
        warnings.append(f"WARN · {label} · …{text[max(0, hit.start() - 20):hit.end() + 10]}…".replace("\n", " "))
if any(c.startswith("표 3") and "629" not in c for c in captions):
    warnings.append("WARN · 표 3 캡션에 누적 629개가 없다")
said = [x.strip() for x in re.split(r"(?<=다\.)\s+", "\n".join(sections[8]["paragraphs"])) if x.strip()]
if len(said) != len(set(said)):
    warnings.append("WARN · 9절에 같은 문장이 두 번 있다")
dense = [p_ for p_ in sections[9]["paragraphs"] if len(p_) >= 750 or len(re.findall(r"다\.(?=\s|$)", p_)) >= 12]
if dense:
    warnings.append(f"WARN · 10절 과밀 단락 {len(dense)}개(750자 또는 12문장 이상) · 문단을 나눈다")
negated = [x for p_ in sections[9]["paragraphs"] for x in re.split(r"(?<=다\.)\s+", p_) if re.search(r"않|없|아니|못", x)]
if len(negated) >= 12:
    warnings.append(f"WARN · 10절 부정문 {len(negated)}개 · 같은 부정을 되풀이하지 않는다")
if PDF.is_file():
    tail = [x.strip() for x in pypdf.PdfReader(str(PDF)).pages[-1].extract_text().split("\n") if x.strip() and not x.strip().isdigit()]
    if tail and (tail[0].startswith("참고문헌") or re.match(r"\[\d\]|doi", tail[0])):
        warnings.append("WARN · 마지막 쪽에 참고문헌만 남았다 · 본문과 캡션을 줄인다")

print("\n".join(notes))
if warnings:
    print("\n".join(warnings))
if fails:
    print("\n".join(fails))
    print(f"\n실패 {len(fails)}건 / 전체 {len(fails) + len(notes)}건")
    raise SystemExit(1)
print(f"\n전체 {len(notes)}건 통과" if not baseline_warns else
      f"\n전체 {len(notes)}건 · 실패 0건 · 기준선 예외 WARN {baseline_warns}건")
