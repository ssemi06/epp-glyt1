"""Check one Solar run's Word/PDF against its own receipts and project sources.

Use check_independent_run.py to compare the scientific conclusions of two runs.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unicodedata
from zipfile import ZipFile

from docx import Document
from docx.oxml.ns import qn
import pymupdf

import generate_report

REPORT = Path(__file__).resolve().parent
ROOT = REPORT.parent
SKILL = ROOT / "skill/epp-glyt1-report"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compact(text):
    return re.sub(r"[\s\u00ad]+", "", unicodedata.normalize("NFKC", text))


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def check_word(path, manuscript):
    doc = Document(path)
    sections = manuscript["sections"]
    figures, sources = [], set()
    tables = 0
    for section in sections:
        for exhibit in section["exhibits"]:
            kind, data = next(iter(exhibit.items()))
            sources.update([data["source"]] if isinstance(data["source"], str) else data["source"])
            if kind == "figure":
                figures.append(data["path"])
            else:
                tables += 1
    headings = [p.text for p in doc.paragraphs if p.style.name == "Heading 1" and p.text != "참고문헌"]
    require(headings == [s["heading"] for s in sections] and len(headings) in (7, 9, 10),
            "Word must include all sections of the authored edition")
    require(doc.core_properties.author == manuscript["authoring_model"], "Word author differs from Solar receipt")
    body_text = [compact(t) for section in sections for t in section["paragraphs"]]
    body = [p for p in doc.paragraphs if p.style.name == "Normal" and compact(p.text) in body_text]
    require([compact(p.text) for p in body] == body_text, "Word body paragraph missing or reordered")
    require(all((r.font.size or p.style.font.size).pt == 11 for p in body for r in p.runs if r.text),
            "A body text run does not use 11 pt")
    require(len(doc.inline_shapes) == len(figures) and len(doc.tables) == tables, "Word exhibit count differs")
    for shape, name in zip(doc.inline_shapes, figures, strict=True):
        relation = shape._inline.xpath(".//a:blip")[0].get(qn("r:embed"))
        require(doc.part.related_parts[relation].blob == (ROOT / name).read_bytes(),
                f"Word image differs from {name}")
    return figures, tables, {s: digest(ROOT / s.partition("#")[0]) for s in sorted(sources)}


def check_pdf(path, manuscript, figures, preview_dir, require_links=False):
    pdf = pymupdf.open(path)
    require(1 <= len(pdf) <= 20 and not pdf.needs_pass, "PDF is locked or outside the 1–20 page limit")
    meta = pdf.metadata
    require(meta["title"] in ("", manuscript["title"]) and meta["author"] in ("", manuscript["authoring_model"]),
            "PDF metadata differs from the authored manuscript")
    pages, urls, images = [], set(), []
    if preview_dir:
        preview_dir.mkdir(parents=True, exist_ok=True)
    for number, page in enumerate(pdf, 1):
        w, h = page.rect.width, page.rect.height
        require(abs(w - 595.28) < 2 and abs(h - 841.89) < 2, f"Page {number} is not A4")
        page_text = page.get_text()
        require(len(compact(page_text)) > 30 and "\ufffd" not in page_text,
                f"Page {number} is empty or contains a replacement character")
        # Word exports the page number as a separate text block. Exclude only that
        # footer so a paragraph can flow across pages without losing any body text.
        blocks = page.get_text("blocks", flags=pymupdf.TEXTFLAGS_TEXT)
        body_text = "".join(b[4] for b in blocks if not (b[1] > h * 0.9 and b[4].strip() == str(number)))
        pages.append(compact(body_text))
        urls.update(link["uri"] for link in page.get_links() if link.get("uri"))
        spans = [s for block in page.get_text("dict", flags=pymupdf.TEXTFLAGS_TEXT)["blocks"]
                 for line in block.get("lines", []) for s in line["spans"] if s["text"].strip()]
        items = page.get_image_info()
        for entry in [*items, *spans]:
            x0, y0, x1, y1 = entry["bbox"]
            require(-.5 <= x0 < x1 <= w+.5 and -.5 <= y0 < y1 <= h+.5,
                    f"Page {number} contains a cropped text or image box {entry['bbox']}")
        for item in items:
            images.append({"page": number, "bounds_pt": [round(v, 1) for v in item["bbox"]]})
        if preview_dir:
            page.get_pixmap(matrix=pymupdf.Matrix(1.35, 1.35)).save(preview_dir / f"page-{number:02}.png")
    require(len(images) == len(figures), "PDF image count differs from the Word image count")
    document_text = "".join(pages)
    headings = {}
    for section in manuscript["sections"]:
        title = section["heading"]
        matches = [i for i, text in enumerate(pages, 1) if compact(title) in text]
        require(len(matches) == 1, f"Missing or ambiguous section in PDF: {title}")
        headings[title] = matches[0]
        for paragraph in section["paragraphs"]:
            require(compact(paragraph) in document_text, f"Missing PDF paragraph: {paragraph[:60]}")
        for exhibit in section["exhibits"]:
            caption = next(iter(exhibit.values()))["caption"]
            require(any(compact(caption) in text for text in pages), f"Missing or split PDF caption: {caption[:60]}")
    require(compact(manuscript["title"]) in pages[0], "First page does not show the title")
    # 현행 참고문헌은 "… doi:10.… · PMID …" 꼴이라 끝 토큰이 URL이 아니다. 예전 방식(끝 토큰=URL)은
    # PMID 숫자를 URL로 읽어 [1]부터 실패했다. 식별자마다 인쇄된 글자와 PDF 링크를 함께 요구한다.
    expected = []
    for ref in manuscript["references"]:
        before = len(expected)
        tail = ref.rsplit(" ", 1)[-1]
        if tail.startswith(("https://", "http://")):
            expected.append((tail, tail.removeprefix("https://doi.org/")))
            continue
        for doi in re.findall(r"doi:(10\.\d{4,9}/\S+?)(?=[\s·,;]|$)", ref):
            expected.append((f"https://doi.org/{doi.rstrip('.')}", f"doi:{doi.rstrip('.')}"))
        for pmid in re.findall(r"PMID\s+(\d+)", ref):
            expected.append((f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/", f"PMID{pmid}"))
        require(len(expected) > before, f"Reference without DOI or PMID: {ref[:50]}")
    bibliography = document_text[document_text.rindex("참고문헌"):]
    # 인쇄본 규칙(SKILL.md)은 식별자를 글자로 적는 것이다. 활성 링크는 현행 조판기가 넣는 덧붙임이라
    # 링크가 없던 기존 제출본은 통과시키고, 새로 조판한 PDF는 --require-links로 엄격히 본다.
    for uri, printed in expected:
        require(compact(printed) in bibliography, f"Reference missing visible identifier: {printed}")
        require(uri in urls or not require_links, f"Reference missing active PDF link: {uri}")
    dois = [{"url": uri, "linked_in_pdf": uri in urls} for uri, _ in expected]
    prose = " ".join(p for section in manuscript["sections"] for p in section["paragraphs"])
    for i, _ in enumerate(manuscript["references"], 1):
        require(f"[{i}]" in prose, f"Missing body citation [{i}]")
    pdf.close()
    return pages, headings, [dict(path=f, **im) for f, im in zip(figures, images, strict=True)], dois, meta


def check_decision(pages, sections):
    with (ROOT / "experiment/selection_audit/finalist_decisions.csv").open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    first, = [r for r in rows if r["median_decision"] == "selected"]
    require(first["molecule_id"] in pages[0] and "중앙값" in pages[0], "First page is missing the prioritized candidate or decision basis")
    require(first["molecule_id"] in sections[0]["paragraphs"][0], "The opening paragraph does not identify the first candidate")
    # These literal editing instructions appeared as published prose in a discarded Solar draft.
    editorial = re.compile(r"[a-z]+_[a-z_]+|범례에만 두지|결과를 본문에 보였|그 수가 나올 때 한 번 밝힌다"
                           r"|별도 표나 캡션으로 구분|표현을 옮기지 않는다|정의 없이|이 설명이 없으면|경로를 입력한다")
    for section in sections:
        for paragraph in section["paragraphs"]:
            match = editorial.search(paragraph)
            require(match is None, f"Editorial instruction or CSV-only field in {section['heading']}: {match}")
    all_text = "".join(pages)
    deltas = {name: round(float(first[name]), 2) for name in ("delta_rf", "delta_chemprop", "delta_multitask")}
    for value in deltas.values():
        require(f"{value:.2f}" in all_text, f"First candidate prediction missing from PDF prose: {value:.2f}")
    for row in rows:
        require(row["molecule_id"] in all_text, f"Fixed-ADMET finalist absent in PDF: {row['molecule_id']}")
    for k in ("활성우선", "고정ADMET", "9J8D", "8WFJ"):
        require(k in all_text, f"Missing decision or receptor: {k}")
    return {"priority": first["molecule_id"], "fixed_rank": int(first["panel_rank"]),
            "median_rank": int(float(first["median_panel_rank"])), "predicted_selectivity_deltas": deltas,
            "fixed_candidates_in_rank_order": [r["molecule_id"] for r in sorted(rows, key=lambda r: int(r["panel_rank"]))]}


def check_finalist_images(figures):
    submitted = {digest(ROOT / path) for path in figures}
    folder = ROOT / "experiment/selection_audit"
    rank_panel = "finalist_rank_comparison.png" if any(Path(name).name == "finalist_rank_comparison.png" for name in figures) else "finalist_decisions.png"
    originals = [folder / f for f in (rank_panel, "finalist_selectivity.png")]
    for path in originals:
        require(digest(path) in submitted, f"Submission is missing the final-candidate panel {path.name}")
    return {p.relative_to(ROOT).as_posix(): digest(p) for p in originals}


def check_replay(records, docx):
    with TemporaryDirectory() as tmp:
        area = Path(tmp)
        for name in ("solar-request.json", "solar-response.json"):
            shutil.copy2(records / name, area / name)
        if (records / "sections").is_dir():
            shutil.copytree(records / "sections", area / "sections")
            shutil.copy2(records / "section-completion.json", area / "section-completion.json")
            if (records / "section-start.json").is_file():
                shutil.copy2(records / "section-start.json", area / "section-start.json")
        new_doc = area / "replayed.docx"
        subprocess.run([sys.executable, "-X", "utf8", str(REPORT / "generate_report.py"), "render",
                        "--records", str(area), "--docx", str(new_doc)], cwd=ROOT, check=True,
                       stdout=subprocess.DEVNULL)
        require((records / "manuscript.json").read_bytes() == (area / "manuscript.json").read_bytes(),
                "Saved Solar response produced a different manuscript")
        with ZipFile(docx) as actual, ZipFile(new_doc) as replay:
            require(actual.testzip() is None and set(actual.namelist()) == set(replay.namelist()),
                    "DOCX package differs or is damaged")
            for name in actual.namelist():
                require(actual.read(name) == replay.read(name), f"Saved-response replay differs for {name}")
            return {"manuscript_json_byte_identical": True, "matching_docx_parts": len(actual.namelist()),
                    "manuscript_sha256": digest(records / "manuscript.json")}


def section_receipts(records, manuscript):
    section_root = records / "sections"
    if not section_root.is_dir():
        return []
    handoff = read_json(records / "section-completion.json")
    require(handoff["review_plan_sha256"] == digest(SKILL / "references/section_review.json"),
            "The skill's section review plan differs from the final recorded edition")
    reports = []
    for number, section in enumerate(manuscript["sections"], 1):
        folder = section_root / f"{number:02d}"
        request, response = folder / "solar-request.json", folder / "solar-response.json"
        receipt = read_json(response)
        require(receipt["request_sha256"] == digest(request)
                and re.fullmatch(r"(?:upstage/)?solar-pro-?4(?:-\d{6})?", receipt["model"]),
                f"Invalid section {number} request hash or model")
        authored = generate_report.content_object(receipt["content"])
        captions = [item[key]["caption"] for item in section["exhibits"] for key in item]
        require(authored["paragraphs"] == section["paragraphs"] and authored["heading"] == section["heading"]
                and authored["captions"] == captions, f"Edited section {number} differs from its Solar response")
        if number == 1:
            require(authored["title"] == manuscript["title"], "Title differs from the first section's Solar response")
        reports.append({"section": number, "model": receipt["model"], "response_id": receipt["id"],
                        "request_sha256": digest(request), "response_sha256": digest(response)})
    require(len({r["response_id"] for r in reports}) == len(reports), "Duplicate section receipt IDs")
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", type=Path, required=True, help="제출용 원고의 실제 Solar 기록 폴더")
    parser.add_argument("--docx", type=Path, default=REPORT / f"{generate_report.STEM}.docx")
    parser.add_argument("--pdf", type=Path, default=REPORT / f"{generate_report.STEM}.pdf")
    parser.add_argument("--preview-dir", type=Path, help="모든 PDF 쪽을 검사할 PNG로 내보낼 폴더")
    parser.add_argument("--reviewed-pdf-sha256", help="모든 쪽의 그림·글자를 눈으로 확인한 PDF의 SHA-256")
    parser.add_argument("--output", type=Path, help="검증 JSON 저장 경로. 생략하면 출력만 한다")
    parser.add_argument("--require-links", action="store_true",
                        help="참고문헌 DOI·PMID가 PDF에서 눌리는 링크여야 한다(현행 조판기로 새로 조판한 PDF용)")
    parser.add_argument("--require-current-skill", action="store_true",
                        help="기록 속 스킬 스냅샷이 현행 SKILL.md를 그대로 담고 있어야 한다(새로 생성한 기록용)")
    args = parser.parse_args()
    records = args.records.resolve()
    manuscript = read_json(records / "manuscript.json")
    receipt = read_json(records / "solar-response.json")
    require(receipt["request_sha256"] == digest(records / "solar-request.json")
            and re.fullmatch(r"(?:upstage/)?solar-pro-?4(?:-\d{6})?", receipt["model"]),
            "Invalid Solar model or recorded request hash")
    skill = (SKILL / "SKILL.md").read_text(encoding="utf-8-sig")
    request = read_json(records / "solar-request.json")
    # 스킬은 원고를 고치는 대신 고쳐 가는 파일이라, 제출 뒤에는 현행 SKILL.md가 기록 속 스냅샷과 다른 것이 정상이다.
    # 기본은 기록에 스킬 스냅샷이 실려 있는지만 보고 두 해시를 남긴다. 방금 새로 생성한 기록은 --require-current-skill로 엄격히 대조한다.
    snapshot = next((m["content"] for m in request["messages"] if m["content"].startswith("---\nname: epp-glyt1-report")), None)
    require(snapshot is not None, "The request carries no epp-glyt1-report skill snapshot")
    skill_matches = skill.strip() in snapshot
    require(skill_matches or not args.require_current_skill,
            "Current writing skill differs from the skill supplied to Solar (재생성 기록이면 현행 스킬로 다시 생성, "
            "과거 제출 기록이면 --require-current-skill 없이 실행)")
    figures, tables, sources = check_word(args.docx, manuscript)
    pages, headings, placements, doi, pdf_meta = check_pdf(args.pdf, manuscript, figures, args.preview_dir, args.require_links)
    if records.is_relative_to(ROOT):
        record_location = {"records": records.relative_to(ROOT).as_posix()}
    elif args.output and records.is_relative_to(args.output.resolve().parent):
        record_location = {"records": records.relative_to(args.output.resolve().parent).as_posix(),
                           "records_relative_to": "verification_json_directory"}
    else:
        record_location = {"records": records.as_posix()}
    result = {
        "authoring_model": manuscript["authoring_model"], "receipt_id": receipt["id"],
        **record_location, "current_skill_sha256": digest(SKILL / "SKILL.md"),
        "record_skill_snapshot_sha256": hashlib.sha256(snapshot.encode("utf-8")).hexdigest(),
        "record_skill_matches_current": skill_matches,
        "solar_section_receipts": section_receipts(records, manuscript),
        "pages": len(pages), "page_size": "A4", "body_font_pt": 11, "figures": len(figures), "tables": tables,
        "pdf_metadata": {k: pdf_meta[k] for k in ("title", "author", "creator")},
        "numbered_body_sections": len(headings), "section_start_pages": headings, "exhibits_in_pdf": placements,
        "references_visible_and_links": doi, "finalist_decision": check_decision(pages, manuscript["sections"]),
        "source_sha256": sources, "embedded_figures_match_source_png": True,
        "finalist_panel_sha256": check_finalist_images(figures),
        "saved_response_replay": check_replay(records, args.docx),
        "sha256": {p.name: digest(p) for p in (args.docx, args.pdf)},
    }
    if args.reviewed_pdf_sha256:
        require(args.reviewed_pdf_sha256.lower() == digest(args.pdf), "Visual review was for a different PDF")
        result["visual_review_pdf_sha256"] = digest(args.pdf)
    archive = REPORT / ("작성기록/전수비교_검증결과.json" if len(headings) >= 9
                        else "작성기록/독립도판/확정/검증결과.json")
    if archive.is_file():
        result["previous_edition_verification"] = {"path": archive.relative_to(ROOT).as_posix(), "sha256": digest(archive)}
    out = json.dumps(result, ensure_ascii=False, indent=2) + "\n"
    if args.output:
        args.output.write_text(out, encoding="utf-8")
    print(out)


if __name__ == "__main__":
    main()
