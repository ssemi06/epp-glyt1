"""Typeset a UTF-8 report JSON without supplying or changing its scientific content."""

import argparse
import json
import math
import re
import sys
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.parse import urlsplit
from zipfile import ZipFile

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.image.image import Image
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.shared import Mm, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[3]
FONT = "맑은 고딕"
BRANCH_LABEL = re.compile(r"^(?:활성 우선|고정 ADMET|중앙값 ADMET)\s+(?:[1-3]위(?:인)?\s+CHEMBL\d+|선발|세 후보)")
# 본문 가독성 — 줄간격과 문단 간격은 한 곳에서만 정한다.
# 맑은 고딕 11pt의 '1.0줄'은 Word에서 19pt다. 배수로 1.20을 주면 행간이 22.8pt가 되어
# 같은 원고가 16쪽이 된다. 밀집도를 낮추되 14쪽을 지키려고 고정 18pt를 쓴다
# (이전 13쪽 판은 고정 17pt였다).
BODY_LINE_SPACING = Pt(18)
BODY_SPACE_AFTER = Pt(5)
ABSTRACT_FILL = "F4F6F8"
SOURCE_COLOR = "5A6572"
# 문서 어디에도 9pt 미만 글자를 두지 않는다. 원자료 줄이 가장 작은 글자다.
SOURCE_SIZE = Pt(9.5)
# 수치 칸은 오른쪽, 문자열 칸은 왼쪽에 둔다. 대시 한 글자도 수치 칸으로 센다.
NUMERIC_CELL = re.compile(r"^[−\-+]?[\d,]+(?:\.\d+)?\s*(?:%|배|개|쪽)?$|^[—–-]$")


def shade(element, fill):
    """문단이나 셀 배경에 연한 음영을 깐다."""
    colour = OxmlElement("w:shd")
    colour.set(qn("w:val"), "clear")
    colour.set(qn("w:fill"), fill)
    element.append(colour)


def pad_paragraph(paragraph, fill, space=6):
    """음영 문단의 글자가 배경 가장자리에 닿지 않도록 같은 색 테두리로 안쪽 여백을 만든다."""
    properties = paragraph._p.get_or_add_pPr()
    shade(properties, fill)
    borders = OxmlElement("w:pBdr")
    for side in ("top", "left", "bottom", "right"):
        edge = OxmlElement(f"w:{side}")
        edge.set(qn("w:val"), "single")
        edge.set(qn("w:sz"), "2")
        edge.set(qn("w:space"), str(space))
        edge.set(qn("w:color"), fill)
        borders.append(edge)
    properties.append(borders)


def table_frame(table):
    """표의 위아래를 굵은 선으로 닫고 셀 안쪽 여백을 넉넉히 준다."""
    properties = table._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for side, size, colour in (("top", "12", "25333B"), ("bottom", "12", "25333B"),
                               ("left", "4", "B7C4CA"), ("right", "4", "B7C4CA"),
                               ("insideH", "4", "C8D3D8"), ("insideV", "4", "C8D3D8")):
        edge = OxmlElement(f"w:{side}")
        edge.set(qn("w:val"), "single")
        edge.set(qn("w:sz"), size)
        edge.set(qn("w:space"), "0")
        edge.set(qn("w:color"), colour)
        borders.append(edge)
    properties.append(borders)
    margins = OxmlElement("w:tblCellMar")
    for side, width in (("top", 60), ("bottom", 60), ("left", 110), ("right", 110)):
        edge = OxmlElement(f"w:{side}")
        edge.set(qn("w:w"), str(width))
        edge.set(qn("w:type"), "dxa")
        margins.append(edge)
    properties.append(margins)


_IC50 = re.compile(r"(?<![A-Za-z0-9_])(p?IC)50(?![A-Za-z0-9_])")


def normalize_typography(value):
    """조판 직전 표기 정규화(LLM 재시도 게이트와 무관): pIC50→pIC₅₀, IC50→IC₅₀, 순위 상관→순위상관."""
    value = _IC50.sub(lambda m: m.group(1) + "\u2085\u2080", value)
    return value.replace("순위 상관", "순위상관")


def text(value, field):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{field}에 비어 있지 않은 문자열이 필요합니다.")
    return normalize_typography(value.strip())


def array(value, field):
    if not isinstance(value, list):
        raise ValueError(f"{field}에 배열이 필요합니다.")
    return value


def project_file(value, field):
    relative = Path(text(value, field))
    if relative.is_absolute() or relative.drive or relative.root:
        raise ValueError(f"{field}에는 저장소 상대경로를 사용하세요: {relative}")
    path = (ROOT / relative).resolve()
    if not path.is_relative_to(ROOT) or not path.is_file():
        raise ValueError(f"{field}에서 저장소 파일을 찾을 수 없습니다: {relative}")
    return path


def source_line(doc, value):
    sources = [text(s, "source") for s in (value if isinstance(value, list) else [value])]
    if not sources:
        raise ValueError("원자료 경로가 비었습니다.")
    for source in sources:
        project_file(source.partition("#")[0], "source")
    paragraph = doc.add_paragraph(style="Caption")
    run = paragraph.add_run("원자료  " + " · ".join(sources))
    run.font.size = SOURCE_SIZE
    run.font.color.rgb = RGBColor.from_string(SOURCE_COLOR)
    fmt = paragraph.paragraph_format
    # 위의 도표·캡션과 한 덩어리로 읽히도록 간격을 조이고 쪽을 넘기지 않게 묶는다.
    fmt.space_before, fmt.space_after = Pt(1), Pt(7)
    fmt.line_spacing = Pt(12)
    fmt.keep_together = True


def configure(doc, compact, extended):
    section = doc.sections[0]
    section.page_width, section.page_height = Mm(210), Mm(297)
    section.left_margin = section.right_margin = Mm(16.5)
    # 줄간격·문단 간격을 넓힌 만큼 위아래 여백을 조여 쪽수가 과하게 늘지 않게 한다.
    section.top_margin = section.bottom_margin = Mm(13.5 if extended else 19)
    section.footer_distance = Mm(9)

    for name, size, bold in (
        ("Normal", 11, False), ("Title", 18 if compact else 20, True),
        ("Heading 1", 15, True), ("Caption", 10, False),
    ):
        style = doc.styles[name]
        style.font.name, style.font.size = FONT, Pt(size)
        style.font.bold, style.font.italic = bold, False
        style.font.color.rgb = RGBColor.from_string("25333B" if name != "Caption" else "465761")
        fonts = style.element.get_or_add_rPr().rFonts
        # Heading styles in the bundled template carry theme fonts that override the name.
        for attr in list(fonts.attrib):
            del fonts.attrib[attr]
        for script in ("ascii", "hAnsi", "eastAsia", "cs"):
            fonts.set(qn(f"w:{script}"), FONT)
        fmt = style.paragraph_format
        fmt.space_before, fmt.space_after = Pt(0), Pt(5)
        fmt.line_spacing = 1.22
        if compact:
            fmt.space_after = Pt(2 if name == "Caption" else 3)
            fmt.line_spacing = Pt(13) if name == "Caption" else 1.0
        if name == "Normal":
            # 밀집도를 낮춘 본문 기본값. 문단마다 다시 지정하지 않아도 같은 값이 된다.
            fmt.space_after = BODY_SPACE_AFTER
            fmt.line_spacing = BODY_LINE_SPACING
        if name == "Heading 1":
            # 쪽 하단에 절 제목만 남지 않도록 위를 띄우고 다음 문단과 붙인다.
            fmt.space_before, fmt.space_after = Pt(14), Pt(6)
            fmt.keep_with_next, fmt.keep_together = True, True

    footer = section.footer.paragraphs[0]
    footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
    field = OxmlElement("w:fldSimple")
    field.set(qn("w:instr"), "PAGE")
    footer._p.append(field)


def insert_table(doc, data):
    headers = [text(v, "table.headers") for v in array(data["headers"], "table.headers")]
    if not headers:
        raise ValueError("table.headers가 비어 있습니다.")
    rows = array(data["rows"], "table.rows")
    caption = doc.add_paragraph(text(data["caption"], "table.caption"), "Caption")
    caption.paragraph_format.keep_with_next = True
    table = doc.add_table(rows=0, cols=len(headers))
    table.style = "Table Grid"
    table_frame(table)
    # 열마다 정렬을 한 번만 정한다 — 머리글을 뺀 값이 모두 수치면 그 열은 오른쪽에 붙인다.
    numeric = [all(isinstance(r, list) and len(r) > column and isinstance(r[column], str)
                   and NUMERIC_CELL.match(r[column].strip()) for r in rows) and bool(rows)
               for column in range(len(headers))]
    for idx, values in enumerate([headers, *rows]):
        if len(array(values, f"table.rows[{idx}]")) != len(headers):
            raise ValueError(f"표의 {idx}행 열 수가 머리글과 다릅니다.")
        row = table.add_row()
        props = row._tr.get_or_add_trPr()
        props.append(OxmlElement("w:cantSplit"))
        if idx == 0:
            props.append(OxmlElement("w:tblHeader"))
        for column, (cell, value) in enumerate(zip(row.cells, values)):
            if not isinstance(value, str):
                raise ValueError(f"표의 {idx}행에 문자열이 아닌 값이 있습니다.")
            if idx and re.fullmatch(r"\d{4,}", value.strip()) and not re.fullmatch(r"(?:19|20)\d\d", value.strip()):
                value = f"{int(value):,}"  # 네 자리 이상 정수는 본문과 같이 천 단위 쉼표를 넣는다
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(3)
            p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.line_spacing = 1.12
            if numeric[column]:
                p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
            run = p.add_run(normalize_typography(value))
            run.bold = idx == 0
            if idx == 0:
                shade(cell._tc.get_or_add_tcPr(), "E2EBEE")
    source_line(doc, data["source"])


def insert_figure(doc, data, has_table):
    path = project_file(data["path"], "figure.path")
    with path.open("rb") as stream:
        if path.suffix.lower() != ".png" or stream.read(8) != b"\x89PNG\r\n\x1a\n":
            raise ValueError(f"figure.path의 파일이 PNG 형식인지 확인하세요: {path.name}")
    img = Image.from_file(str(path))
    height_limit = data.get("max_height_mm", 92 if has_table else 135)
    if type(height_limit) not in (int, float) or not math.isfinite(height_limit) or height_limit <= 0:
        raise ValueError("figure.max_height_mm에는 양의 유한한 숫자가 필요합니다.")
    width = min(Mm(174), int(Mm(height_limit) * img.px_width / img.px_height))
    if "width_mm" in data:
        specified_width = data["width_mm"]
        if type(specified_width) not in (int, float) or not 0 < specified_width <= 174:
            raise ValueError("figure.width_mm은 본문 너비 174mm 이내의 양수여야 합니다.")
        width = Mm(specified_width)
    label = text(data["caption"], "figure.caption")
    split = data.get("split_after_px")
    if split is not None and (type(split) is not int or not 0 < split < img.px_height):
        raise ValueError("figure.split_after_px에는 원본 이미지 안의 가로 행 위치가 필요합니다.")
    new_page = data.get("page_break_before", False)
    if type(new_page) is not bool:
        raise ValueError("figure.page_break_before에는 true 또는 false가 필요합니다.")
    rows = (0, img.px_height) if split is None else (0, split, img.px_height)
    for y0, y1 in zip(rows, rows[1:]):
        if y0:
            continuation = doc.add_paragraph(f"{label.split('.', 1)[0]} (계속)", "Caption")
            continuation.paragraph_format.page_break_before = True
            continuation.paragraph_format.keep_with_next = True
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.keep_with_next = True
        # 그림이 든 줄에는 본문 줄간격을 쓰지 않는다. 배수 줄간격은 그림 높이까지 늘려
        # max_height_mm가 뜻하는 높이와 실제 차지하는 높이를 어긋나게 한다.
        p.paragraph_format.line_spacing = 1.0
        p.paragraph_format.space_before, p.paragraph_format.space_after = Pt(4), Pt(3)
        if new_page and not y0:
            p.paragraph_format.page_break_before = True
        if split is None:
            p.add_run().add_picture(str(path), width=width)
        else:
            height = round(width * (y1 - y0) / img.px_width)
            shape = p.add_run().add_picture(str(path), width=width, height=height)
            # Crop both panels from the same embedded original. DrawingML expresses
            # each inset as thousandths of a percent of the full source height.
            crop = OxmlElement("a:srcRect")
            crop.set("t", str(round(100000 * y0 / img.px_height)))
            crop.set("b", str(round(100000 * (img.px_height - y1) / img.px_height)))
            fill = shape._inline.graphic.graphicData.pic.blipFill
            fill.insert_element_before(crop, "a:stretch")
            if y0 == 0:
                doc.add_paragraph(f"{label.split('.', 1)[0]} (다음 쪽에 계속)", "Caption")
    caption = doc.add_paragraph(label, "Caption")
    caption.paragraph_format.keep_with_next = True
    source_line(doc, data["source"])


def insert_reference(doc, reference, keep_with_next, print_identifiers=False):
    paragraph = doc.add_paragraph()
    fmt = paragraph.paragraph_format
    fmt.left_indent, fmt.first_line_indent = Mm(5.5), Mm(-5.5)
    fmt.space_after, fmt.line_spacing = Pt(2), Pt(13.5)  # 참고문헌은 9pt 안팎의 목록이므로 본문보다 조밀하게 둔다
    fmt.keep_together, fmt.keep_with_next = True, keep_with_next
    citation, _, url = reference.rpartition(" ")
    if not citation or not url.startswith(("https://", "http://")):
        # "doi:10.… · PMID …"처럼 끝에 URL이 없는 표기도 식별자마다 링크를 건다. 보이는 글자는 그대로 둔다.
        # 예전에는 이 분기가 통째로 평문이어서 [1]~[9]의 DOI·PMID가 PDF에서 눌리지 않았다.
        cursor = 0
        for match in re.finditer(r"doi:(10\.\d{4,9}/\S+?)(?=[\s·,;]|$)|PMID\s+(\d+)", reference):
            doi, pmid = match.groups()
            target = f"https://doi.org/{doi.rstrip('.')}" if doi else f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
            if match.start() > cursor:
                paragraph.add_run(reference[cursor:match.start()])
            link = OxmlElement("w:hyperlink")
            link.set(qn("r:id"), doc.part.relate_to(target, RT.HYPERLINK, is_external=True))
            run = paragraph.add_run(match.group())
            run.font.color.rgb = RGBColor.from_string("235C72")
            run.underline = True
            link.append(run._r)
            paragraph._p.append(link)
            cursor = match.end()
        if cursor < len(reference):
            paragraph.add_run(reference[cursor:])
        return
    pmid = re.search(r"PMID\s+\d+\.?(?=\s*$)", citation)
    label = pmid.group().rstrip(".") if pmid else "원문"
    if print_identifiers and not pmid:
        target = urlsplit(url)
        identifier = target.path.strip("/")
        if target.hostname in ("doi.org", "dx.doi.org") and identifier.startswith("10."):
            label = f"DOI {identifier}"
        elif target.hostname == "pubmed.ncbi.nlm.nih.gov" and identifier.isdecimal():
            label = f"PMID {identifier}"
        else:
            label = url
    paragraph.add_run(citation[:pmid.start()] if pmid else citation + " ")
    link = OxmlElement("w:hyperlink")
    link.set(qn("r:id"), doc.part.relate_to(url, RT.HYPERLINK, is_external=True))
    run = paragraph.add_run(label)
    run.font.color.rgb = RGBColor.from_string("235C72")
    run.underline = True
    link.append(run._r)
    paragraph._p.append(link)


def insert_body(doc, paragraph, reading_layout, compact):
    content = text(paragraph, "paragraphs")
    label = BRANCH_LABEL.match(content) if reading_layout else None
    if label:
        body = doc.add_paragraph()
        body.add_run(label.group()).bold = True
        body.add_run(content[label.end():])
    else:
        body = doc.add_paragraph(content)
    fmt = body.paragraph_format
    fmt.line_spacing = BODY_LINE_SPACING
    fmt.space_after = BODY_SPACE_AFTER


def insert_abstract(doc, value, compact):
    """1절 직전의 짧은 초록. 집필 모델이 쓴 문자열을 그대로 조판한다."""
    body = doc.add_paragraph()
    body.add_run("요약  ").bold = True
    body.add_run(text(value, "abstract"))
    fmt = body.paragraph_format
    fmt.left_indent = fmt.right_indent = Mm(4)
    fmt.line_spacing = BODY_LINE_SPACING
    fmt.space_before, fmt.space_after = Pt(9), Pt(9)
    fmt.keep_together = True
    # 연한 배경으로 1절 본문과 시각적으로 분리한다.
    pad_paragraph(body, ABSTRACT_FILL)


def render(input_path, output_path):
    if output_path.suffix.lower() != ".docx":
        raise ValueError("출력 파일의 확장자는 .docx여야 합니다.")
    if input_path.resolve() == output_path.resolve():
        raise ValueError("입력 파일과 출력 파일의 경로가 같습니다.")
    with input_path.open(encoding="utf-8-sig") as stream:
        report = json.load(stream)
    sections = array(report["sections"], "sections")
    compact = any("exhibits" in section for section in sections)
    doc = Document()
    # 10절 판도 아홉 절 판과 같은 여백·도판 한계를 쓴다.
    extended = len(sections) >= 9 and report.get("reading_layout")
    configure(doc, compact, extended)
    # Keep the nine-section edition's diagrams, legends, and table sources together
    # at 11 pt. Historical manuscripts retain the dimensions sent to Solar.
    figure_limits_mm = {
        "screening_docking_path.png": 139,
        "finalist_rank_comparison.png": 81, "finalist_selectivity.png": 119,
        "recovery_by_distance.png": 82, "heme_pathway.png": 69,
    } if extended else {}
    title = text(report["title"], "title")
    doc.core_properties.title = title
    doc.core_properties.author = text(report["authoring_model"], "authoring_model") if "authoring_model" in report else ""
    doc.add_paragraph(title, style="Title")
    if "abstract" in report:
        insert_abstract(doc, report["abstract"], compact)
    if not sections:
        raise ValueError("sections에 한 개 이상의 절이 필요합니다.")
    references = array(report.get("references", []), "references")
    reference_section = report.get("references_after_section", len(sections))
    if type(reference_section) is not int or not 1 <= reference_section <= len(sections):
        raise ValueError("references_after_section에는 1부터 마지막 절까지의 번호가 필요합니다.")
    for i, section in enumerate(sections):
        heading = doc.add_heading(text(section["heading"], "heading"), level=1)
        # 절마다 쪽을 넘기면 앞 쪽 하단이 크게 비어 인쇄물이 성글어진다. 본문은 이어 흐르게 두고
        # 제목이 쪽 끝에 홀로 남지 않도록 다음 문단과 붙인다. 쪽을 꼭 넘겨야 하는 절만 따로 지정한다.
        heading.paragraph_format.page_break_before = bool(section.get("page_break_before", False))
        heading.paragraph_format.keep_with_next = True
        heading.paragraph_format.keep_together = True
        heading.paragraph_format.space_after = Pt(6)
        if i > 0 and not heading.paragraph_format.page_break_before:
            heading.paragraph_format.space_before = Pt(14)
        paragraphs = array(section["paragraphs"], "paragraphs")
        if "exhibits" in section:
            exhibits = array(section["exhibits"], "exhibits")
            if "table" in section or "figure" in section:
                raise ValueError("같은 절에 exhibits와 별도 표·그림 필드를 함께 지정했습니다.")
        else:
            exhibits = [{kind: section[kind]} for kind in ("table", "figure") if kind in section]
        if not paragraphs and not exhibits:
            raise ValueError(f"본문과 전시물이 모두 비었습니다: {section['heading']}")
        closing = section.get("closing_page")
        if closing is not None:
            if not report.get("reading_layout") or not isinstance(closing, dict):
                raise ValueError("closing_page에는 reading_layout 원고의 소제목과 문단 위치가 필요합니다.")
            cut = closing.get("paragraph_index")
            if type(cut) is not int or cut < 1 or cut + 2 != len(paragraphs):
                raise ValueError("closing_page는 표 앞의 결과 문단과 표 뒤의 제안 문단을 차례로 지정합니다.")
            if (len(exhibits) != 2 or any(not isinstance(item, dict) for item in exhibits)
                    or set(exhibits[0]) != {"figure"} or set(exhibits[1]) != {"table"}):
                raise ValueError("closing_page 절의 전시물은 그림 한 개와 표 한 개 순서여야 합니다.")
            subheading = text(closing.get("heading"), "closing_page.heading")
            for paragraph in paragraphs[:cut]:
                insert_body(doc, paragraph, True, compact)
            insert_figure(doc, exhibits[0]["figure"], False)
            h = doc.add_paragraph(style="Heading 1")
            h.paragraph_format.page_break_before = True
            level = OxmlElement("w:outlineLvl")
            level.set(qn("w:val"), "1")
            h._p.get_or_add_pPr().append(level)
            h.add_run(subheading).font.size = Pt(13)
            insert_body(doc, paragraphs[cut], True, compact)
            insert_table(doc, exhibits[1]["table"])
            insert_body(doc, paragraphs[cut + 1], True, compact)
            exhibits = []
        else:
            for paragraph in paragraphs:
                insert_body(doc, paragraph, report.get("reading_layout"), compact)
        has_table = any(isinstance(exhibit, dict) and "table" in exhibit for exhibit in exhibits)
        for exhibit in exhibits:
            if isinstance(exhibit, dict) and set(exhibit) == {"table"}:
                insert_table(doc, exhibit["table"])
            elif isinstance(exhibit, dict) and set(exhibit) == {"figure"}:
                figure = exhibit["figure"]
                if limit := figure_limits_mm.get(Path(figure["path"]).name):
                    figure = {**figure, "max_height_mm": min(limit, figure.get("max_height_mm", limit))}
                insert_figure(doc, figure, has_table)
            else:
                raise ValueError("exhibits의 각 항목에는 table 또는 figure 하나가 필요합니다.")
        if references and i + 1 == reference_section:
            ref_heading = doc.add_heading("참고문헌", level=1)
            ref_heading.paragraph_format.keep_with_next = True
            ref_heading.paragraph_format.keep_together = True
            ref_heading.paragraph_format.space_after = Pt(6)
            if report.get("reading_layout"):
                ref_heading.paragraph_format.space_before = Pt(14)
            for index, reference in enumerate(references):
                value = text(reference, "references")
                if report.get("reading_layout"):
                    insert_reference(doc, value, not extended and index + 1 < len(references),
                                     print_identifiers=report.get("print_identifiers", False))
                else:
                    doc.add_paragraph(value)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=output_path.parent, suffix=".docx", delete=False) as tmp:
        tmp_path = Path(tmp.name)
    try:
        doc.save(tmp_path)
        with ZipFile(tmp_path) as package:
            damaged = package.testzip()
            if damaged:
                raise ValueError(f"DOCX 내부 파일을 검증하지 못했습니다: {damaged}")
        Document(tmp_path)
        tmp_path.replace(output_path)
    finally:
        tmp_path.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Solar Pro 4가 작성한 UTF-8 JSON")
    parser.add_argument("output", type=Path, help="출력 .docx 경로")
    args = parser.parse_args()
    try:
        render(args.input, args.output)
    except Exception as error:
        print(f"DOCX 생성 실패: {type(error).__name__}: {error}", file=sys.stderr)
        return 1
    print(args.output)
    return 0


if __name__ == "__main__":
    sys.exit(main())
