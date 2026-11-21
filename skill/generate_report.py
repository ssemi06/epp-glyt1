"""Generate the submission DOCX with Solar Pro 4, or check its inputs offline."""
import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import tempfile
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parents[1]
MODEL = "solar-pro4-260806"
ENDPOINT = "https://api.upstage.ai/v1/chat/completions"
FIELDS = {"title": 65, "background": 330, "curation": 330, "models": 430,
          "screening": 430, "structures": 410, "limitations": 370,
          "caption_model": 125, "caption_screen": 125, "caption_structures": 125}
TABLES = {
    "data/curation_flow": "stage count unit", "data/exclusions": "reason first_exclusion_records",
    "model_results/metrics": "split model n MAE RMSE",
    "model_results/split_context": "split molecules scaffolds documents_also_in_train",
    "model_results/leakage_checks": "field split_a split_b overlap_count",
    "screening/flow": "stage count unit",
    "screening/representatives": "rank molecule_id smiles source scaffold predicted_pIC50 "
                                 "bitopertin_similarity nearest_train_similarity nearest_train_id "
                                 "logP esol_logS mw_da tpsa_A2 limitations",
    "screening/reference": "molecule_id name smiles scaffold esol_logS logP",
    "screening/admet_profile": "role molecule_id Caco2_Wang",
    "figures/structure_features": "role molecule_id formula aromatic_rings aliphatic_rings "
                                  "amide_groups ether_groups nitrile_groups sulfonamide_groups sulfone_groups",
}
METADATA = ["data/curation_summary", "model_protocol", "model_results/selection",
            "screening/protocol", "screening/selection_audit", "screening/admet_metadata"]
FIGURES = ["heldout_predictions", "external_screen", "structures"]
REFERENCES = [
    ("Ross 등, BEACON 공개 2상 연구", "https://doi.org/10.1093/ced/llag002"),
    ("UniProt, 사람 GlyT1", "https://www.uniprot.org/uniprotkb/P48067/entry"),
    ("ChEMBL, 사람 GlyT1 표적", "https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL2337.json"),
    ("Chemprop", "https://doi.org/10.1021/acs.jcim.3c01250"),
    ("Delaney, ESOL", "https://doi.org/10.1021/ci034243x"),
    ("Walters, RDKit ESOL 계수", "https://github.com/PatWalters/solubility/blob/master/esol.py"),
    ("ADMET-AI", "https://doi.org/10.1093/bioinformatics/btae416"),
    ("Ducamp 등, GlyT1 억제 전임상 연구", "https://doi.org/10.1172/JCI181875"),
]
STAGES = {
    "all_target_activities": "표적에 등록된 전체 측정", "exact_ic50_nm": "정확한 nM 단위 IC₅₀",
    "reviewed_uptake_exact_ic50_nm": "사람 GlyT1 흡수 억제 실험", "quality_and_structure_pass": "품질·구조 검사 통과",
    "single_assay_context_only": "동일 구조의 실험 조건 확인", "within_context_median": "정제된 고유 구조",
    "unique_murcko_scaffolds": "고유 Murcko 골격", "source_rows": "외부 목록 합계",
    "unique_input_ids": "고유 ChEMBL ID", "prediction_ready": "예측에 투입한 구조",
    "predicted_activity": "예측 활성 통과", "bitopertin_dissimilarity": "비토퍼틴과의 차이 통과",
    "nearest_train_support": "학습 구조와의 유사도 통과", "physicochemical": "물성 기준 통과",
    "scaffold_representative": "골격별 대표", "top_representatives": "최종 대표",
}
UNITS = {"measurement": "측정 건", "unique_standardized_structure": "구조",
         "scaffold_group": "골격", "source_record": "원자료 행", "molecule_id": "ID",
         "unique_parent": "구조", "unique_scaffold": "골격"}


def inputs(root=ROOT):
    experiment = root / "experiment"
    skill = (root / "skill/SKILL.md").read_text(encoding="utf-8-sig").strip()
    if not skill:
        raise ValueError("Empty SKILL.md")
    facts = {}
    for name, columns in TABLES.items():
        with (experiment / (name + ".csv")).open(encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f)
            if missing := set(columns.split()) - set(reader.fieldnames or []):
                raise ValueError(f"{name}: missing columns {missing}")
            rows = list(reader)
            if not rows and name != "screening/representatives":
                raise ValueError(f"Empty input: {name}")
            facts[name] = rows
    for name in METADATA:
        facts[name] = json.loads((experiment / (name + ".json")).read_text(encoding="utf-8"))
    pictures = {}
    for name in FIGURES:
        data = (experiment / "figures" / (name + ".png")).read_bytes()
        if not data.startswith(b"\x89PNG\r\n\x1a\n") or data[-8:-4] != b"IEND":
            raise ValueError(f"Invalid PNG: {name}")
        pictures[name] = data
    reps = facts["screening/representatives"]
    ref = facts["screening/reference"]
    ids = {r["molecule_id"] for r in reps + ref}
    if len(ref) != 1 or len(ids) != len(reps) + 1:
        raise ValueError("Duplicate or missing reference/representatives")
    neighbor_ids = {r["nearest_train_id"] for r in reps}
    with (experiment / "data/curated.csv").open(encoding="utf-8-sig", newline="") as f:
        neighbors = [{k: r[k] for k in ("molecule_id", "smiles", "pIC50")} for r in csv.DictReader(f)
                     if r["molecule_id"] in neighbor_ids]
    if len(neighbors) != len(neighbor_ids) or {r["molecule_id"] for r in neighbors} != neighbor_ids:
        raise ValueError("Nearest training neighbor records disagree with curated.csv")
    facts["data/curated (nearest_train_id rows only)"] = neighbors
    for name in ("screening/admet_profile", "figures/structure_features"):
        if len(facts[name]) != len(ids) or {r["molecule_id"] for r in facts[name]} != ids:
            raise ValueError(f"Reference and representative IDs disagree with {name}")
    for name in ("data/curation_flow", "screening/flow"):
        for r in facts[name]:
            if r["stage"] not in STAGES or r["unit"] not in UNITS or int(r["count"]) < 0:
                raise ValueError(f"Unknown stage, unit or count in {name}: {r}")
    flow = {r["stage"]: int(r["count"]) for r in facts["screening/flow"]}
    if flow["top_representatives"] != len(reps):
        raise ValueError("Final screening count disagrees with the representative table")
    numeric = {("screening/admet_profile", "Caco2_Wang"), ("model_results/metrics", "MAE"),
               ("model_results/metrics", "RMSE")}
    numeric.update(("screening/representatives", k) for k in
                   ("predicted_pIC50", "bitopertin_similarity", "nearest_train_similarity", "logP", "esol_logS"))
    for name, col in numeric:
        if not all(math.isfinite(float(row[col])) for row in facts[name]):
            raise ValueError(f"Non-finite value in {name}/{col}")
    return skill, facts, pictures


def solar_text(skill, facts, key):
    schema = {"type": "object", "properties": {k: {"type": "string"} for k in FIELDS},
              "required": list(FIELDS), "additionalProperties": False}
    request_text = ("SKILL.md에 따라 제출용 보고서의 한국어 본문, 제목과 그림 설명을 직접 작성한다. "
                    "표의 수치, 그림과 참고자료는 렌더러가 배치한다. 본문에는 해석에 필요한 숫자만 쓴다. "
                    "각 값은 한 문단의 일반 텍스트로 쓰며, 각 필드의 글자 수 제한을 지킨다. "
                    "제목·그림 번호·소제목·파일명은 본문 필드에 반복하지 않는다. "
                    "인용은 아래 목록과 일치하는 [번호]로 붙인다. 나열된 파일의 순위와 판단 근거를 따른다. "
                    "caption_model은 시험 예측 산점도, caption_screen은 외부 라이브러리 산점도, "
                    "caption_structures는 비토퍼틴과 대표 구조 비교다. "
                    "structures에서 대표 후보 각각의 검증된 구조 차이를 적는다. "
                    "models에서 검증·시험을 구분하고 screening에서 기준과 선발 경위를 설명한다. "
                    "숫자·단위·ID를 원자료로 대조한 뒤 JSON만 출력한다.\n"
                    + json.dumps({"최대 글자 수": FIELDS, "참고자료": REFERENCES, "실험 근거": facts}, ensure_ascii=False))
    payload = {"model": MODEL, "temperature": 0, "reasoning_effort": "none", "max_tokens": 5500,
               "messages": [{"role": "system", "content": skill}, {"role": "user", "content": request_text}],
               "response_format": {"type": "json_schema", "json_schema": {
                   "name": "glyt1_report", "strict": True, "schema": schema}}}
    data = json.dumps(payload, ensure_ascii=False).encode("utf-8")
    req = Request(ENDPOINT, data=data, headers={"Content-Type": "application/json",
                                                "Authorization": "Bearer " + key})
    try:
        with urlopen(req, timeout=300) as response:
            result = json.load(response)
    except HTTPError as e:
        raise ValueError(f"Upstage HTTP {e.code}. See https://console.upstage.ai/api/chat") from e
    choice = result["choices"][0]
    if result.get("model") != MODEL or not result.get("id") or choice["finish_reason"] != "stop":
        raise ValueError("Incomplete completion or unexpected response model/ID")
    output = json.loads(choice["message"]["content"])
    if set(output) != set(FIELDS):
        raise ValueError("Solar response fields do not match the report layout")
    for field, limit in FIELDS.items():
        s = output[field]
        if not isinstance(s, str) or not re.search("[가-힣]", s) or len(s.strip()) > limit:
            raise ValueError(f"Invalid Korean text or excessive length: {field}. Revise SKILL.md and regenerate.")
    known_ids = set(re.findall(r"CHEMBL\d+", json.dumps(facts)))
    if set(re.findall(r"CHEMBL\d+", " ".join(output.values()))) - known_ids:
        raise ValueError("The response cites a ChEMBL ID absent from the supplied evidence")
    return output, {"model": result["model"], "response_id": result["id"],
                    "request_sha256": hashlib.sha256(data).hexdigest(), "created": result.get("created")}


def render(text, facts, pictures, provenance, path):
    from docx import Document
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml.ns import qn
    from docx.shared import Cm, Pt, RGBColor

    doc = Document()
    section = doc.sections[0]
    section.page_width, section.page_height = Cm(21), Cm(29.7)
    section.left_margin = section.right_margin = Cm(2.35)
    section.top_margin = section.bottom_margin = Cm(1.9)
    style = doc.styles["Normal"]
    style.font.name, style.font.size = "Malgun Gothic", Pt(11)
    style.element.get_or_add_rPr().rFonts.set(qn("w:eastAsia"), "맑은 고딕")
    style.paragraph_format.space_after = Pt(5)
    style.paragraph_format.line_spacing = Pt(16)
    props = doc.core_properties
    props.title, props.author = text["title"], provenance["model"]
    props.identifier = provenance["response_id"]
    props.comments = json.dumps(provenance, ensure_ascii=False)
    def heading(s, size=15, new_page=False):
        p = doc.add_paragraph()
        p.paragraph_format.keep_with_next = True
        p.paragraph_format.page_break_before = new_page
        p.paragraph_format.line_spacing = Pt(size + 7)
        run = p.add_run(s)
        run.bold, run.font.size, run.font.color.rgb = True, Pt(size), RGBColor.from_string("155956")

    def table(headers, rows, widths):
        t = doc.add_table(rows=0, cols=len(headers))
        t.style, t.autofit = "Light Shading Accent 1", False
        for col, width in zip(t.columns, widths):
            col.width = Cm(width)
        for i, row in enumerate([headers, *rows]):
            for cell, value, w in zip(t.add_row().cells, row, widths):
                cell.width = Cm(w)
                p = cell.paragraphs[0]
                p.paragraph_format.space_after = Pt(2)
                p.paragraph_format.line_spacing = Pt(15)
                p.add_run(str(value)).bold = i == 0
    def chart(key, label, field, width=15.6):
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.line_spacing = 1.0  # Inline picture must determine the line height.
        p.paragraph_format.keep_with_next = True
        p.add_run().add_picture(io.BytesIO(pictures[key]), width=Cm(width))
        doc.add_paragraph(f"{label}. {text[field]}")
    def flow(name):
        records = [(STAGES[r["stage"]], f"{int(r['count']):,} {UNITS[r['unit']]}")
                   for r in facts[name]]
        if len(records) % 2:
            records.append(("", ""))
        table(("단계", "수", "다음 단계", "수"),
              [a + b for a, b in zip(records[::2], records[1::2])], (5.1, 2.7, 5.1, 3.0))
    heading(text["title"], 19)
    heading("연구 질문과 표적")
    doc.add_paragraph(text["background"])
    heading("활성 데이터 정제")
    doc.add_paragraph(text["curation"])
    flow("data/curation_flow")
    heading("예측 모델과 평가", new_page=True)
    doc.add_paragraph(text["models"])
    metrics = {(r["split"], r["model"]): r for r in facts["model_results/metrics"]}
    labels = {"TrainMedian": "학습 중앙값", "RandomForest": "랜덤 포레스트", "Chemprop": "Chemprop"}
    table(("모델", "검증 MAE", "시험 MAE", "시험 RMSE"),
          [(label, f"{float(metrics['validation', m]['MAE']):.3f}",
            f"{float(metrics['test', m]['MAE']):.3f}", f"{float(metrics['test', m]['RMSE']):.3f}")
           for m, label in labels.items()], (5.2, 3.4, 3.4, 3.4))
    chart("heldout_predictions", "그림 1", "caption_model")
    heading("외부 후보 선별", new_page=True)
    doc.add_paragraph(text["screening"])
    flow("screening/flow")
    chart("external_screen", "그림 2", "caption_screen")
    heading("대표 후보의 구조와 예측값", new_page=True)
    doc.add_paragraph(text["structures"])
    chart("structures", "그림 3", "caption_structures", 14.3)
    admet = {r["molecule_id"]: float(r["Caco2_Wang"]) for r in facts["screening/admet_profile"]}
    reps = sorted(facts["screening/representatives"], key=lambda r: int(r["rank"]))
    table(("ChEMBL ID", "예측 pIC₅₀", "비토퍼틴 유사도", "학습 최대 유사도", "최근접 학습 ID"),
          [(r["molecule_id"], f"{float(r['predicted_pIC50']):.2f}", f"{float(r['bitopertin_similarity']):.2f}",
            f"{float(r['nearest_train_similarity']):.2f}", r["nearest_train_id"]) for r in reps],
          (3.8, 2.2, 2.9, 3.0, 4.0))
    heading("물성 및 Caco-2 투과성 예측", new_page=True)
    table(("ChEMBL ID", "logP", "ESOL logS\nlog₁₀(mol/L)", "Caco2_Wang\n" +
           facts["screening/admet_metadata"]["source_units_verbatim"]),
          [(r["molecule_id"], f"{float(r['logP']):.2f}", f"{float(r['esol_logS']):.2f}",
            f"{admet[r['molecule_id']]:.2f}") for r in facts["screening/reference"] + reps],
          (4.5, 2.8, 4.2, 4.5))
    heading("해석의 한계")
    doc.add_paragraph(text["limitations"])
    heading("참고자료")
    for i, (name, url) in enumerate(REFERENCES, 1):
        doc.add_paragraph(f"[{i}] {name}   {url}")
    doc.save(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-inputs", action="store_true", help="validate saved evidence without an API call")
    args = parser.parse_args()
    skill, facts, pictures = inputs()
    if args.check_inputs:
        print(f"OK: SKILL.md, {len(facts)} evidence files and {len(pictures)} images.")
        return
    import docx  # Verify rendering dependency before sending a billable request.
    key = os.environ.get("UPSTAGE_API_KEY")
    if not key:
        parser.exit(2, "Set UPSTAGE_API_KEY for Solar Pro 4 report generation.\n")
    text, provenance = solar_text(skill, facts, key)
    folder = ROOT / "report"
    folder.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        dest = Path(tmp) / "EPP_GlyT1.docx"
        render(text, facts, pictures, provenance, dest)
        verified = docx.Document(dest)
        if len(verified.inline_shapes) != 3 or verified.core_properties.identifier != provenance["response_id"]:
            raise ValueError("DOCX validation failed")
        dest.replace(folder / dest.name)
    print(folder / "EPP_GlyT1.docx")
    print("Upstage response ID:", provenance["response_id"])


if __name__ == "__main__":
    main()
