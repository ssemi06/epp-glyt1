"""Compare a submitted Solar report with a stateless new generation from a clean clone."""

import argparse
import csv
import gzip
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

from generate_report import docking_review_context, docking_review_rule, frozen_section_evidence, section_issues


ROOT = Path(__file__).resolve().parents[1]
WORD = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def digest(content):
    return hashlib.sha256(content).hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def rows(root, name):
    with (root / "experiment" / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def trace_candidate(project, candidate):
    columns = {
        "scaffold_quota/id_decisions.csv.gz": ("decision",),
        "full_library/selection/qualified.csv.gz": ("qualified_rank", "predicted_pIC50", "nearest_train_similarity"),
        "scaffold_quota/parent_decisions.csv.gz": ("qualified_rank", "ro5_status", "primary_cap3_status"),
        "selection_audit/admet_scenario_decisions.csv.gz": ("qualified_rank", "fixed_decision", "median_decision"),
        "glyt2_selectivity/selectivity_scores.csv.gz": ("qualified_rank", "delta_rf", "delta_chemprop", "delta_multitask"),
    }
    trace = {}
    for path, fields in columns.items():
        with gzip.open(project / "experiment" / path, "rt", encoding="utf-8-sig", newline="") as stream:
            row = next(row for row in csv.DictReader(stream) if row["molecule_id"] == candidate["molecule_id"])
        trace[path] = {key: row[key] for key in fields}
        for key in set(fields) & set(candidate):
            if key in ("qualified_rank", "predicted_pIC50", "nearest_train_similarity",
                       "delta_rf", "delta_chemprop", "delta_multitask"):
                require(float(row[key]) == float(candidate[key]), f"{path}: 최우선 후보의 {key} 불일치")
    decisions = trace["selection_audit/admet_scenario_decisions.csv.gz"]
    require(decisions["fixed_decision"] == decisions["median_decision"] == "selected",
            "두 ADMET 판정에서 같은 우선 후보가 선발되지 않음")
    require(trace["scaffold_quota/parent_decisions.csv.gz"]["ro5_status"] == "pass",
            "우선 후보가 Lipinski 기준에 미달")
    return trace


def require(condition, label):
    if not condition:
        raise ValueError(label)


def git(project, *args):
    return subprocess.check_output(["git", *args], cwd=project).decode("utf-8").strip()


def packed_text(text):
    return re.sub(r"[\s,]", "", text)


def solar_json(text):
    return json.loads(re.sub(r"^\x60\x60\x60(?:json)?\s*|\s*\x60\x60\x60$", "", text.strip(), flags=re.I))


def numbered_exhibits(layout):
    counters = {"table": 0, "figure": 0}
    labels = []
    for exhibits in layout:
        section = []
        for exhibit in exhibits:
            kind, = exhibit
            counters[kind] += 1
            section.append(f"{'그림' if kind == 'figure' else '표'} {counters[kind]}")
        labels.append(section)
    return labels


def section_receipts(project, records, receipt, manuscript):
    handoff = read_json(records / "section-completion.json")
    require(handoff["primary_request_sha256"] == receipt["request_sha256"], "절 집필과 1차 요청의 연결 불일치")
    rules = "skill/epp-glyt1-report/references/section_review.json"
    require(handoff["review_plan_sha256"] == digest((project / rules).read_bytes()), "스킬의 절별 집필 기준 불일치")
    plan = read_json(project / rules)
    primary = read_json(records / "solar-request.json")
    docking = docking_review_context(primary)
    validation = frozen_section_evidence(primary, "8_검증")
    count = 9 if validation else 7
    drafts = solar_json(receipt["content"])["sections"]
    require(len(drafts) == len(handoff["sections"]) == len(manuscript["sections"]) == count, "집필 절 수 불일치")
    display = json.loads(primary["messages"][-1]["content"].rsplit("\n쪽 순서대로 삽입할 표·그림과 참고문헌:\n", 1)[1])
    require(len(display[0]) == count, "원 집필 요청의 도표 계획과 절 수 불일치")
    expected_figures = numbered_exhibits(display[0])
    if validation:
        require(manuscript["references"] == display[1], "원 집필 요청과 조판 참고문헌 불일치")
    calls = []
    for i, (item, draft, section) in enumerate(zip(handoff["sections"], drafts, manuscript["sections"], strict=True), 1):
        require(item["path"] == f"sections/{i:02d}", "절별 집필 순서 불일치")
        area = records / item["path"]
        req = read_json(area / "solar-request.json")
        resp = read_json(area / "solar-response.json")
        require(item["response_sha256"] == digest((area / "solar-response.json").read_bytes())
                and resp["request_sha256"] == digest((area / "solar-request.json").read_bytes())
                and resp["model"] == receipt["model"] and resp["finish_reason"] == "stop",
                "절별 Solar 요청·응답 연결 불일치")
        require([m["role"] for m in req["messages"]] == ["system", "user"] and "assembly" not in resp,
                "절별 집필에 이전 대화가 포함됨")
        packet = json.loads(req["messages"][1]["content"])
        require(packet["주제"] == draft["heading"], "다른 세션의 초고를 참조함")
        rule = plan[i - 1] if i <= len(plan) else {}
        if i == 7:
            rule = docking_review_rule(rule, docking)
            require(packet.get("도킹_원자료") == docking, "도킹 근거가 1차 집필 요청과 다름")
        if layout := rule.get("print_layout"):
            require(req["messages"][0]["content"] == layout["system"] and packet["요청"] == layout["request"]
                    and packet["추가_검산"][:len(layout["checks"])] == layout["checks"],
                    "독립 집필의 인쇄 교정 지시가 제출 스킬과 다름")
        require(packet["figures"] == expected_figures[i - 1], f"{i}절: 원 집필 계획과 도표 번호 불일치")
        # The nine-section writer builds these four sets of notes from the frozen evidence.
        # The per-section digests below compare their full content across sessions.
        if not validation or i not in (3, 7, 8, 9):
            require(packet["figures"] == rule["figs"] and packet["문단별_실험_노트"] == rule["paragraph_notes"]
                    and packet["캡션별_도표내용"] == rule["caption_notes"], "요청 자료가 절별 스킬과 다름")
        if validation:
            require(all(packet[key] for key in ("문단별_실험_노트", "캡션별_도표내용")), f"{i}절: 근거 노트 누락")
            actual = [{kind: {k: v for k, v in entry.items() if k != "caption"}}
                      for exhibit in section["exhibits"] for kind, entry in exhibit.items()]
            require(actual == display[0][i - 1], f"{i}절: 원 집필 요청과 조판된 도표·표 수치 불일치")
            if i == 3:
                require(packet["선별_판단근거"] == frozen_section_evidence(primary, "3_선별")["선별_판단근거"],
                        "선별 기준이 원자료와 다름")
            if i == 8:
                intervals = {k: v["intervals"] for k, v in validation.items()
                             if isinstance(v, dict) and isinstance(v.get("intervals"), list)}
                require(packet["구간별_실측"] == intervals, "실측 구간이 원자료와 다름")
        body = solar_json(resp["content"])
        if any(item.get("print_layout") for item in plan):
            issues = section_issues(i, body, packet["figures"], docking, validation)
            require(not issues, f"{i}절 원고 검산 실패: {issues}")
        captions = [next(iter(entry.values()))["caption"] for entry in section.get("exhibits", [])]
        require(body["heading"] == section["heading"] and body["paragraphs"] == section["paragraphs"]
                and body["captions"] == captions, "절별 응답과 조판된 제목·본문·캡션 불일치")
        if i == 1:
            require(body["title"] == manuscript["title"], "첫 절 응답과 제출 제목 불일치")
        anchored = [packet["figures"], packet["문단별_실험_노트"], packet["캡션별_도표내용"]]
        anchored.extend(packet[k] for k in ("도킹_원자료", "선별_판단근거", "구간별_실측") if k in packet)
        facts = json.dumps(anchored, ensure_ascii=False, separators=(",", ":")).encode()
        wording = [req["messages"][0]["content"],
                   {key: val for key, val in packet.items() if key not in
                    ("주제", "추가_검산", "figures", "문단별_실험_노트", "캡션별_도표내용", "도킹_원자료")}]
        style = json.dumps(wording, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode()
        calls.append({"section": i, "response_id": resp["id"], "request_sha256": resp["request_sha256"],
                      "section_facts_and_exhibit_notes_sha256": digest(facts),
                      "general_writing_instructions_sha256": digest(style)})
    return calls


def read_run(project, records, docx, current_skill_required=True):
    request = read_json(records / "solar-request.json")
    receipt = read_json(records / "solar-response.json")
    manifest = read_json(records / "manuscript.json")
    request_sha = digest((records / "solar-request.json").read_bytes())
    require(request_sha == receipt["request_sha256"], "집필 요청 체크섬 불일치")
    require([item["role"] for item in request["messages"]] == ["system", "user"]
            and "assembly" not in receipt, "이전 세션이나 부분 교정 기록이 포함됨")
    require(re.fullmatch(r"(?:upstage/)?solar-pro-?4(?:-\d{6})?", receipt["model"]),
            "Solar Pro 4 응답 모델을 확인할 수 없음")
    require(receipt["finish_reason"] == "stop", "새 집필 응답이 정상 종료되지 않음")
    current = len(manifest["sections"]) >= 9
    if current:
        skill = project / "skill/epp-glyt1-report/SKILL.md"
        # 스킬은 제출 뒤에도 고쳐 가므로, 과거 기록(참조 쪽)은 자기 스냅샷을 담고 있는지만 본다.
        # 새로 생성한 기록(복제본 쪽)은 그 복제본의 현행 스킬과 정확히 같아야 한다.
        snapshot = request["messages"][0]["content"]
        require(snapshot.startswith("---\nname: epp-glyt1-report"), "시스템 메시지에 epp-glyt1-report 스킬 스냅샷이 없음")
        require(not current_skill_required or snapshot == skill.read_text(encoding="utf-8-sig"),
                "제출 스킬과 Solar의 실제 시스템 메시지가 다름")
        require(re.fullmatch(r"(?:upstage/)?solar-pro-?4(?:-\d{6})?", request["model"]), "집필 요청 모델 불일치")

    with ZipFile(docx) as archive:
        document = ElementTree.fromstring(archive.read("word/document.xml"))
        printed = ["".join(p.itertext()) for p in document.iter(WORD + "t")]
        printed = packed_text("".join(printed))
        media = {digest(archive.read(name)) for name in archive.namelist() if name.startswith("word/media/")}
        if current:
            relationships = ElementTree.fromstring(archive.read("word/_rels/document.xml.rels"))
            embedded = {r.get("Id"): digest(archive.read("word/" + r.get("Target"))) for r in relationships
                        if r.get("Type", "").endswith("/image") and r.get("TargetMode") != "External"}
            blip = "{http://schemas.openxmlformats.org/drawingml/2006/main}blip"
            embed = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed"
            printed_figures = [embedded.get(node.get(embed)) for node in document.iter(blip)]
    printed_tables = [[[packed_text("".join(node.text or "" for node in cell.iter(WORD + "t")))
                        for cell in row.findall(WORD + "tc")] for row in table.findall(WORD + "tr")]
                      for table in document.iter(WORD + "tbl")]
    exhibits = []
    sections = []
    expected_tables = []
    for sec in manifest["sections"]:
        sections.append(sec["paragraphs"])
        for paragraph in sec["paragraphs"]:
            require(packed_text(paragraph) in printed, "Solar 문단과 실제 Word 본문 불일치")
        for exhibit in sec.get("exhibits", []):
            kind, entry = next(iter(exhibit.items()))
            if current:
                require(packed_text(entry["caption"]) in printed, f"Word에 Solar의 도표 캡션 누락: {entry['caption']}")
            sources = entry["source"] if isinstance(entry["source"], list) else [entry["source"]]
            item = {"type": kind, "sources": {s: digest((project / s).read_bytes()) for s in sources}}
            if kind == "figure":
                binary = digest((project / entry["path"]).read_bytes())
                require(binary in media, f"Word에 원본 그림 누락: {entry['path']}")
                item.update(path=entry["path"], sha256=binary)
            else:
                require(kind == "table", "지원하지 않는 도표 종류")
                item.update(headers=entry["headers"], rows=entry["rows"])
                expected_tables.append([[packed_text(cell) for cell in row] for row in [entry["headers"], *entry["rows"]]])
                for row in [entry["headers"], *entry["rows"]]:
                    require(packed_text("".join(row)) in printed, "계획한 표와 Word 셀 불일치")
            exhibits.append(item)
    if current:
        require(expected_tables == printed_tables, "원자료와 Word의 표 순서·행·열·셀 불일치")
        require(printed_figures == [e["sha256"] for e in exhibits if e["type"] == "figure"],
                "원자료와 Word 본문의 그림 번호·순서 불일치")
        require(all(packed_text(value) in printed for value in [manifest["title"], *(s["heading"] for s in manifest["sections"])]),
                "Word의 제목·절 제목이 원고와 다름")
    # Service aliases differ. Preserve the wire hash and compare every other request field.
    core = {k: v for k, v in request.items() if k != "model"}
    input_hash = digest(json.dumps(core, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode())
    return {"id": receipt["id"], "model": receipt["model"], "provider": receipt["provider"],
            "request_sha256": request_sha, "sections": sections, "exhibits": exhibits,
            "request_model": request["model"], "scientific_request_sha256": input_hash,
            "docx_sha256": digest(docx.read_bytes()), "section_calls": section_receipts(project, records, receipt, manifest)}


def regenerated_input_hash(project):
    # Import the clone's generator so paths resolve to the clone's skill and experiment.
    # make_request reads the input files and never calls the API.
    code = (
        "import hashlib,json,sys;sys.path.insert(0,'report');from generate_report import make_request;"
        "r=make_request(None);del r['model'];"
        "print(hashlib.sha256(json.dumps(r,ensure_ascii=False,sort_keys=True,separators=(',',':')).encode()).hexdigest())"
    )
    return subprocess.check_output([sys.executable, "-B", "-X", "utf8", "-c", code], cwd=project, text=True).strip()


def compare(args):
    clone = args.clone.resolve()
    require(clone != ROOT and Path(git(clone, "rev-parse", "--show-toplevel")).resolve() == clone,
            "별도 복제본의 루트가 필요합니다.")
    current = len(read_json(args.reference / "manuscript.json")["sections"]) >= 9
    names = git(clone, "ls-tree", "-r", "-z", "--name-only", "HEAD").split("\0")
    forbidden = [n for n in names if n.startswith("report/작성기록/") or
                 re.fullmatch(r"report/[^/]+\.(?:docx|pdf)", n, re.IGNORECASE)]
    if not current:
        require(not forbidden, "독립 집필 커밋에 이전 원고 또는 작성 기록이 있음")
    require(not git(clone, "status", "--porcelain", "--untracked-files=all"),
            "독립 복제본의 작업 트리가 수정됨. 새 결과는 복제본 밖에 저장하세요.")
    reference = read_run(ROOT, args.reference, args.reference_docx, current_skill_required=False)
    fresh = read_run(clone, args.fresh, args.fresh_docx)
    require(reference["id"] != fresh["id"], "두 파일이 같은 응답 ID를 사용함")
    if current:
        old_skill = read_json(args.reference / "solar-request.json")["messages"][0]["content"]
        require(old_skill == read_json(args.fresh / "solar-request.json")["messages"][0]["content"],
                "참조 기록과 새 기록이 서로 다른 스킬 판으로 집필됨. 스킬을 고친 뒤에는 같은 스킬 커밋의 두 생성 기록끼리 비교한다")
    require(reference["scientific_request_sha256"] == fresh["scientific_request_sha256"], "두 집필 입력이 다름")
    if current:
        require(fresh["scientific_request_sha256"] == regenerated_input_hash(clone),
                "새 절·도표·스킬·원자료 요청을 복제본에서 재구성한 결과 불일치")
    else:
        require(reference["request_sha256"] == fresh["request_sha256"], "두 집필 요청 체크섬 불일치")
    ids = [value for run in (reference, fresh)
           for value in [run["id"], *(item["response_id"] for item in run["section_calls"])]]
    require(len(ids) == len(set(ids)), "이전 Solar 응답을 재사용함")
    require([r["section_facts_and_exhibit_notes_sha256"] for r in reference["section_calls"]] ==
            [r["section_facts_and_exhibit_notes_sha256"] for r in fresh["section_calls"]], "절별 과학적 근거·도표 노트가 달라짐")
    different_style = [a["section"] for a, b in zip(reference["section_calls"], fresh["section_calls"], strict=True)
                       if a["general_writing_instructions_sha256"] != b["general_writing_instructions_sha256"]]
    require(reference["exhibits"] == fresh["exhibits"], "도표, 수치 표 또는 인용한 원자료가 다름")
    require(reference["exhibits"], "검증할 도표가 없음")

    funnel = {r["stage"]: r for r in rows(clone, "scaffold_quota/screening_funnel.csv")}
    candidates = rows(clone, "selection_audit/admet_scenario_candidates.csv")
    activity = [r["molecule_id"] for r in sorted(rows(clone, "candidate_comparison/candidates.csv"),
                                                  key=lambda r: int(r["rank"]))]
    def ranked(scenario):
        return [r["molecule_id"] for r in sorted((r for r in candidates if r["scenario"] == scenario),
                                                 key=lambda r: int(r["panel_rank"]))]
    fixed, median = ranked("fixed"), ranked("median")
    overlap = set(fixed) & set(median)
    require(len(overlap) == 1, "고정/중앙값 상위 세 후보 교집합이 달라짐")
    priority = next(iter(overlap))
    generated = next(r for r in rows(clone, "generative/novelty_by_stage.csv") if r["stage"] == "qualified")
    external = next(r for r in rows(clone, "external_libraries/added_coverage.csv")
                    if (r["cohort"], r["stage"]) == ("external_union", "qualified"))
    sources = reference["exhibits"]
    seed_file = "generative/seed_sensitivity/summary.csv"
    seed_table = next(e for e in sources if e["type"] == "table" and "experiment/" + seed_file in e["sources"])
    expected = []
    for r in rows(clone, seed_file):
        ident = "중복 제거 합계" if r["seed_id"] == "deduplicated_union" else r["seed_id"]
        expected.append([ident, r["draws"], r["qualified_scaffolds"], r["absent_from_chembl37"],
                         r["absent_from_chembl37_and_original_all_generated"]])
    require(seed_table["rows"] == expected, "네 시드 비교표의 행별 수치가 실험 CSV와 다름")
    priorities = rows(clone, "selection_audit/finalist_decisions.csv")
    lead = next(r for r in priorities if r["molecule_id"] == priority)
    require(fixed == [r["molecule_id"] for r in sorted(
        (r for r in priorities if r["scenario"] == "fixed"), key=lambda r: int(r["panel_rank"]))],
        "선발 기록 두 파일의 최종 후보 ID 또는 순위가 다름")
    delta = [format(float(lead[field]), ".2f") for field in ("delta_rf", "delta_chemprop", "delta_multitask")]
    requirements = {
        "모든 등록 ID": funnel["all_release_ids"]["count"],
        "두 모델이 모두 평가한 ID": funnel["both_models_scored"]["count"],
        "공통 물성 통과 모분자": funnel["physicochemical"]["count"],
        "한 시드에서 만든 ChEMBL 밖 고유 골격": generated["scaffolds_absent_from_release"],
        "외부 자료에서 추가된 고유 골격": external["new_scaffolds_vs_chembl_and_reinvent"],
    }
    counterexamples = {}
    if (clone / "experiment/selection_audit/priority_sensitivity.csv").is_file():
        pool = rows(clone, "selection_audit/priority_sensitivity.csv")
        alternate = {r["admet_rule"]: r for r in pool if r["ranking_model"] == "Chemprop"
                     and float(r["min_nearest_train_similarity"]) == .30}
        excluded = min(float(r["min_nearest_train_similarity"]) for r in pool
                       if r["priority_status"] == "below_similarity_minimum")
        replay = {r["method"]: r for r in rows(clone, "retrospective_enrichment/metrics_operational.csv")
                  if (r["cohort"], r["panel"], r["budget"]) == ("all", "random", "top_1pct")}
        held = next(r for r in rows(clone, "glyt2_selectivity/pair_document_evaluation.csv")
                    if r["model"] == "rf" and r["document_id"] == "all")
        counterexamples = {
            3: [replay["rf_score"]["active_hits"] + "/" + replay["rf_score"]["n_active"],
                replay["scaffold_rf"]["eligible_active"] + "/" + replay["scaffold_rf"]["n_active"]],
            5: [alternate[k]["priority_rank"] for k in ("fixed", "median")] + [str(excluded)],
            6: [held["direction_agrees"] + "/" + held["pairs"],
                held["glyt2_favored_correct"] + "/" + held["glyt2_favored_n"]],
        }
    paired_area = "selection_audit/whole_library_model_comparison/"
    direct = []
    if any(e.get("path", "").endswith("/finalist_rank_comparison.png") for e in sources):
        direct = [r for r in rows(clone, paired_area + "comparison.csv")
                  if r["activity_gate"] == r["rank_model"] == "Chemprop" and r["admet_rule"] in ("fixed", "Chemprop_median")]
        require(len(direct) == 2, "전수 Chemprop 고정·해당 후보군 중앙값 순위가 모두 필요")
        counterexamples[5].extend(r[k] for r in direct for k in ("priority_rank", "after_scaffold_cap"))
        observed = rows(clone, paired_area + "paired_uptake/same_assay_pairs.csv")
        opposite = [r for r in observed if r["models_disagree"] == "True"]
        matches = [sum(r["correct_if_discordant"] == model for r in opposite) for model in ("RF","Chemprop")]
        counterexamples[7] = [str(n) for n in (len(observed), len(opposite), *matches)]
    checks = {}
    if current:
        require(len(direct) == 2, "현행 제출판의 Chemprop 고정·중앙값 순위 도표 누락")
        admet = next(r for r in rows(clone, "selection_audit/admet_scenario_counts.csv") if r["scenario"] == "fixed")
        stages = [funnel[k]["count"] for k in ("all_release_ids", "both_models_scored", "unique_external_parents",
                                                "nearest_train_support", "physicochemical", "ro5_cap3")]
        stages.extend(admet[k] for k in ("admet_pass", "after_scaffold_cap", "final_candidates"))
        poses = rows(clone, "docking_8wfj_disagreement/background_rate.csv")
        pocket = {}
        for group in ("disagreement_40", "prior_candidate"):
            subset = [r for r in poses if r["group"] == group]
            require(len(subset) == len({r["molecule_id"] for r in subset}) > 0, "도킹 분모에 빈 집합 또는 중복")
            pocket[group] = [sum(int(r["meets"]) for r in subset), len(subset)]
        candidate_count = len({r["molecule_id"] for r in poses if r["group"] in pocket})
        require(candidate_count == sum(n for _, n in pocket.values()), "도킹 대조 두 집합이 겹침")
        fech = read_json(clone / "experiment/fech_offtarget/summary.json")["sets"]
        required_by_section = {
            3: stages,
            5: [str(r[k]) for r in direct for k in ("priority_rank", "after_scaffold_cap")],
            6: delta,
            7: [str(candidate_count), *(str(v) for pair in pocket.values() for v in pair)],
            9: [str(fech["qualified"]["denominator"]), str(fech["qualified"]["grades"]["E"])],
        }
    for name, run in (("submitted", reference), ("independent", fresh)):
        text = packed_text(" ".join(p for section in run["sections"] for p in section))
        opening = packed_text(" ".join(run["sections"][0]))
        require(priority in opening and re.search("먼저|우선|첫실험|첫측정|1차|첫검증", opening),
                f"{name}: 첫 장에서 실험 우선 후보를 확인할 수 없음")
        measurement = [p for sec in run["sections"] for p in sec
                       if all(t in p for t in ("GlyT1", "GlyT2")) and "흡수" in p
                       and re.search("실험|측정|실측|검증", p)]
        require(measurement, f"{name}: 두 수송체의 흡수 비교 실험 결론 누락")
        counts = {k: bool(re.search(r"(?<!\d)" + re.escape(v) + r"(?!\d)", text))
                  for k, v in requirements.items()}
        chart = "experiment/selection_audit/" + ("screening_docking_path.png" if current else "screening_branches.png")
        in_funnel = {k: chart for k in list(requirements)[:3] if not counts[k]
                     and any(e.get("path") == chart for e in sources)}
        checks[name] = {"opening_names_priority": priority, "counts_explicit_in_prose": counts,
                        "counts_shown_in_shared_funnel_only": in_funnel,
                        "fixed_finalists_named_in_prose": [c for c in fixed if c in text],
                        "lead_deltas_present_in_prose": [float(v) for v in delta if v in text],
                        "proposed_experiment_words": measurement[-1]}
        field = "counterexample_values_in_literal_numeric_format" if current else "counterexample_values_explicit_in_section"
        checks[name][field] = {
            str(number): {value: bool(re.search(r"(?<!\d)" + re.escape(value) + r"(?!\d)",
                                                packed_text(" ".join(run["sections"][number-1]))))
                          for value in values}
            for number, values in counterexamples.items()}
        require(all(present or k in in_funnel for k, present in counts.items()), f"{name}: 핵심 수치 누락 {counts}")
        require(checks[name]["fixed_finalists_named_in_prose"] == fixed, f"{name}: 최종 후보 ID 누락")
        if current:
            for number, values in required_by_section.items():
                section = packed_text(" ".join(run["sections"][number-1]))
                missing = [v for v in values if not re.search(r"(?<!\d)" + re.escape(v) + r"(?!\d)", section)]
                require(not missing, f"{name}: {number}절 원자료 수치 누락 {missing}")
            fixed_rank, median_rank = fixed.index(priority) + 1, median.index(priority) + 1
            require(bool(re.search(rf"고정[^.!?]{{0,36}}?(?<!\d){fixed_rank}위", opening))
                    and bool(re.search(rf"중앙값[^.!?]{{0,30}}?(?<!\d){median_rank}위", opening)),
                    f"{name}: 첫 후보의 고정·중앙값 순위와 원자료가 다름")
            checks[name]["section_values_confirmed_from_experiment"] = required_by_section
    public_keys = ["id", "provider", "model", "request_model", "request_sha256", "scientific_request_sha256",
                   "docx_sha256", "section_calls"]
    return {"passed": True, "clean_input_commit": git(clone, "rev-parse", "HEAD"),
            "clean_input_tracked_files": sum(bool(n) for n in names), "clean_tree_after_generation": True,
            "tracked_prior_report_or_receipt_count": len(forbidden),
            **({"prior_reports_or_receipts_in_input_commit": forbidden} if not current else {}),
            "original_request_regenerated_from_clone_experiments_and_skill": current,
            "same_wire_request_hash": reference["request_sha256"] == fresh["request_sha256"],
            "section_count_per_run": len(fresh["sections"]),
            "submitted": {k: reference[k] for k in public_keys},
            "independent": {k: fresh[k] for k in public_keys}, "same_request_distinct_api_responses": True,
            "sections_with_different_generic_copyediting_instructions": different_style,
            "source_expected_core_counts": requirements, "actual_prose_checks": checks,
            "source_ranked_panels": {"activity": activity, "fixed_admet": fixed, "median_admet": median},
            "priority_common_to_both_top_threes": {"id": priority, "fixed_rank": fixed.index(priority) + 1,
                                                   "median_rank": median.index(priority) + 1,
                                                   "predicted_delta_rf_chemprop_multitask": delta},
            "four_seed_table_rows_checked_against_source": len(expected),
            "priority_candidate_trace_from_individual_records": trace_candidate(clone, lead),
            "selection_funnel": [{k: r[k] for k in ("stage", "unit", "count", "scaffold_groups")} for r in funnel.values()],
            "same_exhibits_verified_in_both_docx": sources}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("clone", "reference", "fresh", "reference-docx", "fresh-docx", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    result = compare(args)
    args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"독립 Solar 응답·원자료·도표 검증 완료 ({len(result['same_exhibits_verified_in_both_docx'])}개 도표).")
