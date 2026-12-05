"""Compare a submitted Solar report with a stateless new generation from a clean clone."""

import argparse
import csv
import gzip
import hashlib
import json
import re
import subprocess
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

from generate_report import docking_review_context, docking_review_rule, section_issues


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


def section_receipts(project, records, receipt, manuscript):
    handoff = read_json(records / "section-completion.json")
    require(handoff["primary_request_sha256"] == receipt["request_sha256"], "절 집필과 1차 요청의 연결 불일치")
    rules = "skill/epp-glyt1-report/references/section_review.json"
    require(handoff["review_plan_sha256"] == digest((project / rules).read_bytes()), "스킬의 절별 집필 기준 불일치")
    plan = read_json(project / rules)
    docking = docking_review_context(read_json(records / "solar-request.json"))
    drafts = solar_json(receipt["content"])["sections"]
    require(len(drafts) == len(handoff["sections"]) == len(manuscript["sections"]) == 7, "7개 절 대응 불일치")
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
        rule = plan[i - 1]
        if i == 7:
            rule = docking_review_rule(rule, docking)
            require(packet.get("도킹_원자료") == docking, "도킹 근거가 1차 집필 요청과 다름")
        if layout := rule.get("print_layout"):
            require(req["messages"][0]["content"] == layout["system"] and packet["요청"] == layout["request"]
                    and packet["추가_검산"][:len(layout["checks"])] == layout["checks"],
                    "독립 집필의 인쇄 교정 지시가 제출 스킬과 다름")
        require(packet["figures"] == rule["figs"] and packet["문단별_실험_노트"] == rule["paragraph_notes"]
                and packet["캡션별_도표내용"] == rule["caption_notes"], "요청 자료가 절별 스킬과 다름")
        body = solar_json(resp["content"])
        if any(item.get("print_layout") for item in plan):
            issues = section_issues(i, body, rule["figs"], docking)
            require(not issues, f"{i}절 원고 검산 실패: {issues}")
        captions = [next(iter(entry.values()))["caption"] for entry in section.get("exhibits", [])]
        require(body["heading"] == section["heading"] and body["paragraphs"] == section["paragraphs"]
                and body["captions"] == captions, "절별 응답과 조판된 제목·본문·캡션 불일치")
        if i == 1:
            require(body["title"] == manuscript["title"], "첫 절 응답과 제출 제목 불일치")
        anchored = [packet["figures"], packet["문단별_실험_노트"], packet["캡션별_도표내용"]]
        if i == 7 and docking:
            anchored.append(docking)
        facts = json.dumps(anchored, ensure_ascii=False, separators=(",", ":")).encode()
        wording = [req["messages"][0]["content"],
                   {key: val for key, val in packet.items() if key not in
                    ("주제", "추가_검산", "figures", "문단별_실험_노트", "캡션별_도표내용", "도킹_원자료")}]
        style = json.dumps(wording, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode()
        calls.append({"section": i, "response_id": resp["id"], "request_sha256": resp["request_sha256"],
                      "section_facts_and_exhibit_notes_sha256": digest(facts),
                      "general_writing_instructions_sha256": digest(style)})
    return calls


def read_run(project, records, docx):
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

    with ZipFile(docx) as archive:
        document = ElementTree.fromstring(archive.read("word/document.xml"))
        printed = ["".join(p.itertext()) for p in document.iter(WORD + "t")]
        printed = packed_text("".join(printed))
        media = {digest(archive.read(name)) for name in archive.namelist() if name.startswith("word/media/")}
    exhibits = []
    sections = []
    for sec in manifest["sections"]:
        sections.append(sec["paragraphs"])
        for paragraph in sec["paragraphs"]:
            require(packed_text(paragraph) in printed, "Solar 문단과 실제 Word 본문 불일치")
        for exhibit in sec.get("exhibits", []):
            kind, entry = next(iter(exhibit.items()))
            sources = entry["source"] if isinstance(entry["source"], list) else [entry["source"]]
            item = {"type": kind, "sources": {s: digest((project / s).read_bytes()) for s in sources}}
            if kind == "figure":
                binary = digest((project / entry["path"]).read_bytes())
                require(binary in media, f"Word에 원본 그림 누락: {entry['path']}")
                item.update(path=entry["path"], sha256=binary)
            else:
                require(kind == "table", "지원하지 않는 도표 종류")
                item.update(headers=entry["headers"], rows=entry["rows"])
                for row in [entry["headers"], *entry["rows"]]:
                    require(packed_text("".join(row)) in printed, "계획한 표와 Word 셀 불일치")
            exhibits.append(item)
    return {"id": receipt["id"], "model": receipt["model"], "provider": receipt["provider"],
            "request_sha256": request_sha, "sections": sections, "exhibits": exhibits,
            "docx_sha256": digest(docx.read_bytes()), "section_calls": section_receipts(project, records, receipt, manifest)}


def compare(args):
    clone = args.clone.resolve()
    names = git(clone, "ls-tree", "-r", "-z", "--name-only", "HEAD").split("\0")
    forbidden = [n for n in names if n.startswith("report/작성기록/") or
                 re.fullmatch(r"report/[^/]+\.(?:docx|pdf)", n, re.IGNORECASE)]
    require(not forbidden, "독립 집필 커밋에 이전 원고 또는 작성 기록이 있음")
    require(not git(clone, "status", "--porcelain", "--untracked-files=all"),
            "독립 복제본의 작업 트리가 수정됨. 새 결과는 복제본 밖에 저장하세요.")
    reference = read_run(ROOT, args.reference, args.reference_docx)
    fresh = read_run(clone, args.fresh, args.fresh_docx)
    require(reference["id"] != fresh["id"], "두 파일이 같은 응답 ID를 사용함")
    require(reference["request_sha256"] == fresh["request_sha256"], "두 집필 입력이 다름")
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
    for name, run in (("submitted", reference), ("independent", fresh)):
        text = packed_text(" ".join(p for section in run["sections"] for p in section))
        opening = packed_text(" ".join(run["sections"][0]))
        require(priority in opening and re.search("먼저|우선|첫실험|1차|첫검증", opening),
                f"{name}: 첫 장에서 실험 우선 후보를 확인할 수 없음")
        measurement = [p for sec in run["sections"] for p in sec
                       if all(t in p for t in ("GlyT1", "GlyT2")) and "흡수" in p
                       and re.search("실험|측정|실측|검증", p)]
        require(measurement, f"{name}: 두 수송체의 흡수 비교 실험 결론 누락")
        counts = {k: bool(re.search(r"(?<!\d)" + re.escape(v) + r"(?!\d)", text))
                  for k, v in requirements.items()}
        chart = "experiment/selection_audit/screening_branches.png"
        in_funnel = {k: chart for k in list(requirements)[:3] if not counts[k]
                     and any(e.get("path") == chart for e in sources)}
        checks[name] = {"opening_names_priority": priority, "counts_explicit_in_prose": counts,
                        "counts_shown_in_shared_funnel_only": in_funnel,
                        "fixed_finalists_named_in_prose": [c for c in fixed if c in text],
                        "lead_deltas_present_in_prose": [float(v) for v in delta if v in text],
                        "proposed_experiment_words": measurement[-1]}
        checks[name]["counterexample_values_explicit_in_section"] = {
            str(number): {value: bool(re.search(r"(?<!\d)" + re.escape(value) + r"(?!\d)",
                                                packed_text(" ".join(run["sections"][number-1]))))
                          for value in values}
            for number, values in counterexamples.items()}
        require(all(present or k in in_funnel for k, present in counts.items()), f"{name}: 핵심 수치 누락 {counts}")
        require(checks[name]["fixed_finalists_named_in_prose"] == fixed, f"{name}: 최종 후보 ID 누락")
    public_keys = ["id", "provider", "model", "request_sha256", "docx_sha256", "section_calls"]
    return {"passed": True, "clean_input_commit": git(clone, "rev-parse", "HEAD"),
            "clean_input_tracked_files": sum(bool(n) for n in names), "clean_tree_after_generation": True,
            "prior_reports_or_receipts_in_input_commit": forbidden,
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
