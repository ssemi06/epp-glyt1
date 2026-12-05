"""Build the W13 selection workbook and ADMET comparison from the archived calculations."""
import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd
import xlsxwriter
from rank_admet import build as rank_admet_scenarios


HERE = Path(__file__).resolve().parent
EXP = HERE.parent
BOOK = "선별_단계_감사.xlsx"
GATE = "admet_gate.json"
RULES = (
    ("hERG", "lt", 0.5, "hERG 차단 양성 점수", "hERG 차단 위험 비교"),
    ("AMES", "lt", 0.5, "Ames 변이원성 양성 점수", "변이원성 위험 비교"),
    ("DILI", "lt", 0.5, "약물유발 간손상 양성 점수", "간손상 위험 비교"),
    ("CYP3A4_Veith", "lt", 0.5, "CYP3A4 억제 양성 점수", "대사 상호작용 위험 비교"),
    ("Solubility_AqSolDB", "ge", -5.0, "예측 수용해도 log₁₀(mol/L)", "기존 ESOL 선별 하한과 같은 수치로 비교"),
)
STAGES = {
    "all_release_ids": "ChEMBL 37에 등록된 모든 화합물 ID",
    "with_canonical_smiles": "공식 구조 파일에 canonical SMILES가 있는 ID",
    "both_models_scored": "RF와 Chemprop 모두 유한한 예측값이 있는 ID",
    "external_after_reference_and_known_GlyT1": "비토퍼틴과 사람 GlyT1 기측정 구조 제외",
    "eligible_chemical_scope": "지원 원소, 중원자 6~80개",
    "unique_external_parents": "모분자 연결성 중복 시 가장 작은 숫자 ChEMBL ID 유지",
    "predicted_activity": "RF 예측 pIC₅₀ ≥ 6.5",
    "bitopertin_dissimilarity": "비토퍼틴과 Tanimoto ≤ 0.45이며 골격이 다름",
    "nearest_train_support": "최근접 학습 구조와 Tanimoto ≥ 0.30",
    "physicochemical": "MW ≤ 550, −1 ≤ logP ≤ 5, TPSA ≤ 140, ESOL ≥ −5",
    "ro5_pass": "MW > 500, logP > 5, HBD > 5, HBA > 10 중 위반 1개 이하",
    "ro5_cap3": "Ro5 통과 후 RF 예측값·최근접 유사도 내림차순, 숫자 ID 오름차순으로 골격당 최대 3개",
    "top_representatives": "같은 정렬로 보존한 모분자 중 상위 3개",
}
DECISIONS = {
    "failed_nearest_train_support": "최근접 학습 구조 유사도 0.30 미만",
    "duplicate_parent_connectivity": "모분자 연결성 중복",
    "failed_predicted_activity": "예측 pIC₅₀ 6.5 미만",
    "outside_heavy_atom_range": "중원자 수 6~80개 범위 밖",
    "failed_physicochemical": "물성 기준 미달",
    "missing_canonical_smiles": "구조식 미제공",
    "retained_below_final_three": "골격 상한 통과, 최종 3위 밖",
    "excluded_scaffold_cap3": "골격당 최대 3개 초과",
    "inorganic_or_unsupported_element": "무기물·미지원 원소",
    "known_human_GlyT1_record": "사람 GlyT1 기측정",
    "failed_bitopertin_dissimilarity": "비토퍼틴 유사도 상한 초과 또는 같은 골격",
    "unscorable_invalid_smiles": "구조 해석 실패",
    "unscorable_standardize_error:AtomValenceException": "표준화 원자가 오류",
    "unscorable_standardize_error:KekulizeException": "표준화 방향족 처리 오류",
    "bitopertin_reference": "참조물질",
    "selected": "최종 선발",
}


def read_json(path):
    return json.loads((EXP / path).read_text(encoding="utf-8"))


def compute_gates():
    parents = pd.read_csv(EXP / "scaffold_quota/parent_decisions.csv.gz").set_index("molecule_id")
    prediction_file = EXP / "admet_full/predictions.csv.gz"
    manifest = read_json("admet_full/predict_manifest.json")
    with prediction_file.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != manifest["output_sha256"]:
            raise ValueError("ADMET predictions differ from their manifest")
    endpoints = [r[0] for r in RULES]
    pred = pd.read_csv(prediction_file, usecols=["role", "molecule_id", *endpoints], float_precision="round_trip")
    pred = pred.loc[pred.role == "qualified"].set_index("molecule_id")
    if (not parents.index.is_unique or not pred.index.is_unique or len(pred) != manifest["qualified"]
            or not parents.index.symmetric_difference(pred.index).empty):
        raise ValueError("Different IDs in the qualified pool and ADMET predictions")
    values = pred.loc[parents.index, endpoints]
    if not np.isfinite(values.to_numpy()).all():
        raise ValueError("Nonfinite ADMET endpoint")
    median = values.median()
    thresholds = [dict(endpoint=k, operator=op, value=v, label=l, reason=why) for k, op, v, l, why in RULES]
    failures = []
    leads = parents.index[parents.primary_cap3_status.eq("selected")]
    summaries = []
    for bounds in (pd.Series({r[0]: r[2] for r in RULES}), median):
        failed = pd.DataFrame({k: values[k].ge(bounds[k]) if op == "lt" else values[k].lt(bounds[k])
                               for k, op, *_ in RULES}, index=values.index)
        passed = ~failed.any(axis=1)
        summaries.append({"passed_all": int(passed.sum()), "per_endpoint_excluded": failed.sum().to_dict(),
                          "leads_pass": passed.loc[leads].to_dict()})
        failures.append(failed)
    gate = {"input_parents": len(parents), **summaries[0], "excluded": len(parents) - summaries[0]["passed_all"],
            "thresholds": thresholds, "relative_gate": {"rule": "Same endpoints at the unrounded medians of the qualified parents.",
            "thresholds": median.to_dict(), **summaries[1]},
            "predictions_sha256": manifest["output_sha256"],
            "note": "Two post-selection comparison scenarios on the same qualified cohort. Neither changes the recorded primary selection."}
    flags = pd.DataFrame({
        "ChEMBL_ID": parents.index, "Murcko_골격": parents.scaffold,
        "RF_예측_순위": parents.qualified_rank, "골격내_순위": parents.within_scaffold_rank_after_ro5,
        "Ro5_위반수": parents.violation_count, "Ro5_제외": parents.ro5_status.ne("pass").astype(int),
        "골격3개상한_제외": parents.primary_cap3_status.eq("excluded_scaffold_cap").astype(int),
    }, index=parents.index)
    for endpoint in endpoints:
        flags["A_" + endpoint + "_제외"] = failures[0][endpoint].astype(int)
    flags["A_ADMET_종합_제외"] = failures[0].any(axis=1).astype(int)
    flags["B_ADMET_종합_제외"] = failures[1].any(axis=1).astype(int)
    flags["본분석_최종선발"] = parents.primary_cap3_status.eq("selected").astype(int)
    for endpoint in endpoints:
        flags[endpoint + "_예측값"] = values[endpoint]
        flags["B_" + endpoint + "_제외"] = failures[1][endpoint].astype(int)
    if len(leads) != 3 or not parents.qualified_rank.is_monotonic_increasing:
        raise ValueError("Unexpected primary candidates or ranking")
    return gate, flags


def sheet(workbook, name, title, explanation, headers, widths):
    ws = workbook.add_worksheet(name)
    last = len(headers) - 1
    ws.merge_range(0, 0, 0, last, title, workbook.title_style)
    ws.merge_range(1, 0, 1, last, explanation, workbook.note_style)
    ws.set_row(0, 27)
    ws.set_row(1, 40)
    for col, width in enumerate(widths):
        ws.set_column(col, col, width)
    ws.write_row(3, 0, headers, workbook.head_style)
    ws.freeze_panes(4, 1)
    return ws


def numbers(workbook, funnel, gate):
    ws = sheet(workbook, "단계별_집계", "ChEMBL 37의 전수 선별",
               "본 분석은 13개 행이다. 첫 행은 모집단이며 이후 12개 단계에서 조건을 적용한다. 아래 두 ADMET 행은 각각 물성 통과 모분자에서 출발한다.",
               ["순서", "단계", "적용 규칙", "단위", "입력 수", "통과 수", "제외 수", "고유 골격 수"], [10, 42, 85, 16, 16, 16, 16, 18])
    previous = None
    for i, rec in enumerate(funnel.itertuples(index=False), start=4):
        ws.write_row(i, 0, [rec.order, rec.stage, STAGES[rec.stage], rec.unit, previous, rec.count])
        if previous is not None:
            ws.write_formula(i, 6, f"=E{i+1}-F{i+1}", None, previous-rec.count)
        if pd.notna(rec.scaffold_groups):
            ws.write_number(i, 7, rec.scaffold_groups)
        previous = rec.count
    i = len(funnel) + 5
    for scenario, summary in (("A", gate), ("B", gate["relative_gate"])):
        ws.write_row(i, 0, ["별도 비교", "ADMET " + scenario, "ADMET_기준 시트의 5개 조건 동시 적용",
                            "unique_parent", gate["input_parents"], summary["passed_all"]])
        ws.write_formula(i, 6, f"=E{i+1}-F{i+1}", None, gate["input_parents"]-summary["passed_all"])
        i += 1

    ws = sheet(workbook, "판정사유별_ID수", "전체 ID의 최종 판정", "원자료는 scaffold_quota/id_decisions.csv.gz, 집계는 scaffold_quota/decision_counts.csv이다.",
               ["판정", "뜻", "ID 수"], [60, 54, 20])
    decisions = pd.read_csv(EXP / "scaffold_quota/decision_counts.csv").sort_values("id_count", ascending=False)
    for i, row in enumerate(decisions.itertuples(index=False), start=4):
        ws.write_row(i, 0, [row.decision, DECISIONS[row.decision], row.id_count])
    n = len(decisions) + 4
    expected = read_json("full_library/source_manifest.json")["distinct_compound_ids"]
    total = int(decisions.id_count.sum())
    if total != expected or funnel.iloc[0]["count"] != expected:
        raise ValueError("Decision counts or funnel differ from the release inventory")
    ws.write(n, 0, "합계")
    ws.write_formula(n, 2, f"=SUM(C5:C{n})", None, total)
    ws.write_row(n+1, 0, ["공식 등록 수", "", expected])
    ws.write(n+2, 0, "차이")
    ws.write_formula(n+2, 2, f"=C{n+1}-C{n+2}", None, total-expected)

    ro5 = pd.read_csv(EXP / "ro5_audit/counts.csv", dtype=str).fillna("")
    ws = sheet(workbook, "Ro5_위반집계", "전체 ID의 Lipinski 위반 수",
               "MW > 500, logP > 5, HBD > 5, HBA > 10을 각각 1회로 세고 위반 1회 이하를 통과시켰다. 평가 불가 행의 위반 수는 비어 있다.",
               list(ro5.columns), [20, 20, 56, 20])
    for i, (status, count, reason, ids) in enumerate(ro5.itertuples(index=False, name=None), start=4):
        ws.write_row(i, 0, [status, int(count) if count else None, reason, int(ids)])


def admet_sheets(workbook, gate, flags):
    ws = sheet(workbook, "ADMET_기준", "ADMET-AI 예측에 따른 두 비교 시나리오",
               "A는 명목 기준점, B는 같은 24,962개 모분자의 반올림 전 중앙값을 적용한다. 분류값은 양성 클래스 점수다. 항목별 제외 수에는 중복이 있다.",
               ["항목", "예측하는 성질", "통과 조건", "A 기준", "A 제외 수", "B 기준", "B 제외 수", "비교 이유"], [25, 35, 15, 16, 16, 20, 16, 58])
    relative = gate["relative_gate"]
    for i, (k, op, v, label, reason) in enumerate(RULES, start=4):
        ws.write_row(i, 0, [k, label, "미만" if op == "lt" else "이상", v, gate["per_endpoint_excluded"][k],
                            relative["thresholds"][k], relative["per_endpoint_excluded"][k], reason])
    ws.write_row(10, 0, ["입력 모분자", None, None, None, gate["input_parents"], None, gate["input_parents"]])
    ws.write_row(11, 0, ["모든 조건 통과", None, None, None, gate["passed_all"], None, relative["passed_all"]])
    ws.write(12, 0, "한 항목 이상 위반")
    ws.write_formula(12, 4, "=E11-E12", None, gate["excluded"])
    ws.write_formula(12, 6, "=G11-G12", None, gate["input_parents"]-relative["passed_all"])
    for i, idx in enumerate(gate["leads_pass"], start=15):
        ws.write(i, 0, idx)
        ws.write(i, 4, "통과" if gate["leads_pass"][idx] else "제외")
        ws.write(i, 6, "통과" if relative["leads_pass"][idx] else "제외")
    scenarios = rank_admet_scenarios(gate)
    names = {"fixed": "A · 명목 기준", "median": "B · 중앙값"}
    ws.merge_range(19, 0, 19, 7, "ADMET을 선별 조건으로 적용했을 때의 모분자·골격 수", workbook.title_style)
    ws.write_row(20, 0, ["시나리오", "입력 모분자", "ADMET 통과", "Ro5도 통과", "골격별 상한 통과",
                         "보존한 골격", "최종 선발", "기존 세 후보 중 ADMET 통과"], workbook.head_style)
    for i, record in enumerate(scenarios["admet_scenario_counts.csv"].itertuples(index=False), start=21):
        ws.write_row(i, 0, [names[record.scenario], record.qualified_parents, record.admet_pass,
                            record.admet_and_ro5_pass, record.after_scaffold_cap, record.scaffolds_retained,
                            record.final_candidates, record.original_finalists_passing_admet])
    ws.merge_range(24, 0, 24, 7, "ADMET 통과 후 골격당 최대 3개를 남겨 다시 선발한 후보", workbook.title_style)
    ws.write_row(25, 0, ["시나리오", "ChEMBL ID", "시나리오 순위", "기존 RF 순위",
                         "RF 예측 pIC₅₀", "최근접 학습 유사도"], workbook.head_style)
    for i, record in enumerate(scenarios["admet_scenario_candidates.csv"].itertuples(index=False), start=26):
        ws.write_row(i, 0, [names[record.scenario], record.molecule_id, record.panel_rank,
                            record.qualified_rank, record.predicted_pIC50, record.nearest_train_similarity])
    leads = flags.loc[flags["본분석_최종선발"].eq(1)]
    ws = sheet(workbook, "모분자_단계판정", f"물성 통과 모분자 {len(flags):,}개의 판정과 ADMET 예측값",
               "‘제외’ 열의 1은 해당 조건 위반, 0은 통과다. ‘본분석_최종선발’ 열의 1은 최종 선발이다. A와 B는 본 선발 뒤 같은 모분자에 적용한 별도 비교다.",
               list(flags.columns), [20, 55, 18, 18, 14] + [22]*(len(flags.columns)-5))
    for i, row in enumerate(flags.itertuples(index=False, name=None), start=4):
        ws.write_row(i, 0, row)
    ws.autofilter(3, 0, len(flags)+3, len(flags.columns)-1)
    ws = sheet(workbook, "최종후보", "본 분석 최종 후보의 판정과 ADMET 예측값",
               "세 후보는 본 분석에 선발됐다. ADMET A와 B에서 어느 항목을 위반했는지는 해당 ‘제외’ 열의 1로 확인할 수 있다.",
               ["항목", *leads.index], [38, 78, 78, 78])
    for i, col in enumerate(flags.columns[1:], start=4):
        ws.write_row(i, 0, [col, *leads[col]])


def costs(workbook, funnel):
    cpu = read_json("feedback/cpu_benchmark.json")
    admet = read_json("admet_full/predict_manifest.json")
    jobs = read_json("docking_8wfj/gnina_runs.json")["jobs"]
    structures = sum(row["stratum_rows"] for row in cpu["sampled_shards"])
    scored = int(funnel.set_index("stage").loc["both_models_scored", "count"])
    seconds = sum(job["elapsed_seconds"] for job in jobs)
    span = (max(datetime.fromisoformat(job["guest_finish_utc"]) for job in jobs)
            - min(datetime.fromisoformat(job["guest_start_utc"]) for job in jobs)).total_seconds()
    ws = sheet(workbook, "계산_비용", "모델별 계산 범위와 비용",
               "RF·Chemprop은 층화 표본에서 추정한 CPU 시간, ADMET은 실제 경과시간, GNINA는 게스트 작업별 경과시간이다. 시간 종류와 분모를 함께 읽는다.",
               ["모델·작업", "처리 대상", "행 수", "행당 ms", "합계 초", "시간", "측정 범위", "근거 파일"], [39, 45, 16, 17, 18, 18, 72, 48])
    for i, (label, scope, n, sec, kind, path) in enumerate([
        ("RF + 구조 처리", "구조 파일의 전체 입력 행", structures, cpu["full_estimated_cpu_s"]["rf_and_structure"], "6개 층의 행당 CPU 실측을 전체에 외삽", "feedback/cpu_benchmark.json"),
        ("Chemprop D-MPNN", "구조 파일의 전체 입력 행", structures, cpu["full_estimated_cpu_s"]["chemprop"], "6개 층의 행당 CPU 실측을 전체에 외삽", "feedback/cpu_benchmark.json"),
        ("ADMET-AI 41항목", "물성 통과 모분자와 참조물질 비토퍼틴", admet["rows"], admet["elapsed_s"], "해당 실행 경과시간", "admet_full/predict_manifest.json"),
        ("GNINA 8WFJ 도킹", "실측 대조군", len(jobs), seconds, "QEMU 게스트 작업별 경과시간 합계", "docking_8wfj/gnina_runs.json")], start=4):
        ws.write_row(i, 0, [label, scope, n, 1000*sec/n])
        ws.write_formula(i, 4, f"=C{i+1}*D{i+1}/1000", None, sec)
        ws.write_formula(i, 5, f"=E{i+1}/3600", None, sec/3600)
        ws.write_row(i, 6, [kind, path])
    ws.write_row(9, 0, ["GNINA 네 작업이 차지한 시간 범위", "최초 게스트 시작부터 최종 게스트 종료까지", None, None, span, span/3600, "게스트 기록 시각 기준", "docking_8wfj/gnina_runs.json"])
    ws.write_row(10, 0, ["최종 선별 규칙의 전수 소요시간", "활성·유사도 조건, 물성, Ro5, 골격 상한", None, None, None, None, "별도 전수 실측 없음", "feedback/cpu_benchmark.json"])
    ws.write_row(13, 0, ["가정한 범위", "외삽 모델", "분자 수", "분자당 ms", "합계 초", "환산값", "환산 단위", "전제"], workbook.head_style)
    for i, (label, model, n, sec, scale, unit) in enumerate([
        ("점수화 성공 ID 전체", "ADMET-AI", scored, admet["elapsed_s"]/admet["rows"], 3600, "시간"),
        ("물성 통과 모분자", "GNINA", admet["qualified"], seconds/len(jobs), 31536000, "년"),
        ("점수화 성공 ID 전체", "GNINA", scored, seconds/len(jobs), 31536000, "년")], start=14):
        ws.write_row(i, 0, [label, model, n, sec*1000])
        ws.write_formula(i, 4, f"=C{i+1}*D{i+1}/1000", None, sec*n)
        ws.write_formula(i, 5, f"=E{i+1}/{scale}", None, sec*n/scale)
        ws.write_row(i, 6, [unit, "같은 환경·행당 비용의 직렬 환산"])
    ws.write_row(18, 0, ["작업", "선정 방식", "용도", "근거 파일"], workbook.head_style)
    for i, row in enumerate([
        ["전체 ChEMBL ID 선별", "전수 입력, 고정 규칙", "본 분석", "full_library/selection_protocol.json"],
        ["두 모델 예측 재계산", "샤드별 추출 + 대표 3개", "검산", "full_library/selection/replay_audit.json"],
        ["CPU 시간 측정", f"층화 표본 6개, 시드 {cpu['seed']}", "비용 추정", "feedback/cpu_benchmark.json"],
        ["회고적 농축 검증", "무작위 배경 30,000개", "후보 회수 평가", "retrospective_enrichment/background_summary.json"],
        ["외부 라이브러리", "세 자료별 ID 고정 해시, 최대 10,000개", "추가 구조 탐색", "external_libraries/sources/sources_manifest.json"]], start=19):
        ws.write_row(i, 0, row)


def sources_sheet(workbook):
    ws = sheet(workbook, "데이터_출처", "계산에 사용한 데이터와 도구", "주소와 실험 기록의 경로를 함께 표시했다. 경로는 experiment 폴더 기준이다.",
               ["자료", "용도", "주소", "기록 경로"], [30, 47, 78, 57])
    ext_path = "external_libraries/sources/sources_manifest.json"
    ext = read_json(ext_path)["sources"]
    records = [
        ("ChEMBL 37", "모집단·구조", read_json("full_library/source_manifest.json")["structure_archive"]["url"], "full_library/source_manifest.json"),
        ("RCSB PDB 8WFJ", "GlyT1–ALX-5407 복합체", "https://www.rcsb.org/structure/8WFJ", "docking_8wfj/protocol.json"),
        ("RCSB PDB 9J8D", "GlyT1–iclepertin 복합체", "https://www.rcsb.org/structure/9J8D", "docking_ensemble/structural_summary.csv"),
        ("DrugBank", "승인약물 참조표", read_json("external_libraries/approved/source_manifest.json")["source_url"], "external_libraries/approved/source_manifest.json"),
        *((k, "외부 구조 표본", ext[k]["source_page"], ext_path) for k in ("coconut", "enamine", "zinc")),
        ("PubChem BioAssay", "GlyT1 활성 자료 조회", read_json("data_expansion/pubchem/sources.json")["gene.json"]["url"], "data_expansion/pubchem/sources.json"),
        ("특허 공개본", "실측 흡수 억제 자료", read_json("data_expansion/patents/sources.json")["WO2015055698A1"]["url"], "data_expansion/patents/sources.json"),
        ("ADMET-AI", "41개 항목 예측", "https://github.com/swansonk14/admet_ai", "admet_full/predict_manifest.json"),
        ("GNINA v1.1", "도킹·CNN 재채점", read_json("docking_8wfj/gnina_runs.json")["binary_release"], "docking_8wfj/gnina_runs.json"),
        ("AutoDock Vina 1.2.7", "도킹 엔진 비교", "https://github.com/ccsb-scripps/AutoDock-Vina", "docking_engine_comparison/engine_manifest.json"),
        ("REINVENT4", "시드 주변 구조 생성", read_json("generative/generation.json")["source_url"], "generative/generation.json")]
    for i, (name, desc, url, record) in enumerate(records, start=4):
        if not (EXP / record).is_file():
            raise FileNotFoundError(record)
        ws.write_row(i, 0, [name, desc, url, record])
        ws.write_url(i, 2, url, string=url)


def book(path, gate, flags):
    funnel = pd.read_csv(EXP / "scaffold_quota/screening_funnel.csv")
    if list(funnel.stage) != list(STAGES):
        raise ValueError("Unexpected primary stages")
    with xlsxwriter.Workbook(path, {"strings_to_urls": False, "constant_memory": True}) as w:
        w.title_style = w.add_format({"bold": True, "font_size": 15, "font_color": "white", "bg_color": "#183951", "valign": "vcenter"})
        w.note_style = w.add_format({"text_wrap": True, "font_color": "#264B56", "valign": "vcenter"})
        w.head_style = w.add_format({"bold": True, "bg_color": "#166A75", "font_color": "white", "text_wrap": True})
        numbers(w, funnel, gate)
        costs(w, funnel)
        admet_sheets(w, gate, flags)
        sources_sheet(w)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Recompute and compare data, formulas and cached values")
    args = parser.parse_args()
    gate, flags = compute_gates()
    with TemporaryDirectory(dir=HERE) as directory:
        out = Path(directory)
        book(out / BOOK, gate, flags)
        (out / GATE).write_text(json.dumps(gate, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        if args.check:
            if gate != read_json("selection_audit/" + GATE):
                raise ValueError("Stored ADMET gate differs from current predictions")
            with ZipFile(out / BOOK) as a, ZipFile(HERE / BOOK) as b:
                if set(a.namelist()) != set(b.namelist()) or any(a.read(k) != b.read(k) for k in a.namelist() if k != "docProps/core.xml"):
                    raise ValueError("Workbook differs from regenerated results")
        else:
            for name in (BOOK, GATE):
                (out / name).replace(HERE / name)
    print(f"{len(flags):,} qualified parents; {gate['passed_all']:,} and {gate['relative_gate']['passed_all']:,} pass the two ADMET scenarios.")


if __name__ == "__main__":
    main()
