"""Cross-check the report's claims against archived decisions and individual predictions."""
import argparse
import csv
import gzip
import json
import math
import sys
from collections import Counter
from pathlib import Path
from statistics import mean


def require(ok, context):
    if not ok:
        raise ValueError(context)


def match(source, field, recorded, observed):
    if isinstance(observed, float):
        same = math.isclose(float(recorded), observed, rel_tol=1e-8, abs_tol=1e-10)
    else:
        same = recorded == observed
    require(same, f"{source} [{field}] 기록 {recorded!r} / 재계산 {observed!r}")


def rows(path, *fields):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        missing = set(fields).difference(reader.fieldnames or ())
        require(not missing, f"{path}: 열 누락 {sorted(missing)}")
        for row in reader:
            yield row


def indexed(path, key, *fields):
    result = {}
    for row in rows(path, key, *fields):
        value = row[key]
        require(value and value not in result, f"{path}: 중복되거나 빈 {key} {value!r}")
        result[value] = row
    return result


def record(path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except ValueError as error:
        raise ValueError(f"{path}: {error}") from error


def selection(exp):
    folder = exp / "scaffold_quota"
    funnel_path = folder / "screening_funnel.csv"
    funnel = indexed(funnel_path, "stage", "unit", "count", "scaffold_groups",
                     "scaffold_groups_absent_from_train")
    decisions_path = folder / "id_decisions.csv.gz"
    decisions, chosen = Counter(), set()
    # Shards need not be ordered by numeric ID. Allocate only the occupied blocks.
    seen_ids = {}
    for row in rows(decisions_path, "molecule_id", "decision"):
        ident, status = row["molecule_id"], row["decision"]
        suffix = ident.removeprefix("CHEMBL")
        if suffix == ident or not suffix.isdecimal() or suffix.startswith("0"):
            raise ValueError(f"{decisions_path}: 잘못된 ChEMBL ID {ident!r}")
        block_id, offset = divmod(int(suffix), 65536)
        block = seen_ids.get(block_id)
        if block is None:
            block = seen_ids[block_id] = bytearray(65536)
        if block[offset]:
            raise ValueError(f"{decisions_path}: 중복 ID {ident}")
        block[offset] = 1
        decisions[status] += 1
        if status == "selected":
            chosen.add(ident)
    counts_path = folder / "decision_counts.csv"
    decisions_table = indexed(counts_path, "decision", "id_count")
    match(counts_path, decisions_path.name, {k: int(v["id_count"]) for k, v in decisions_table.items()},
          dict(decisions))
    total = sum(decisions.values())
    structured = total - decisions["missing_canonical_smiles"]
    scored = structured - sum(n for key, n in decisions.items() if key.startswith("unscorable_"))
    coverage_path = exp / "full_library/selection/model_coverage.json"
    coverage = record(coverage_path)
    for field in ("rf_scored_ids", "chemprop_scored_ids", "both_scored_ids"):
        match(coverage_path, field, coverage[field], scored)
    audit = record(exp / "full_library/selection/selection_audit.json")
    parents = indexed(folder / "parent_decisions.csv.gz", "molecule_id", "qualified_rank", "scaffold",
                      "ro5_status", "primary_cap3_status", "seen_training_scaffold")
    passed = [r for r in parents.values() if r["ro5_status"] == "pass"]
    cap = [r for r in passed if r["primary_cap3_status"] in ("selected", "retained")]
    primary = [r["molecule_id"] for r in sorted(cap, key=lambda r: int(r["qualified_rank"]))
               if r["primary_cap3_status"] == "selected"]
    match(decisions_path, "selected", chosen, set(primary))
    primary_path = exp / "candidate_comparison/candidates.csv"
    ordered = sorted(rows(primary_path, "rank", "molecule_id"), key=lambda r: int(r["rank"]))
    match(primary_path, "rank", [r["molecule_id"] for r in ordered], primary)
    stages = [("all_release_ids", total, "molecule_id"), ("with_canonical_smiles", structured, "molecule_id"),
              ("both_models_scored", scored, "molecule_id"),
              ("unique_external_parents", audit["unique_external_parents"], "unique_parent"),
              ("physicochemical", len(parents), "unique_parent"), ("ro5_pass", len(passed), "unique_parent"),
              ("ro5_cap3", len(cap), "unique_parent"), ("top_representatives", len(primary), "unique_parent")]
    for stage, count, unit in stages:
        match(funnel_path, stage, (int(funnel[stage]["count"]), funnel[stage]["unit"]), (count, unit))
    groups = len({r["scaffold"] for r in passed})
    new = len({r["scaffold"] for r in passed if r["seen_training_scaffold"] == "False"})
    match(funnel_path, "ro5_pass/scaffold_groups", int(funnel["ro5_pass"]["scaffold_groups"]), groups)
    match(funnel_path, "ro5_pass/absent_from_train",
          int(funnel["ro5_pass"]["scaffold_groups_absent_from_train"]), new)
    scored_groups = int(funnel["both_models_scored"]["scaffold_groups"])
    match(funnel_path, "both_models_scored/scaffold_groups", scored_groups, audit["unique_scored_scaffold_groups"])
    return parents, [
        f"ChEMBL 등록 {total:,} ID → 구조 보유 {structured:,} ID → 두 모델 점수 {scored:,} ID ({scored_groups:,} 골격)",
        f"외부 고유 모분자 {audit['unique_external_parents']:,} → 물성·Ro5 통과 {len(passed):,} 모분자 "
        f"({groups:,} 골격, 학습 대비 신규 {new:,})",
        f"활성 우선 · W13 골격당 최대 3개 적용 후 {len(cap):,} 모분자 · 순위 {' / '.join(primary)}",
    ]


def admet(exp, parents):
    folder = exp / "selection_audit"
    path = folder / "admet_scenario_decisions.csv.gz"
    gate_path = folder / "admet_gate.json"
    gate = record(gate_path)
    endpoints = [rule["endpoint"] for rule in gate["thresholds"]]
    data = indexed(path, "molecule_id", "primary_cap3_status", "qualified_rank", "ro5_status",
                   "fixed_decision", "median_decision", "fixed_failed_endpoints", "median_failed_endpoints", *endpoints)
    require(data.keys() == parents.keys(), f"{path}: 원실험 모분자 ID 범위 불일치")
    for ident, row in data.items():
        for key in ("qualified_rank", "ro5_status", "primary_cap3_status"):
            match(path, f"{ident}/{key}", row[key], parents[ident][key])
    count_path = folder / "admet_scenario_counts.csv"
    counts = indexed(count_path, "scenario", "qualified_parents", "admet_pass", "after_scaffold_cap",
                     "scaffolds_retained", "final_candidates", "admet_and_ro5_pass", "original_finalists_passing_admet")
    panel_path = folder / "admet_scenario_candidates.csv"
    panels = list(rows(panel_path, "molecule_id", "scenario", "panel_rank"))
    figure_path = folder / "admet_finalists.csv"
    figure = sorted(rows(figure_path, "molecule_id", "scenario", "panel_rank", "qualified_rank", *endpoints),
                    key=lambda row: int(row["panel_rank"]))
    match(gate_path, "input_parents", gate["input_parents"], len(parents))
    messages = []
    for scenario, label in (("fixed", "고정"), ("median", "중앙값")):
        retained, selected, pass_count, with_ro5, original = [], [], 0, 0, 0
        for ident, row in data.items():
            passed = not row[f"{scenario}_failed_endpoints"]
            pass_count += passed
            with_ro5 += passed and row["ro5_status"] == "pass"
            original += passed and row["primary_cap3_status"] == "selected"
            status = row[f"{scenario}_decision"]
            if status in ("retained_below_final_three", "selected"):
                retained.append(ident)
            if status == "selected":
                selected.append(ident)
        selected.sort(key=lambda k: int(data[k]["qualified_rank"]))
        reported = sorted((r for r in panels if r["scenario"] == scenario), key=lambda r: int(r["panel_rank"]))
        match(panel_path, scenario, [r["molecule_id"] for r in reported], selected)
        spec = gate if scenario == "fixed" else gate["relative_gate"]
        match(gate_path, f"{scenario}/passed_all", spec["passed_all"], pass_count)
        if scenario == "fixed":
            match(figure_path, "panel_rank/ID",
                  [(r["scenario"], int(r["panel_rank"]), r["molecule_id"]) for r in figure],
                  [(scenario, rank, ident) for rank, ident in enumerate(selected, 1)])
            for row in figure:
                source = data[row["molecule_id"]]
                match(figure_path, "qualified_rank", row["qualified_rank"], source["qualified_rank"])
                for name in endpoints:
                    match(figure_path, name, row[name], float(source[name]))
        groups = len({parents[k]["scaffold"] for k in retained})
        results = dict(qualified_parents=len(parents), admet_pass=pass_count, after_scaffold_cap=len(retained),
                       scaffolds_retained=groups, final_candidates=len(selected), admet_and_ro5_pass=with_ro5,
                       original_finalists_passing_admet=original)
        for field, value in results.items():
            match(count_path, f"{scenario}/{field}", int(counts[scenario][field]), value)
        messages.append(f"사후 ADMET {label} · {len(parents):,} 중 {pass_count:,} 통과 → "
                        f"골격 상한 후 {len(retained):,} 모분자/{groups:,} 골격 · {' / '.join(selected)}")
    return messages


def models(exp):
    path = exp / "model_selection_summary/performance.csv"
    performance = indexed(path, "model", "validation_mae", "test_mae", "document_pooled_mae",
                          "train_n", "validation_n", "test_n", "documents_n", "document_molecules_n", "selected_for_ranking")
    keys = ("TrainMedian", "RandomForest", "Chemprop")
    docs = list(rows(exp / "feedback/document_predictions.csv", "document_id", "pIC50", *keys))
    held = list(rows(exp / "model_results/predictions.csv", "split", "pIC50", *keys))
    split = Counter(r["split"] for r in rows(exp / "model_results/splits.csv", "split"))
    n_docs = len({r["document_id"] for r in docs})
    by_split = {"validation": [r for r in held if r["split"] == "validation"],
                "test": [r for r in held if r["split"] == "test"], "document_pooled": docs}
    for model in keys:
        for label, samples in by_split.items():
            mae = mean(abs(float(r[model]) - float(r["pIC50"])) for r in samples)
            match(path, f"{model}/{label}", performance[model][label + "_mae"], mae)
        for field, n in {**dict(split), "documents": n_docs, "document_molecules": len(docs)}.items():
            match(path, f"{model}/{field}_n", int(performance[model][field + "_n"]), n)
    frozen = record(exp / "model_results/selection.json")["selected_model"]
    match(path, "selected_for_ranking", [k for k in performance if performance[k]["selected_for_ranking"] == "True"], [frozen])
    output = []
    for label, field in (("검증", "validation_mae"), ("시험", "test_mae"), ("문헌 pooled", "document_pooled_mae")):
        values = "/".join(f"{float(performance[k][field]):.3f}" for k in keys)
        output.append(f"{label} {values}")
    return [f"골격 분할 {split['train']}/{split['validation']}/{split['test']} · 문헌 보류 {n_docs}편/{len(docs)}분자 "
            f"· 순위 모델 {frozen}", f"MAE (pIC50, 중앙값/RF/Chemprop) · {' · '.join(output)}"]


def finalist_ids(exp):
    return [row["molecule_id"] for row in rows(exp / "selection_audit/finalist_decisions.csv", "molecule_id", "scenario")
            if row["scenario"] == "fixed"]


def sidelined_models(exp):
    """The three comparison models run on the same split but never used to rank a candidate."""
    base = exp / "model_comparison"
    recorded = {(row["split"], row["model"]): row["MAE"] for row in rows(base / "b6/metrics.csv", "split", "model", "MAE")}
    for row in rows(base / "metrics.csv", "split", "model", "MAE"):
        match(base / "metrics.csv", f"{row['split']}/{row['model']}",
              float(recorded[(row["split"], row["model"])]), float(row["MAE"]))
    graded = ("TrainMedian", "RandomForest", "Chemprop", "ChemBERTa-2", "AttentiveFP")
    held = list(rows(base / "heldout_predictions.csv", "split", "pIC50", *graded))
    light = list(rows(base / "b6/split_predictions.csv", "split", "pIC50", "lightgbm_pic50"))
    for split in ("validation", "test"):
        samples = [row for row in held if row["split"] == split]
        for model in graded:
            mae = mean(abs(float(row[model]) - float(row["pIC50"])) for row in samples)
            match(base / "b6/metrics.csv", f"{model}/{split}", float(recorded[(split, model)]), mae)
        reduced = [row for row in light if row["split"] == split]
        require(len(reduced) == len(samples), f"LightGBM {split} 분할 분자 수가 다릅니다")
        mae = mean(abs(float(row["lightgbm_pic50"]) - float(row["pIC50"])) for row in reduced)
        match(base / "b6/metrics.csv", f"LightGBM/{split}", float(recorded[(split, "LightGBM")]), mae)
    order = ("RandomForest", "Chemprop", "ChemBERTa-2", "AttentiveFP", "LightGBM")
    columns = ("RF_rank", "Chemprop_rank", "ChemBERTa-2_rank", "AttentiveFP_rank", "lightgbm_score_rank")
    wanted = finalist_ids(exp)
    ranks = {row["molecule_id"]: row for row in rows(base / "b6/qualified_ranks.csv.gz", "molecule_id", *columns)
             if row["molecule_id"] in set(wanted)}
    require(len(ranks) == len(wanted), f"후보 순위 누락: {sorted(set(wanted) - set(ranks))}")
    patents = {row["model"]: row for row
               in rows(base / "patent_metrics.csv", "model", "scope", "n", "sensitivity", "specificity")
               if row["scope"] == "pooled"}
    require(len({row["n"] for row in patents.values()}) == 1, "특허 분류의 분모가 모델마다 다릅니다")
    return [
        "대조 모델 MAE (pIC50) · " + " · ".join(
            f"{split} " + "/".join(f"{float(recorded[(split, model)]):.3f}" for model in order)
            for split in ("validation", "test")) + " (RF/Chemprop/ChemBERTa-2/AttentiveFP/LightGBM)",
        "순위 결정에 쓰지 않은 세 모델의 후보 순위 (통과 모분자 중) · " + " · ".join(
            f"{mid} " + "/".join(ranks[mid][column] for column in columns) for mid in wanted),
        "외부 특허 49개 분류 (민감도/특이도) · " + " · ".join(
            f"{model} {float(patents[model]['sensitivity']):.2f}/"
            + ("—" if not patents[model]["specificity"] else f"{float(patents[model]['specificity']):.2f}")
            for model in patents),
    ]


def synthesis_access(exp):
    """Synthetic accessibility: what the two scores keep, and where the finalists sit."""
    base = exp / "synthetic_accessibility"
    cohort = indexed(base / "summary.csv", "cohort", "parents", "ra_at_least_050", "ra_at_least_090",
                     "scscore_p75", "joint_pass")
    gates = {(row["cohort"], row["scenario"]): row for row
             in rows(base / "gate_summary.csv", "cohort", "scenario", "retained", "original_top3_retained")}
    wanted = set(finalist_ids(exp))
    seen, passed_050, passed_090, finalists = 0, 0, 0, {}
    for row in rows(base / "qualified_scores.csv.gz", "cohort", "molecule_id", "scscore", "rascore", "sa_score"):
        if row["cohort"] != "chembl":
            continue
        seen += 1
        passed_050 += float(row["rascore"]) >= 0.50
        passed_090 += float(row["rascore"]) >= 0.90
        if row["molecule_id"] in wanted:
            finalists[row["molecule_id"]] = row
    chembl = cohort["chembl"]
    match(base / "summary.csv", "chembl/parents", int(chembl["parents"]), seen)
    match(base / "summary.csv", "chembl/ra_at_least_050", int(chembl["ra_at_least_050"]), passed_050)
    match(base / "summary.csv", "chembl/ra_at_least_090", int(chembl["ra_at_least_090"]), passed_090)
    match(base / "gate_summary.csv", "chembl/ra_050", int(gates[("chembl", "ra_050")]["retained"]), passed_050)
    require(len(finalists) == len(wanted), f"합성 접근성 점수 누락: {sorted(wanted - set(finalists))}")
    q75 = float(chembl["scscore_p75"])
    over = [mid for mid, row in finalists.items() if float(row["scscore"]) > q75]
    return [
        f"합성 접근성 · ChEMBL 통과 {seen}개 중 RAscore ≥0.50 {passed_050}개({passed_050 / seen:.1%}) · "
        f"≥0.90 {passed_090}개 · SCScore 75백분위 {q75:.2f} · 생성물 ra_050_sc_q75 잔존 "
        f"{gates[('reinvent', 'ra_050_sc_q75')]['retained']}/{gates[('reinvent', 'baseline')]['retained']}개",
        "최종 후보 (RAscore/SCScore/SAscore) · " + " · ".join(
            f"{mid} {float(row['rascore']):.4f}/{float(row['scscore']):.2f}/{float(row['sa_score']):.2f}"
            for mid, row in finalists.items())
        + f" · SCScore 75백분위 초과 {len(over)}개",
    ]


def docking_engines(exp):
    """Both docking engines on the same controls: pose reproduced, activity not separated."""
    base = exp / "docking_engine_comparison"
    summary = record(base / "summary.json")
    for row in rows(base / "metrics.csv", "method", "auc", "matched_wins", "matched_pairs", "functional_pass"):
        method = summary["methods"][row["method"]]
        match(base / "metrics.csv", f"{row['method']}/auc", float(row["auc"]), float(method["auc"]))
        match(base / "metrics.csv", f"{row['method']}/matched_wins", int(row["matched_wins"]), int(method["matched_wins"]))
        require(row["functional_pass"] == "False" and not method["functional_pass"],
                f"{base}: {row['method']}의 사전 기준 판정이 기록과 다릅니다")
    structural = summary["structural"]
    require(structural["vina_pass"] and structural["gnina_pass"], f"{base}: 자세 재현 판정이 기록과 다릅니다")
    worst = max(method["auc"] for method in summary["methods"].values())
    require(worst < summary["minimum_control_auc"], f"{base}: AUROC가 사전 기준을 넘었다면 본문을 고쳐야 합니다")
    return [f"도킹 엔진 비교 {summary['receptor']} · 대조군 {summary['control_count']}개 · AUROC "
            + "/".join(f"{name} {method['auc']:.2f}" for name, method in summary["methods"].items())
            + f" · 짝지은 강약 {summary['methods']['vina']['matched_wins']}/{summary['methods']['vina']['matched_pairs']}"
            + f" · 엔진간 순위상관 {summary['between_engine_spearman']:.2f}"
            + f" · 기준 리간드 RMSD Vina {structural['vina_top_rmsd_A']:.2f} Å, GNINA {structural['gnina_top_rmsd_A']:.2f} Å"]


def docking(exp):
    week, follow = exp / "week3_docking", exp / "docking_8wfj"
    old_path, new_path = week / "summary.json", follow / "summary.json"
    old, new = record(old_path), record(new_path)
    first = list(rows(week / "pose_scores.csv", "molecule_id", "mode", "native_rmsd_A"))
    native = [r for r in first if r["native_rmsd_A"] and r["mode"] == "1"]
    require(len(native) == 1, f"{week / 'pose_scores.csv'}: 기준 리간드의 1위 자세 수")
    rmsd_9 = float(native[0]["native_rmsd_A"])
    controls = list(rows(week / "control_pairs.csv", "concordance"))
    auc_9 = mean(float(r["concordance"]) for r in controls)
    old_candidates = sum(r["role"] == "candidate" for r in rows(week / "top_poses.csv", "role"))
    match(old_path, "redocking_top_pose_rmsd_A", old["redocking_top_pose_rmsd_A"], rmsd_9)
    match(old_path, "control_auc", old["control_auc"], auc_9)
    old_rule = record(week / "protocol.json")
    old_pass = rmsd_9 <= old_rule["max_top_pose_rmsd_angstrom"] and auc_9 >= old_rule["min_control_auc"]
    match(old_path, "both_gates_pass", old["both_gates_pass"], old_pass)
    archive = indexed(exp / "docking_validation_followup/structural_summary.csv", "job", "top_rmsd_A")
    rmsd_8 = float(archive["8wfj_alx5407"]["top_rmsd_A"])
    pairs = list(rows(follow / "control_comparisons.csv", "matched_pair", "auc_credit"))
    auc_8 = mean(float(r["auc_credit"]) for r in pairs)
    wins = sum(r["matched_pair"] == "True" and float(r["auc_credit"]) == 1 for r in pairs)
    new_rule = record(follow / "protocol.json")
    new_pass = auc_8 >= new_rule["minimum_control_auc"] and wins >= new_rule["required_matched_wins"]
    poses = {r["molecule_id"] for r in rows(follow / "pose_scores.csv", "molecule_id")}
    control_ids = {r["molecule_id"] for r in new_rule["controls"]}
    match(new_path, "archived_structural_top_rmsd_A", new["archived_structural_top_rmsd_A"], rmsd_8)
    match(new_path, "auc", new["auc"], auc_8)
    match(new_path, "matched_wins", new["matched_wins"], wins)
    match(new_path, "functional_gate_passed", new["functional_gate_passed"], new_pass)
    match(new_path, "candidate_ids_docked", sorted(new["candidate_ids_docked"]), sorted(poses - control_ids))
    match(new_path, "control_docked", new["control_docked"], len(poses & control_ids))
    match(new_path, "candidate_docked", new["candidate_docked"], len(poses - control_ids))
    return [f"9J8D 예비 · RMSD {rmsd_9:.3f} 옹스트롬, 대조 AUC {auc_9:.3f}, 종합 기준 "
            f"{'통과' if old_pass else '미달'}, 후보 {old_candidates}개 도킹",
            f"8WFJ 대조군 검증(F-1) · RMSD {rmsd_8:.3f} 옹스트롬, 대조 AUC {auc_8:.3f}, 짝 비교 {wins}/"
            f"{sum(r['matched_pair'] == 'True' for r in pairs)}, 기능 기준 {'통과' if new_pass else '미달'}, "
            f"후보 추가 도킹 {new['candidate_docked']}개"]


def expansion(exp):
    scores = indexed(exp / "generative/scores.csv", "molecule_id", "qualified", "scaffold", "chemical_scope",
                     "is_reference", "known_glyt1_parent")
    novelty = indexed(exp / "generative/novelty.csv", "molecule_id", "release_scaffold_id_count", "scaffold")
    require(scores.keys() == novelty.keys(), "generative/scores.csv ↔ generative/novelty.csv: ID 불일치")
    generated = {r["scaffold"] for r in scores.values() if r["chemical_scope"] == "in_scope"
                 and r["is_reference"] == "False" and r["known_glyt1_parent"] == "False"}
    passed = [k for k in scores if scores[k]["qualified"] == "True"]
    groups = {scores[k]["scaffold"] for k in passed}
    new_gen = {scores[k]["scaffold"] for k in passed if int(novelty[k]["release_scaffold_id_count"]) == 0}
    stage_path = exp / "generative/novelty_by_stage.csv"
    stage = indexed(stage_path, "stage", "parents", "scaffolds", "scaffolds_absent_from_release")
    match(stage_path, "unique_generated_parents", int(stage["unique_generated_parents"]["parents"]), len(scores))
    for field, value in (("parents", len(passed)), ("scaffolds", len(groups)), ("scaffolds_absent_from_release", len(new_gen))):
        match(stage_path, f"qualified/{field}", int(stage["qualified"][field]), value)
    parents, ext_groups, ext_new = set(), set(), set()
    for cohort in ("drugbank", "coconut", "enamine", "zinc"):
        source = exp / f"external_libraries/scored/{cohort}/parents.csv.gz"
        for row in rows(source, "qualified", "connectivity", "scaffold", "release_scaffold_id_count"):
            if row["qualified"] == "True":
                parents.add(row["connectivity"])
                ext_groups.add(row["scaffold"])
                if int(row["release_scaffold_id_count"]) == 0:
                    ext_new.add(row["scaffold"])
    added_path = exp / "external_libraries/added_coverage.csv"
    fields = ("unique_parents", "unique_scaffolds", "new_scaffolds_vs_chembl_and_reinvent")
    union = [r for r in rows(added_path, "cohort", "stage", *fields)
             if r["cohort"] == "external_union" and r["stage"] == "qualified"]
    require(len(union) == 1, f"{added_path}: external_union/qualified 행 수")
    added = len(ext_new - generated)
    match(added_path, "external_union/qualified", tuple(int(union[0][f]) for f in fields),
          (len(parents), len(ext_groups), added))
    return [f"REINVENT4 고유 {len(scores):,} → 통과 {len(passed)} 모분자/{len(groups)} 골격 "
            f"(ChEMBL 대비 신규 {len(new_gen)})",
            f"외부 4개 라이브러리 통과 합집합 {len(parents)} 모분자/{len(ext_groups)} 골격 "
            f"(ChEMBL·생성물 대비 추가 {added})"]


def seed_comparison(exp):
    folder = exp / "generative/seed_sensitivity"
    protocol = record(folder / "protocol.json")
    source = folder / "summary.csv"
    summary = indexed(source, "seed_id", "draws", "qualified_parents", "qualified_scaffolds")
    raw = list(rows(folder / "draws.csv.gz", "seed_id", "draw_id", "smiles", "connectivity",
                    "scaffold", "first_failure", "release_scaffold_id_count"))
    seeds = list(protocol["seeds"])
    require(set(seeds) == {r["seed_id"] for r in raw} and len(seeds) == 4, "출발 분자 불일치")
    require(set(summary) == set(seeds) | {"deduplicated_union"}, "출발 분자별 요약 누락")
    original = {r["scaffold"] for r in rows(exp / "generative/scores.csv", "scaffold")}
    for key, expected in summary.items():
        group = raw if key == "deduplicated_union" else [r for r in raw if r["seed_id"] == key]
        if key != "deduplicated_union":
            match(source, key, [int(r["draw_id"]) for r in group], list(range(1, protocol["draws_per_seed"] + 1)))
        first = {}
        for r in group:
            if r["connectivity"]:
                first.setdefault(r["connectivity"], r)
        passed = [r for r in first.values() if r["first_failure"] == "passed"]
        novel = {r["scaffold"] for r in passed if float(r["release_scaffold_id_count"]) == 0}
        values = {"draws": len(group), "standardized_draws": sum(bool(r["smiles"]) for r in group),
                  "unique_parents": len(first), "qualified_parents": len(passed),
                  "qualified_scaffolds": len({r["scaffold"] for r in passed}),
                  "absent_from_chembl37": len(novel),
                  "absent_from_chembl37_and_original_all_generated": len(novel - original)}
        for column, value in values.items():
            match(source, f"{key}/{column}", int(expected[column]), value)
    additional = summary["deduplicated_union"]["absent_from_chembl37_and_original_all_generated"]
    return [f"출발 분자 {len(seeds)}종 · {len(raw):,}회 생성, 단일 출발점 전체 및 ChEMBL 밖 추가 통과 골격 {additional}개"]



def frozen(exp, folder, expected_sha):
    """동결된 판정 기준이 기록된 해시 그대로인지 확인하고 요약을 돌려준다."""
    import hashlib
    path = exp / folder / "decision_protocol.json"
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    match(folder, "decision_protocol.sha256", expected_sha, digest)
    recorded = (exp / folder / "decision_protocol.sha256").read_text(encoding="utf-8").split()[0]
    match(folder, "sha256 파일", expected_sha, recorded)
    return json.loads((exp / folder / "summary.json").read_text(encoding="utf-8"))


def gate_audit(exp):
    """3절 — 어느 기준이 실제로 걸렀는지와 그 문턱이 자료로 지지되는지."""
    audit = json.loads((exp / "gate_justification/summary.json").read_text(encoding="utf-8"))
    stages = {row["stage"]: row for row in audit["sequential_stages"]}
    unique = {row["gate"]: row for row in audit["gate_unique_contribution"]}
    domain = audit["applicability_domain"]
    gate = audit["frozen_thresholds"]["min_nearest_train_similarity"]
    p5 = domain["loo_nearest_neighbour_percentiles"]["p5"]

    require(stages["ro5_pass"]["removed"] == 0,
            "Lipinski 단계는 아무것도 제거하지 않아야 한다 (물성 단계에 포함됨)")
    require(stages["nearest_train_support"]["removed_fraction_of_input"] > 0.97,
            "학습 유사도 하한이 입력의 97% 이상을 제거해야 한다")
    require(unique["reference"]["sole_failure"] < unique["train_support"]["sole_failure"],
            "비토퍼틴 조건의 고유 기여는 학습 유사도 하한보다 훨씬 작아야 한다")
    require(domain["training_parents_below_gate"] == 0.0,
            "학습 분자 중 하한 미만은 0%여야 한다")
    require(p5 > gate * 2, "자료에서 유도한 하한이 우리 값의 두 배를 넘어야 한다")

    lines = [f"단계별 제거 · 활성 {stages['predicted_activity']['removed']:,} "
             f"({stages['predicted_activity']['removed_fraction_of_input'] * 100:.2f}%) · "
             f"비토퍼틴 {stages['bitopertin_dissimilarity']['removed']:,} · "
             f"학습 유사도 {stages['nearest_train_support']['removed']:,} "
             f"({stages['nearest_train_support']['removed_fraction_of_input'] * 100:.2f}%) · "
             f"물성 {stages['physicochemical']['removed']:,} · "
             f"Lipinski {stages['ro5_pass']['removed']} (별도 효과 없음) · "
             f"골격 상한 {stages['ro5_cap3']['removed']:,}"]
    for name, label in (("train_support", "학습 유사도"), ("properties", "물성"),
                        ("activity", "활성"), ("reference", "비토퍼틴")):
        row = unique[name]
        lines.append(f"고유 기여 · {label} {row['sole_failure']:,}개 "
                     f"(모집단의 {row['sole_fraction_of_library'] * 100:.4f}%) · "
                     f"순서에 따른 귀속 범위 {row['first_fail_min']:,}~{row['first_fail_max']:,}")
    lines.append(f"적용 범위 · 학습 213개 LOO 최근접 5백분위 {p5:.3f} 대 우리 하한 {gate:.2f} · "
                 f"학습 분자 중 하한 미만 {domain['training_parents_below_gate'] * 100:.0f}% · "
                 f"자료에서 유도했다면 최종 후보 3개(0.306~0.329)는 모두 탈락")
    return lines


def positive_control_audit(exp):
    """3·5절 — 선언된 사후 양성 대조 감사.

    세 가지를 원자료에서 다시 센다. ⑴ 유사도 하한을 0.30에서 학습 LOO 5백분위 0.631로
    올렸을 때 남는 것, ⑵ 기존 실측 양성 대조군 세 집단의 깔때기 종단 통과율과 어느 관문이
    제거를 주도했는지, ⑶ CHEMBL4575765 유일 교집합이 문턱 섭동·상위 N 확장·부트스트랩에서
    버티는지. 기존 gate_justification/ 최상위 파일은 읽기만 하고 이 폴더만 새로 읽는다.
    """
    folder = exp / "gate_justification/positive_control"
    summary = record(folder / "summary.json")
    gate_summary = record(exp / "gate_justification/summary.json")
    exact_p5 = gate_summary["applicability_domain"]["loo_nearest_neighbour_percentiles"]["p5"]
    frozen_gate = gate_summary["frozen_thresholds"]["min_nearest_train_similarity"]
    # 감사는 보고서가 인용하는 세 자리 값을 하한으로 쓴다. 원 백분위와 같은 값인지 확인한다.
    p5 = summary["similarity_counterfactual"]["counterfactual_gate"]
    match(folder / "summary.json", "counterfactual_gate", p5, round(exact_p5, 3))
    match(folder / "summary.json", "frozen_gate",
          summary["similarity_counterfactual"]["frozen_gate"], frozen_gate)

    # ⑴ 반사실 — 통과군 24,962개에 하한만 바꿔 다시 적용한 결과.
    counter_path = folder / "similarity_counterfactual.csv"
    counter = {}
    for row in rows(counter_path, "유사도_하한", "ADMET_규칙", "통과군", "ADMET_통과", "동결_최종3_잔존"):
        counter[(float(row["유사도_하한"]), row["ADMET_규칙"])] = row
    strict = counter[(p5, "fixed")]
    loose = counter[(frozen_gate, "fixed")]
    nudged = counter[(0.35, "fixed")]
    require(int(loose["동결_최종3_잔존"]) == 3,
            f"{counter_path}: 하한 {frozen_gate}에서는 최종 후보 3개가 모두 남아야 한다")
    require(int(nudged["동결_최종3_잔존"]) == 0,
            f"{counter_path}: 하한 0.35에서 최종 후보가 남으면 3절 서술을 다시 써야 한다")

    pool = indexed(exp / "full_library/selection/qualified.csv.gz", "molecule_id",
                   "nearest_train_similarity")
    match(counter_path, f"{frozen_gate}/통과군", int(loose["통과군"]), len(pool))
    survivors = sorted(ident for ident, row in pool.items()
                       if float(row["nearest_train_similarity"]) >= p5)
    match(counter_path, f"{p5}/통과군", int(strict["통과군"]), len(survivors))
    require(int(strict["ADMET_통과"]) == 0,
            f"{counter_path}: 하한 {p5}에서 고정 ADMET 통과가 0개가 아니다")
    finalists = finalist_ids(exp)
    similarity = sorted(round(float(pool[ident]["nearest_train_similarity"]), 3) for ident in finalists)
    require(all(value < 0.35 for value in similarity),
            f"최종 후보의 학습 최근접 유사도 {similarity}가 0.35 아래가 아니다")
    herg = {}
    for row in rows(exp / "admet_full/predictions.csv.gz", "molecule_id", "hERG"):
        if row["molecule_id"] in set(survivors):
            herg[row["molecule_id"]] = float(row["hERG"])
    require(len(herg) == len(survivors) and all(value >= 0.5 for value in herg.values()),
            f"하한 {p5} 생존 {survivors}의 hERG가 전원 0.5 이상이 아니다: {herg}")

    # ⑵ 기존 실측 양성 대조군 세 집단의 종단 통과율.
    funnel_path = folder / "funnel_positive_control.csv"
    funnel = {}
    for row in rows(funnel_path, "대조군", "단계", "입력", "생존", "출발_대비_생존율"):
        funnel.setdefault(row["대조군"], []).append(row)
    cohorts = {}
    for name, stages in funnel.items():
        start = int(stages[0]["입력"])
        match(funnel_path, f"{name}/n", summary["cohorts"][name]["n"], start)
        cohorts[name] = (start, int(stages[-1]["생존"]), float(stages[-1]["출발_대비_생존율"]))
        require(cohorts[name][1] == 0 and cohorts[name][2] == 0.0,
                f"{funnel_path}: {name}의 종단 생존이 0이 아니다 — 3절 서술을 다시 써야 한다")

    gate_path = folder / "gate_dropout_matrix.csv"
    gates = indexed(gate_path, "관문ID", "관문", "기준_출처등급", "배경_단독_탈락률", "potent121_탈락률")
    literature = {name: float(gates[key]["배경_단독_탈락률"])
                  for key, name in (("G05", "Lipinski"), ("G06", "Veber"))}
    require(all(row["기준_출처등급"] == "문헌 정의" for row in (gates["G05"], gates["G06"])),
            f"{gate_path}: Lipinski·Veber의 출처 등급이 문헌 정의가 아니다")
    require(max(literature.values()) < 0.01,
            f"{gate_path}: 문헌 기준이 배경에서 1% 넘게 걸렀다면 3절 서술을 다시 써야 한다")
    esol = float(gates["G04e"]["potent121_탈락률"])
    admet5 = float(gates["G07"]["potent121_탈락률"])
    require(gates["G04e"]["기준_출처등급"] == "프로젝트 운영값"
            and gates["G07"]["기준_출처등급"].startswith("혼합"),
            f"{gate_path}: 제거를 주도한 두 관문의 출처 등급이 기록과 다르다")
    require(esol > max(literature.values()) and admet5 == 1.0,
            f"{gate_path}: 운영값·도구 기본값이 제거를 주도한다는 서술과 값이 어긋난다")

    # ⑶ CHEMBL4575765 유일 교집합의 강건성 — 섭동·상위 N·부트스트랩.
    lead = "CHEMBL4575765"
    threshold_path = folder / "robustness_thresholds.csv"
    perturbations = list(rows(threshold_path, "섭동", "대상", "문턱", "교집합", f"{lead}_유지"))
    require(len(perturbations) == 11 and all(row[f"{lead}_유지"] == "True" for row in perturbations),
            f"{threshold_path}: 문턱 섭동 11종 전부에서 {lead}가 교집합에 남아야 한다")
    topn_path = folder / "robustness_topn.csv"
    topn = {int(row["상위N"]): row for row in
            rows(topn_path, "상위N", "교집합_크기", "교집합", f"{lead}_포함")}
    for size, expected in ((3, 1), (5, 2), (10, 5)):
        row = topn[size]
        match(topn_path, f"상위{size}/교집합_크기", int(row["교집합_크기"]), expected)
        require(row["교집합"].split("|")[0] == lead,
                f"{topn_path}: 상위 {size}개의 교집합 1위가 {lead}가 아니다")
    draws = list(rows(folder / "robustness_bootstrap_draws.csv", "rank1", "in_intersection",
                      "intersection_size"))
    bootstrap = summary["robustness"]["bootstrap"]
    match(folder / "summary.json", "bootstrap/draws", bootstrap["draws"], len(draws))
    rank1 = sum(row["rank1"] == "True" for row in draws)
    kept = sum(row["in_intersection"] == "True" for row in draws)
    alone = sum(int(row["intersection_size"]) == 1 for row in draws)
    match(folder / "summary.json", "bootstrap/median_rank1_rate",
          bootstrap["median_rank1_rate"], rank1 / len(draws))
    match(folder / "summary.json", "bootstrap/intersection_rate",
          bootstrap["intersection_rate"], kept / len(draws))
    require(rank1 == kept == alone == len(draws),
            f"부트스트랩 {len(draws)}회에서 1위·교집합·유일성이 모두 유지되지 않았다")

    return [
        f"[3절] 유사도 하한 반사실 · {frozen_gate:.2f}(기존) 통과군 {int(loose['통과군']):,} · "
        f"고정 ADMET {int(loose['ADMET_통과']):,} · 최종 후보 잔존 {loose['동결_최종3_잔존']} → "
        f"0.35 잔존 {nudged['동결_최종3_잔존']}(후보 유사도 {'·'.join(f'{v:.3f}' for v in similarity)}) → "
        f"{p5:.3f}(학습 LOO 5백분위) 통과군 {int(strict['통과군'])} · 고정 ADMET "
        f"{int(strict['ADMET_통과'])}(생존 {len(survivors)}개 전원 hERG "
        f"{min(herg.values()):.3f}~{max(herg.values()):.3f} ≥ 0.5)",
        "[3절] 양성 대조군 종단 통과율 · "
        + " · ".join(f"{label} {kept}/{start} ({rate * 100:.1f}%)" for label, (start, kept, rate) in
                     (("강력 억제제", cohorts["potent121"]), ("보관 실측", cohorts["heldout183"]),
                      ("비토퍼틴", cohorts["bitopertin"])))
        + f" · 문헌 기준 배경 단독 Lipinski {literature['Lipinski'] * 100:.2f}% · "
        f"Veber {literature['Veber'] * 100:.2f}% · 제거 주도는 프로젝트 운영값 ESOL "
        f"{esol * 100:.1f}%와 도구 기본값 고정 ADMET 5종 {admet5 * 100:.1f}% (121개 기준)",
        f"[5절] {lead} 결론 강건성 · 고정 ADMET 문턱 섭동 {len(perturbations)}종 전부 교집합 잔존 · "
        f"상위 3·5·10개 교집합 {topn[3]['교집합_크기']}·{topn[5]['교집합_크기']}·"
        f"{topn[10]['교집합_크기']}개이며 모두 1위 · 부트스트랩 {rank1:,}/{len(draws):,}"
        f"({rank1 / len(draws) * 100:.1f}%) 중앙값 1위이자 상위 3개 유일 교집합",
    ]


def limits(exp):
    """8절 — 방법의 한계를 자기 자료로 잰 네 점검."""
    lines = []

    control = json.loads((exp / "positive_control_bitopertin/summary.json")
                         .read_text(encoding="utf-8"))
    require(control["held_out"]["in_any_split"] is False, "비토퍼틴이 어느 분할에도 없어야 한다")
    require(control["held_out"]["scaffold_in_curated_labels"] == 0, "비토퍼틴 골격이 0회여야 한다")
    rf = control["models"]["RandomForest"]
    support = float(control["training_support"]["nearest_train_similarity"])
    lines.append(f"양성 대조 비토퍼틴 · 학습·검증·시험 모두 제외, 골격 0회 · RF {rf['rank']:,}등 / "
                 f"{rf['scored_molecules']:,} (상위 {rf['top_percent']:.4f}%) · 학습 최근접 {support:.3f}")

    distance = json.loads((exp / "recovery_by_distance/summary.json").read_text(encoding="utf-8"))
    band = distance["finalist_band"]
    rows = distance["bands"][band]
    big = distance["bands"][list(distance["bands"])[0]]
    require(all(v is not None for v in (big["AUROC"], big["AUROC_hi95"])), "가장 큰 구간은 보고 가능해야 한다")
    require(big["AUROC_hi95"] < 0.5, "가장 큰 구간의 95% 상한이 0.5 미만이어야 한다")
    lines.append(f"거리별 회수 · [0.0, 0.3) AUROC {big['AUROC']:.3f} "
                 f"[{big['AUROC_lo95']:.3f}, {big['AUROC_hi95']:.3f}] · 최종 후보 구간 {band} "
                 f"활성 {int(rows['n_active'])}개 AUROC {rows['AUROC']:.3f} "
                 f"[{rows['AUROC_lo95']:.3f}, {rows['AUROC_hi95']:.3f}] EF@1% {rows['EF_1pct']:.2f}")

    recovery = {}
    with (exp / "retrospective_enrichment/metrics_summary.csv").open(encoding="utf-8-sig",
                                                                    newline="") as handle:
        for row in csv.DictReader(handle):
            recovery[(row["panel"], row["cohort"], row["method"])] = row
    whole = recovery[("random", "all", "rf_score")]
    lines.append(f"회수 실험 · 알려진 활성 {int(whole['n_active'])}개 · AUROC {float(whole['AUROC']):.3f} · "
                 f"EF@1% {float(whole['EF_1pct']):.1f}배 (상위 1% 적중 {int(float(whole['hits_1pct']))}) · "
                 f"고정 게이트 통과 활성 {int(recovery[('random', 'all', 'scaffold_rf')]['eligible_active'])}")

    span = json.loads((exp / "conformal_uncertainty/current_candidate_intervals.json")
                      .read_text(encoding="utf-8"))
    match("conformal", "문턱을 가로지르는 구간", span["intervals"],
          span["intervals_spanning_activity_threshold"])
    lines.append(f"적합 예측구간 · {span['intervals']}개 전부 활성 문턱 "
                 f"{span['activity_threshold_pIC50']}을(를) 가로지름 "
                 f"(문턱 이상 {span['intervals_entirely_at_or_above']} · "
                 f"문턱 미만 {span['intervals_entirely_below']})")

    adr = json.loads((exp / "adr_profile/summary.json").read_text(encoding="utf-8"))
    gate = adr["bitopertin_against_our_gate"]
    require(gate["verdict"] == "fails", "비토퍼틴은 고정 ADMET 기준에서 탈락해야 한다")
    lines.append(f"기준 보정 · 비토퍼틴이 우리 고정 ADMET 기준에서 {'·'.join(gate['failed'])}로 탈락 · "
                 f"통과 모분자 중 기준 통과 비율 {gate['pool_pass_fraction'] * 100:.1f}%")
    return lines


def model_is_not_noise(exp):
    """2·8절 — 라벨을 섞은 모델과 자료를 줄인 모델이 어디까지 따라오는가."""
    y = json.loads((exp / "y_randomization/summary.json").read_text(encoding="utf-8"))
    metric = y["per_metric"]
    require(y["primary_endpoint"] == "test_MAE", "주 평가지표는 test_MAE여야 한다")
    require(y["primary_verdict"] == "signal_detected", "시험 MAE는 귀무분포 밖이어야 한다")
    require(metric["test_MAE"]["replicates_at_least_as_extreme"] == 0,
            "섞은 모델이 시험 MAE를 따라오면 안 된다")
    require(metric["test_spearman"]["replicates_at_least_as_extreme"] == 0,
            "섞은 모델이 시험 순위 상관을 따라오면 안 된다")
    require(metric["random_panel_AUROC"]["p_value"] > 0.05,
            "회수 AUROC는 귀무분포 안에 있어야 한다 — 선별 근거로 쓰지 않는다")
    require(metric["validation_MAE"]["p_value"] > 0.05,
            "검증 MAE는 귀무분포 안에 있어야 한다 — 모델 선정 근거로 쓰지 않는다")
    lines = [f"y-무작위화 {y['permutations']}회 · 시험 MAE {y['observed']['test_MAE']:.3f} 대 "
             f"귀무 {metric['test_MAE']['null_median']:.3f} "
             f"[{metric['test_MAE']['null_p5']:.3f}, {metric['test_MAE']['null_p95']:.3f}] · "
             f"따라온 모델 0개 (p = {metric['test_MAE']['p_value']:.3f})",
             f"  순위 상관 {y['observed']['test_spearman']:.3f} 대 귀무 최댓값 "
             f"{metric['test_spearman']['null_max']:.3f} · 따라온 모델 0개",
             f"  검증 MAE {y['observed']['validation_MAE']:.3f} · 따라온 모델 "
             f"{metric['validation_MAE']['replicates_at_least_as_extreme']}개 "
             f"(p = {metric['validation_MAE']['p_value']:.3f}) — 모델 선정 근거로 쓰지 않는다",
             f"  회수 AUROC {y['observed']['random_panel_AUROC']:.3f} · 따라온 모델 "
             f"{metric['random_panel_AUROC']['replicates_at_least_as_extreme']}개 "
             f"(p = {metric['random_panel_AUROC']['p_value']:.3f}) · 섞은 모델 최댓값 "
             f"{metric['random_panel_AUROC']['null_max']:.3f} — 선별 근거로 쓰지 않는다",
             f"  상위 1% 농축 {y['observed']['random_panel_EF_1pct']:.1f}배 "
             f"({y['observed']['random_panel_top1pct_hits']}/"
             f"{y['observed']['random_panel_top1pct_k']}) · 따라온 모델 "
             f"{metric['random_panel_EF_1pct']['replicates_at_least_as_extreme']}개 "
             f"(p = {metric['random_panel_EF_1pct']['p_value']:.3f})"]

    curve = json.loads((exp / "learning_curve/summary.json").read_text(encoding="utf-8"))
    require(curve["frozen_test_MAE_reproduced_at_fraction_1"],
            "비율 1.0에서 동결된 시험 MAE를 재현해야 한다")
    gaps = curve["diversity_gap_at_matched_fraction"]
    worst = max(gaps, key=lambda key: gaps[key]["gap"])
    row = gaps[worst]
    require(row["gap"] > 0, "같은 분자 수에서 골격이 적은 쪽이 나빠야 한다")
    lines.append(f"학습 곡선 · 같은 분자 수에서 골격 {int(row['molecules_arm_scaffolds'])}개 "
                 f"{row['molecules_arm_test_MAE']:.3f} 대 "
                 f"{int(row['scaffolds_arm_scaffolds'])}개 "
                 f"{row['scaffolds_arm_test_MAE']:.3f} · 차이 {row['gap']:.3f} "
                 f"(비율 {worst}) · 213개에서도 곡선이 내려가는 중")
    spread = curve["label_reproducibility"]
    lines.append(f"  라벨 재현성 · 반복 측정 분자 {spread['molecules']}개뿐 · 범위 중앙값 "
                 f"{spread['spread_median']:.2f} pIC50 — 잡음 바닥으로 쓰지 않는다")
    return lines


def attribution_audit(exp):
    """3·8절 — 모델이 후보에서 무엇을 봤고, 문턱이 모델의 무지보다 낮은가."""
    folder = exp / "substructure_attribution"
    frozen = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    post = json.loads((folder / "posthoc_descriptives.json").read_text(encoding="utf-8"))
    verify = frozen["verification"]
    require(verify["invisible_bits_moved_the_prediction"] is False,
            "학습에 없는 비트는 예측을 바꾸지 못해야 한다")

    empty = post["empty_fingerprint_prediction"]
    gate = post["screening_gate_pIC50"]
    require(empty > gate, "빈 지문 예측이 선별 문턱보다 높아야 이 절의 설명이 성립한다")
    require(post["empty_fingerprint_passes_the_screening_gate"] is True,
            "빈 지문이 문턱을 통과한다는 기록과 값이 어긋난다")

    audit = json.loads((exp / "gate_justification/summary.json").read_text(encoding="utf-8"))
    stage = {row["stage"]: row for row in audit["sequential_stages"]}["predicted_activity"]
    passed = 1 - stage["removed"] / stage["input"]
    require(passed > 0.95, "활성 기준이 전수의 대부분을 통과시켰다는 설명과 수치가 맞아야 한다")

    low, high = frozen["headline"]["finalist_readable_fraction_range"]
    control = frozen["headline"]["control_readable_fraction"]
    require(0.80 < low <= high < 0.95, "후보의 읽히는 비트 비율이 기록된 범위를 벗어났다")
    require(abs(control - high) < 0.10,
            "후보와 비토퍼틴의 읽히는 비율 차이가 작다는 설명이 더 이상 맞지 않는다")

    table = list(rows(folder / "attribution.csv", "molecule_id", "role", "rank", "bit",
                      "train_molecules_with_bit", "fragment_smiles"))
    watched = [r for r in table if r["role"] in ("finalist", "positive_control")]
    shared = {}
    for position in ("1", "2"):
        bits = {r["molecule_id"]: r["bit"] for r in watched if r["rank"] == position}
        require(len(set(bits.values())) == 1,
                f"기여 {position}위 비트가 네 분자에서 같다는 설명이 더 이상 맞지 않는다")
        row = next(r for r in watched if r["rank"] == position)
        shared[position] = (row["bit"], row["fragment_smiles"],
                            int(row["train_molecules_with_bit"]))
        require(shared[position][2] > 180, "1·2위 비트는 학습 대부분에 있는 흔한 조각이어야 한다")

    common = [info["buckets"]["흔하다 (학습 50% 이상)"]["share_of_positive"]
              for key, info in post["molecules"].items() if info["role"] == "finalist"]
    require(min(common) > 0.40, "흔한 조각이 기여의 40% 이상이라는 설명과 값이 어긋난다")
    for key, info in post["molecules"].items():
        require(info["buckets"]["보이지 않는다 (학습 0개)"]["share_of_positive"] == 0.0,
                f"{key}에서 보이지 않는 비트의 기여가 0이 아니다")

    return [f"부분구조 기여 · 빈 지문 예측 {empty:.3f} > 선별 문턱 {gate} · "
            f"활성 기준은 전수의 {passed:.1%}를 통과시켰다",
            f"  읽히는 비트 비율 후보 {low:.1%}~{high:.1%} · 비토퍼틴 {control:.1%} — "
            "낯선 것은 조각이 아니라 조합이다",
            f"  기여 1위 비트 {shared['1'][0]} `{shared['1'][1]}` 학습 {shared['1'][2]}개 · "
            f"2위 비트 {shared['2'][0]} `{shared['2'][1]}` 학습 {shared['2'][2]}개 — 네 분자 공통",
            f"  흔한 조각이 가져가는 몫 {min(common):.1%}~{max(common):.1%} · "
            "학습에 없는 비트의 기여는 전부 0.0"]


def replication_audit(exp):
    """2·8절 — 두 번째 모델에 같은 검정을 돌린 결과와 순위상관의 공짜 바닥."""
    import hashlib
    folder = exp / "chemprop_replication"
    sha = hashlib.sha256((folder / "decision_protocol.json").read_bytes()).hexdigest()
    match("chemprop_replication", "decision_protocol.sha256",
          (folder / "decision_protocol.sha256").read_text(encoding="utf-8").split()[0], sha)
    null = json.loads((folder / "y_randomization_summary.json").read_text(encoding="utf-8"))
    curve = json.loads((folder / "learning_curve_summary.json").read_text(encoding="utf-8"))
    post = json.loads((folder / "posthoc_baselines.json").read_text(encoding="utf-8"))
    rf = json.loads((exp / "y_randomization/summary.json").read_text(encoding="utf-8"))

    require(null["paired_with_random_forest"] is True and
            null["pairing_max_abs_difference"] < 1e-9,
            "RF와 같은 치환을 썼다는 짝 검증이 통과한 기록이어야 한다")
    require(curve["anchor_max_abs_difference"] < 1e-9,
            "비율 1.0이 동결된 Chemprop 시험 MAE를 재현해야 한다")

    cp = {row["metric"]: row for row in rows(
        folder / "null_comparison.csv", "metric", "observed", "null_median", "p_value",
        "replicates_at_least_as_extreme")}
    rf_metrics = rf["per_metric"]
    require(sorted(cp) == sorted(rf_metrics),
            "두 모델을 비교한 지표 집합이 달라졌다 — 글자 그대로의 반복이 아니다")

    for model, value in (("Chemprop", float(cp["test_MAE"]["replicates_at_least_as_extreme"])),
                         ("RandomForest",
                          float(rf_metrics["test_MAE"]["replicates_at_least_as_extreme"]))):
        require(value == 0, f"{model}의 시험 MAE를 따라온 치환이 있다면 8절 ⑤를 다시 써야 한다")

    cp_ef, rf_ef = float(cp["random_panel_EF_1pct"]["p_value"]), rf_metrics[
        "random_panel_EF_1pct"]["p_value"]
    require(rf_ef < 0.05 <= cp_ef,
            "선별 주장이 RF에서만 살아남는다는 8절 ⑤의 대비가 더 이상 맞지 않는다")
    require(float(cp["random_panel_AUROC"]["observed"]) < 0.5,
            "Chemprop 패널 AUROC가 0.5 아래라는 설명과 값이 어긋난다")

    size = post["trivial_baseline"]["scores"]["test"]["spearman"]
    cp_rho = float(cp["test_spearman"]["observed"])
    rf_rho = rf["observed"]["test_spearman"]
    require(cp_rho < size < rf_rho,
            "중원자수 기준선이 두 모델 사이에 있다는 2절의 문장이 더 이상 맞지 않는다")
    require(post["status"].startswith("POST_HOC"),
            "크기 기준선은 사후 분석으로 표시돼 있어야 한다")
    require(post["hypothesis_1_early_stopping_selection"][
                "rho_epoch_vs_test_spearman"] < 0.1,
            "조기 종료가 귀무 순위상관을 설명하지 않는다는 기록과 값이 어긋난다")

    flat = {row["fraction"]: row for row in rows(
        folder / "curve_summary.csv", "arm", "fraction", "test_spearman_median")
        if row["arm"] == "molecules"}
    small, full = float(flat["0.2"]["test_spearman_median"]), float(
        flat["1.0"]["test_spearman_median"])
    require(max(small, full) < size,
            "Chemprop의 순위상관이 기준선을 넘지 못한다는 8절 ⑥의 문장과 값이 어긋난다")

    return ["",
            f"[2·8절] 두 모델 모두 시험 MAE를 따라온 치환 0/500 — Chemprop "
            f"{float(cp['test_MAE']['observed']):.3f}, RF {rf['observed']['test_MAE']:.3f}",
            f"[8절 ⑤] 상위 1% 선별은 RF만 — EF p = {rf_ef:.3f} 대 Chemprop {cp_ef:.3f}, "
            f"Chemprop 패널 AUROC {float(cp['random_panel_AUROC']['observed']):.3f}",
            f"[2절] 순위상관의 공짜 바닥 {size:.3f}(중원자수 1변수) — Chemprop {cp_rho:.3f}은 그 "
            f"아래, RF {rf_rho:.3f}의 몫은 위로 {rf_rho - size:.3f}",
            f"[8절 ⑥] Chemprop 순위상관은 43개 {small:.3f} → 213개 {full:.3f}로 평평하다 — "
            f"자료를 늘려도 기준선을 넘지 않는다"]


def disease_context(exp):
    """9절 — 질환 맥락의 선언된 사후 주석."""
    lines = []

    brain = json.loads((exp / "brain_exposure/summary.json").read_text(encoding="utf-8"))
    match("brain_exposure", "패널 크기", brain["panel_replay"]["expected"],
          brain["panel_replay"]["candidates"])
    spread = brain["panel_distribution"]
    cheap = next(t for t in brain["tradeoff"] if t["bbb_threshold"] == 0.8)
    lines.append(f"뇌 노출 · 비토퍼틴 BBB {brain['bitopertin']['BBB_Martins']:.3f} · "
                 f"패널 {brain['panel_replay']['candidates']}개 중 "
                 f"{spread['fraction_above_bitopertin'] * 100:.1f}%가 더 높음 · "
                 f"BBB<0.8이면 후보 {cheap['candidates']}개/골격 {cheap['scaffolds']}개, "
                 f"포기 활성 {cheap['activity_given_up_pIC50']:.3f} pIC50 "
                 f"(1순위 {cheap['top1']}, 원래 {cheap['top1_original_rank']}위)")

    adr = json.loads((exp / "adr_profile/summary.json").read_text(encoding="utf-8"))
    skin = adr["disease_relevant"]["Skin_Reaction"]
    worse = adr["worse_than_bitopertin"]
    scored = adr["scored_endpoints"]["count"]
    candidate_skin = [v for k, v in skin.items() if k.startswith("CHEMBL")]
    lines.append("이상반응 · 비토퍼틴보다 높은 독성 항목 "
                 + " · ".join(f"{m} {n}/{scored}" for m, n in worse.items())
                 + f" · Skin_Reaction 비토퍼틴 {skin['bitopertin']:.3f} / 풀 중앙값 "
                 f"{skin['pool_median']:.3f} / 후보 {min(candidate_skin):.3f}~"
                 f"{max(candidate_skin):.3f}")

    heme = frozen(exp, "heme_pathway",
                  "9f660df45da85dd9f590c1644083fbcbbc7c973b2e1f9415f8b1441d4ee440cb")
    for name in ("finalist", "docked"):
        counts = heme["per_set"][name]["grades"]
        require(counts["E"] == heme["per_set"][name]["rows"],
                f"heme_pathway {name} 집합은 전부 E등급이어야 한다")
    pool = heme["per_set"]["qualified"]["grades"]
    forward = heme["by_direction"]["more_PPIX"]
    require(forward["A"] == forward["B"] == forward["D"] == 0,
            "PPIX 증가 방향에는 A·B·D가 없어야 한다")
    lines.append(f"헴 경로 · 효소 {len(heme['enzymes'])}개 · 최종 후보 "
                 f"{heme['per_set']['finalist']['rows']}행 전부 E · 도킹 "
                 f"{heme['per_set']['docked']['rows']:,}행 전부 E · 통과 모분자 A {pool['A']} "
                 f"/ B {pool['B']} / C {pool['C']} / D {pool['D']} · "
                 f"PPIX 증가 방향 A·B·D 0건")

    fech = frozen(exp, "fech_offtarget",
                  "ff05b58bceebf2ecf8a2c2d24f253d63fb173db873329586c5381ce1606b5570")
    qualified = fech["sets"]["qualified"]["grades"]
    lines.append(f"FECH 단독(PubChem 포함) · 통과 모분자 B {qualified['B']} / C {qualified['C']} "
                 f"/ D {qualified['D']} / E {qualified['E']:,} — ChEMBL만으로는 전부 E")
    return lines


def docked_total(exp):
    """표 3 — 8WFJ 전체 실행 수와 기하 통과율, 그리고 같은 기준의 배경 통과율."""
    ids = set()
    for path in sorted(exp.glob("docking_8wfj*/**/gnina_runs.json")):
        ids.update(job["id"] for job in
                   json.loads(path.read_text(encoding="utf-8"))["jobs"] if job.get("id"))
    with gzip.open(exp / "full_library/selection/qualified.csv.gz", "rt",
                   encoding="utf-8-sig", newline="") as handle:
        pool = {row["molecule_id"] for row in csv.DictReader(handle)}
    overlap = ids & pool
    rows = []
    with (exp / "docking_8wfj_disagreement/background_rate.csv").open(
            encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    groups = Counter()
    passes = Counter()
    for row in rows:
        groups[row["group"]] += 1
        passes[row["group"]] += row["meets"].strip() in ("1", "True", "true")
    prior = "prior_candidate"
    panel = "disagreement_40"
    return [f"8WFJ 전체 실행 {len(ids)}개 · 통과 모분자와 겹치는 것 {len(overlap)}개 "
            f"(나머지 {len(ids) - len(overlap)}개는 대조군)",
            f"기하 통과율 · 엇갈림 패널 {passes[panel]}/{groups[panel]} "
            f"({passes[panel] / groups[panel] * 100:.1f}%) 대 배경 {passes[prior]}/{groups[prior]} "
            f"({passes[prior] / groups[prior] * 100:.1f}%) — 반드시 같이 쓴다"]


def lead_optimization(exp):
    """10절 — 말초 제한을 겨냥한 트랙 설계와 트랙별 단일 병목(무결함 시드 대조 포함)."""
    folder = exp / "lead_optimization"
    summary_path = folder / "summary.json"
    summary = record(summary_path)
    truth = {"True": True, "False": False}
    gates = ("tc_seed", "tc_train", "mw", "logp", "esol", "tpsa", "rascore", "scscore",
             "bbb", "fixed_admet5", "rf_activity", "rf_selectivity")
    steps = ((1, "1_novel_dedup"), (2, "2_distance"), (3, "3_physchem"),
             (4, "4_synthesis"), (5, "5_admet"), (6, "6_activity_selectivity"))
    tracks = sorted(summary["funnel"])
    require(tracks == ["track1_bitopertin", "track2_mpo", "track3_clean_seed"],
            "두 설계 트랙과 무결함 시드 대조 트랙이 모두 있어야 한다")

    scored = list(rows(folder / "scored_all.csv", "molecule_id", "track", "seed_id",
                       "DILI", "scscore", "BBB_Martins", "tpsa_A2",
                       *(f"pass_{name}" for name in gates),
                       *(f"pass_step{number}" for number, _ in steps),
                       *(f"cum_step{number}" for number, _ in steps)))
    funnel_path = folder / "funnel_ab.csv"
    funnel = {}
    for row in rows(funnel_path, "track", "stage_key", "count"):
        key = (row["track"], row["stage_key"])
        require(key not in funnel, f"{funnel_path}: 중복된 단계 {key}")
        funnel[key] = int(row["count"])

    # 누적 생존을 원자료에서 동결된 1~6단계 순서 그대로 다시 세어 요약·깔때기와 맞춘다.
    for track in tracks:
        alive = [row for row in scored if row["track"] == track]
        match(summary_path, f"{track}/0_raw_draws",
              summary["funnel"][track]["0_raw_draws"], summary["tracks"][track]["draws"])
        for number, stage in steps:
            alive = [row for row in alive if truth[row[f"pass_step{number}"]]]
            for row in alive:
                require(truth[row[f"cum_step{number}"]],
                        f"{folder}: {row['molecule_id']}의 cum_step{number} 기록이 재계산과 다르다")
            match(summary_path, f"{track}/{stage}", summary["funnel"][track][stage], len(alive))
            match(funnel_path, f"{track}/{stage}", funnel[(track, stage)], len(alive))
        require(summary["funnel"][track]["5_admet"] == 0
                and summary["funnel"][track]["6_activity_selectivity"] == 0,
                f"{track}: 엄격 기준 통과 0개라는 보고가 원자료와 다르다")

    # 10절의 도킹은 선언된 사후 주석이므로 표 3의 8WFJ 전체 실행 수에 섞이면 안 된다.
    counted = {job["id"] for path in sorted(exp.glob("docking_8wfj*/**/gnina_runs.json"))
               for job in record(path)["jobs"] if job.get("id")}
    local = {job["id"] for job in record(folder / "docking_8wfj/gnina_runs.json")["jobs"]
             if job.get("id")}
    require(local and not (counted & local),
            "10절 도킹이 표 3의 8WFJ 전체 실행 수에 섞여 들어갔다")

    survival = {track: "→".join(str(summary["funnel"][track][stage]) for _, stage in steps)
                for track in tracks}
    budgets = [summary["tracks"][track]["draws"] for track in tracks]
    require(len(set(budgets)) == 1, "세 트랙의 생성 예산이 같아야 비교가 성립한다")
    lines = [f"목적 지향 설계 · 같은 예산 {budgets[0]:,}회 × 3트랙 · "
             f"엄격 기준 최종 통과 " + " · ".join(f"0/{n:,}" for n in budgets)
             + " — 사후 임계값 완화 없음",
             f"단계별 생존 · Track 1 {survival['track1_bitopertin']} · "
             f"Track 2 {survival['track2_mpo']} · "
             f"Track 3 {survival['track3_clean_seed']} (1단계→6단계)"]

    index = {row["molecule_id"]: row for row in scored}
    pocket = indexed(folder / "docking_8wfj_check.csv", "molecule_id", "track",
                     "shared_native_residues", "native_pocket_residues", "meets_pocket_geometry")
    seeds = indexed(folder / "seeds.csv", "seed_id", "seed_name", "BBB_Martins", "DILI",
                    "scscore", "tpsa_A2")
    # 각 트랙 대표의 병목은 하나뿐이어야 한다. 둘 이상이면 "단일 병목" 서술을 쓸 수 없다.
    for name, expected in (("LO_T1_0640", "pass_fixed_admet5"), ("LO_T2_0813", "pass_scscore")):
        row = index[name]
        failed = [f"pass_{gate}" for gate in gates if not truth[row[f"pass_{gate}"]]]
        require(failed == [expected], f"{name}의 병목이 하나가 아니다: {failed}")
        geometry = pocket[name]
        require(truth[geometry["meets_pocket_geometry"]],
                f"{name}의 8WFJ 포켓 기하가 통과가 아니다")
        seed = seeds[row["seed_id"]]
        bottleneck = (f"DILI {float(row['DILI']):.3f} (시드 {float(seed['DILI']):.3f})"
                      if expected == "pass_fixed_admet5" else
                      f"SCScore {float(row['scscore']):.2f} > 3.90 "
                      f"(시드 {float(seed['scscore']):.2f})")
        lines.append(
            f"{name} · 시드 {seed['seed_name']} · BBB {float(seed['BBB_Martins']):.3f}→"
            f"{float(row['BBB_Martins']):.3f} · TPSA {float(seed['tpsa_A2']):.1f}→"
            f"{float(row['tpsa_A2']):.1f} · 8WFJ 포켓 {geometry['shared_native_residues']}/"
            f"{geometry['native_pocket_residues']} 통과(사후 주석) · 단일 병목 {bottleneck}")

    # Track 3 — 출발 결함이 없는 시드로도 통과자가 없다는 대조. 병목은 합성 복잡도 하나다.
    t3_seeds = indexed(folder / "seeds_track3.csv", "seed_id", "seed_name",
                       "BBB_Martins", "DILI", "scscore", "tpsa_A2", "pass_fixed_admet5")
    require(sorted(t3_seeds) == ["CHEMBL3717903", "CHEMBL5005384"],
            "Track 3 시드는 CHEMBL3717903과 CHEMBL5005384여야 한다")
    for seed_id, seed in t3_seeds.items():
        require(truth[seed["pass_fixed_admet5"]],
                f"Track 3 시드 {seed_id}가 고정 ADMET 5종을 통과하지 않는다")
    require(float(t3_seeds["CHEMBL3717903"]["scscore"]) <= 3.90,
            "Track 3의 무결함 시드 CHEMBL3717903이 SCScore 3.90을 넘는다")
    t3_pocket = [row for row in rows(folder / "docking_8wfj_check.csv", "molecule_id")
                 if row["molecule_id"].startswith("LO_T3_")]
    require(not t3_pocket, "Track 3은 도킹하지 않기로 선언했는데 포켓 기하 판정이 있다")

    t3_step3 = [row for row in scored
                if row["track"] == "track3_clean_seed" and truth[row["cum_step3"]]]
    require(t3_step3, "Track 3의 3단계 생존자가 없으면 병목을 한 조건으로 말할 수 없다")
    require(all(not truth[row["pass_scscore"]] for row in t3_step3),
            "Track 3의 3단계 생존자 중 SCScore를 통과한 것이 있다")
    only_scscore = [row for row in t3_step3
                    if [f"pass_{gate}" for gate in gates if not truth[row[f"pass_{gate}"]]]
                    == ["pass_scscore"]]
    scores = sorted(float(row["scscore"]) for row in t3_step3)
    lines.append(
        f"Track 3(무결함 시드) · 시드 CHEMBL3717903(SCScore "
        f"{float(t3_seeds['CHEMBL3717903']['scscore']):.2f} · DILI "
        f"{float(t3_seeds['CHEMBL3717903']['DILI']):.3f}) + CHEMBL5005384(BBB "
        f"{float(t3_seeds['CHEMBL5005384']['BBB_Martins']):.3f}) · 8WFJ 도킹 없음 · "
        f"3단계 생존 {len(t3_step3)}개가 모두 SCScore {scores[0]:.2f}~{scores[-1]:.2f} > 3.90에서 탈락 "
        f"(그중 {len(only_scscore)}개는 탈락 조건이 SCScore 하나뿐)")

    runtime = summary["runtime"]
    lines.append(f"소요 시간 · 생성 {runtime['generation_wall_seconds']:.0f}초 · "
                 f"채점·필터 {runtime['scoring_and_filtering_wall_seconds']:.0f}초 · "
                 f"8WFJ 도킹 {runtime['docking_8wfj_wall_seconds']:.0f}초 · "
                 f"Track 3 생성 {runtime['track3_generation_wall_seconds']:.0f}초 · "
                 f"Track 3 채점·필터 {runtime['track3_scoring_and_filtering_wall_seconds']:.0f}초")
    return lines


def structure_pocket(exp):
    """5절 — 최종 3후보·비토퍼틴의 구조 기술자와 8WFJ 포켓 접촉(기하 관찰 한정)."""
    path = exp / "candidate_comparison/structure_pocket_profile.json"
    data = record(path)
    require(data["reference_contact_count"] == 17,
            f"{path}: 기준 리간드 접촉 잔기 수가 17개가 아니다")
    mols = data["molecules"]
    core = mols["CHEMBL4575765"]["murcko_scaffold"], mols["CHEMBL3717903"]["murcko_scaffold"]
    require(core[0] != core[1],
            "두 후보의 Murcko 골격이 같아졌다면 '골격이 갈린다'는 5절 서술을 다시 써야 한다")
    require(mols["CHEMBL1171829"]["pocket"]["status"] == "not docked",
            "비토퍼틴에 8WFJ 자세가 생겼다면 5절의 포켓 비교 범위를 다시 써야 한다")
    lines = []
    for mid in ("CHEMBL4931612", "CHEMBL4575765", "CHEMBL3717903", "CHEMBL1171829"):
        rec = mols[mid]
        pocket = rec["pocket"]
        shared = (f"8WFJ 공유 잔기 {pocket['shared_native_residues']}/17"
                  f"{'(기준 충족)' if pocket.get('meets_frozen_shared_rule') else '(기준 미달)'}"
                  if "shared_native_residues" in pocket else "8WFJ 자세 없음")
        lines.append(
            f"[5절] {mid} · TPSA {rec['tpsa_A2']:.2f} · HBD {rec['hbd']} · HBA {rec['hba']} · "
            f"RotB {rec['rotatable_bonds']} · Fsp3 {rec['fraction_csp3']:.3f} · "
            f"지방족 3차 아민 {rec['tertiary_aliphatic_amines']} · {shared} · "
            f"Murcko {rec['murcko_scaffold']}")
    lines.append("[5절] 포켓 접촉은 기하 관찰뿐이다 — 8WFJ 대조군 AUROC 0.50이므로 활성 근거가 아니다")
    return lines


def ensemble_posthoc(exp):
    """2절 — RF+Chemprop 단순 평균을 사후에 재집계한 결과(새 학습 없음)."""
    path = exp / "model_comparison/ensemble_check.json"
    data = record(path)
    test = data["splits"]["test"]
    patent = data["patent_pooled"]
    require(test["n"] == 46, f"{path}: 시험 집합이 46개가 아니다")
    require(patent["RF+Chemprop_mean"]["n"] == 49, f"{path}: 외부 특허가 49개가 아니다")
    mean, rf, chemprop = test["RF+Chemprop_mean"], test["RF"], test["Chemprop"]
    require(mean["MAE"] > rf["MAE"] and mean["spearman_rho"] < rf["spearman_rho"],
            "단순 평균이 시험 집합에서 RF를 이겼다면 '앙상블을 안 쓴 이유' 서술을 다시 써야 한다")
    require(patent["RF+Chemprop_mean"]["specificity"] < patent["Chemprop"]["specificity"],
            "단순 평균의 특허 특이도가 Chemprop 이상이면 같은 서술을 다시 써야 한다")
    return [f"[2절 사후] RF+Chemprop 단순 평균 · 시험 MAE {mean['MAE']:.3f} "
            f"(RF {rf['MAE']:.3f} · Chemprop {chemprop['MAE']:.3f}) · "
            f"시험 순위상관 {mean['spearman_rho']:.3f} (RF {rf['spearman_rho']:.3f}) · "
            f"외부 특허 특이도 {patent['RF+Chemprop_mean']['specificity']:.2f} "
            f"(RF {patent['RF']['specificity']:.2f} · Chemprop {patent['Chemprop']['specificity']:.2f}) "
            f"— 새 학습 없이 저장된 예측만 재집계, 순위 규칙은 그대로"]


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, help="다른 EPP_GlyT1 프로젝트의 루트")
    root = cli.parse_args().root
    if root is None:
        root = next((p for p in Path(__file__).resolve().parents if (p / "experiment").is_dir()), None)
    if root is None or not (root / "experiment").is_dir():
        cli.error("프로젝트의 experiment/ 폴더를 찾을 수 없습니다. --root 경로를 확인하세요.")
    exp = root / "experiment"
    try:
        parents, output = selection(exp)
        output += admet(exp, parents)
        output += structure_pocket(exp)
        output += models(exp)
        output += ensemble_posthoc(exp)
        output += sidelined_models(exp)
        output += synthesis_access(exp)
        output += docking_engines(exp)
        output += expansion(exp)
        output += seed_comparison(exp)
        output += docking(exp)
        output += docked_total(exp)
        output += gate_audit(exp)
        output += positive_control_audit(exp)
        output += limits(exp)
        output += model_is_not_noise(exp)
        output += attribution_audit(exp)
        output += replication_audit(exp)
        output += disease_context(exp)
        output += lead_optimization(exp)
    except (OSError, ValueError, KeyError, csv.Error, ArithmeticError, EOFError) as error:
        print(f"검산 실패: {error}", file=sys.stderr)
        return 1
    print("\n".join(output))
    return 0


if __name__ == "__main__":
    sys.exit(main())

