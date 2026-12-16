"""Recalculate the report's comparisons from recorded per-molecule results."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import pandas as pd


EXPERIMENT = Path(__file__).resolve().parents[1] / "experiment"
MODELS = ("TrainMedian", "RandomForest", "Chemprop")


def recalculate():
    hashes = {}

    def read(name):
        path = EXPERIMENT / name
        with path.open("rb") as stream:
            hashes[name] = hashlib.file_digest(stream, "sha256").hexdigest()
        return pd.read_csv(path, low_memory=False)

    def errors(frame):
        return {model: round(float((frame[model] - frame.pIC50).abs().mean()), 3) for model in MODELS}

    predictions = read("model_results/predictions.csv")
    documents = read("feedback/document_predictions.csv")
    test = read("model_results/split_context.csv").set_index("split").loc["test"]
    models = {"validation_mae": errors(predictions.loc[predictions.split.eq("validation")]),
              "test_mae": errors(predictions.loc[predictions.split.eq("test")]),
              "held_document_pooled_mae": errors(documents), "development_rows": len(documents),
              "held_documents": documents.document_id.nunique(), "test_documents": int(test.documents),
              "test_documents_seen_in_train": int(test.documents_also_in_train)}

    replay = read("retrospective_enrichment/replay_scores.csv.gz")
    panel = replay.loc[replay.panel.eq("random")].copy()
    panel["numeric_id"] = panel.molecule_id.str.removeprefix("CHEMBL").astype(int)
    panel = panel.sort_values(["rf_pic50", "nearest_train_similarity", "numeric_id"], ascending=[False, False, True])
    budget = math.ceil(len(panel) * .01)
    representatives = panel.loc[panel.passes_cascade].drop_duplicates("scaffold")
    if set(representatives.molecule_id) != set(panel.loc[panel.is_scaffold_rep, "molecule_id"]):
        raise ValueError("Recovery replay and recorded representatives disagree")
    recovery = {"actives": int(panel.is_active.sum()), "background_unknown_activity": int((~panel.is_active).sum()),
                "one_percent_slots": budget, "rf_hits": int(panel.head(budget).is_active.sum()),
                "active_after_historical_gates_and_one_per_scaffold": int(representatives.is_active.sum())}

    single = read("generative/scores.csv")
    novelty = read("generative/novelty.csv")
    single_passing = single.loc[single.qualified].merge(novelty[["molecule_id", "release_scaffold_id_count"]],
                                                        on="molecule_id", validate="one_to_one")
    all_single = set(single.scaffold.dropna())
    seeds = read("generative/seed_sensitivity/draws.csv.gz")
    passing = seeds.loc[seeds.first_failure.eq("passed")]
    absent = set(passing.loc[passing.release_scaffold_id_count.eq(0), "scaffold"].dropna())
    external = pd.concat([read(f"external_libraries/scored/{source}/parents.csv.gz") for source in
                          ("drugbank", "coconut", "enamine", "zinc")])
    external = external.loc[external.qualified]
    external_absent = set(external.loc[external.release_scaffold_id_count.eq(0), "scaffold"].dropna())
    generation = {"single_draws": len(read("generative/draws.csv")), "single_parents_passing": len(single_passing),
                  "single_scaffolds": single_passing.scaffold.nunique(),
                  "single_absent_from_chembl": single_passing.loc[single_passing.release_scaffold_id_count.eq(0), "scaffold"].nunique(),
                  "four_seed_draws": seeds.groupby("seed_id").size().astype(int).to_dict(),
                  "four_seed_scaffolds": passing.scaffold.nunique(), "four_seed_absent_from_chembl": len(absent),
                  "four_seed_absent_from_both": len(absent - all_single), "external_scaffolds": external.scaffold.nunique(),
                  "external_absent_from_both": len(external_absent - all_single)}

    pairs = read("glyt2_selectivity/pair_checks.csv")
    favors_t2 = pairs.measured_direction.lt(0)
    agree = pairs.delta_predicted.mul(pairs.measured_direction).gt(0)
    held_agree = pairs.held_doc_rf_delta.mul(pairs.measured_direction).gt(0)
    exact = pairs.glyt1_relation.eq("=") & pairs.glyt2_relation.eq("=")
    direction = {"pairs": len(pairs), "exact_pairs": int(exact.sum()),
                 "always_glyt1_correct": int(pairs.measured_direction.gt(0).sum()), "rf_correct": int(agree.sum()),
                 "glyt2_favored_pairs": int(favors_t2.sum()), "rf_glyt2_correct": int(agree[favors_t2].sum()),
                 "held_document_rf_correct": int(held_agree.sum()), "held_document_rf_glyt2_correct": int(held_agree[favors_t2].sum()),
                 "outside_both_development_sets": int(pairs.outside_both_development_sets.sum())}

    fixed = read("selection_audit/finalist_decisions.csv")
    lead, = fixed.loc[fixed.median_decision.eq("selected"), "molecule_id"]
    raw = read("glyt2_selectivity/selectivity_scores.csv.gz").set_index("molecule_id").loc[lead]
    priority = {"id": lead, "fixed_top_three_activity_spread": round(float(fixed.predicted_pIC50.max() - fixed.predicted_pIC50.min()), 3),
                "deltas": {field: round(float(raw[field]), 2) for field in ("delta_rf", "delta_chemprop", "delta_multitask")}}

    def auc(frame, field, sign=1):
        strong = sign * frame.loc[frame.role.eq("strong"), field]
        weak = sign * frame.loc[frame.role.eq("weak"), field]
        wins = [(a > b) + 0.5 * (a == b) for a in strong for b in weak]
        return round(sum(wins) / len(wins), 3)

    # 선언된 사후 양성 대조 감사. 보고서 3·5절이 인용하는 세 수치를 그 폴더에서만 다시 센다.
    control = "gate_justification/positive_control/"
    counterfactual = read(control + "similarity_counterfactual.csv").set_index(["유사도_하한", "ADMET_규칙"])
    control_funnel = read(control + "funnel_positive_control.csv")
    dropout = read(control + "gate_dropout_matrix.csv").set_index("관문ID")
    thresholds = read(control + "robustness_thresholds.csv")
    topn = read(control + "robustness_topn.csv").set_index("상위N")
    draws = read(control + "robustness_bootstrap_draws.csv")
    lead = "CHEMBL4575765"
    ends = control_funnel.sort_values("단계").groupby("대조군").last()
    starts = control_funnel.sort_values("단계").groupby("대조군").first()
    positive_control = {
        "similarity_floor_counterfactual": {
            str(floor): {"qualified": int(counterfactual.loc[(floor, "fixed"), "통과군"]),
                         "fixed_admet_pass": int(counterfactual.loc[(floor, "fixed"), "ADMET_통과"]),
                         "frozen_finalists_left": int(counterfactual.loc[(floor, "fixed"), "동결_최종3_잔존"])}
            for floor in (0.3, 0.35, 0.631)},
        "cohort_end_to_end": {name: {"start": int(starts.loc[name, "입력"]),
                                     "survivors": int(ends.loc[name, "생존"]),
                                     "survival_rate": round(float(ends.loc[name, "출발_대비_생존율"]), 4)}
                              for name in sorted(ends.index)},
        "gate_dropout_on_potent121": {
            key: round(float(dropout.loc[gate, column]), 4)
            for key, gate, column in (("literature_lipinski_background", "G05", "배경_단독_탈락률"),
                                      ("literature_veber_background", "G06", "배경_단독_탈락률"),
                                      ("project_esol", "G04e", "potent121_탈락률"),
                                      ("tool_default_fixed_admet5", "G07", "potent121_탈락률"))},
        "lead_robustness": {
            "id": lead, "threshold_perturbations": int(len(thresholds)),
            "threshold_perturbations_kept": int(thresholds[f"{lead}_유지"].sum()),
            "intersection_size_by_top_n": {str(size): int(topn.loc[size, "교집합_크기"]) for size in (3, 5, 10)},
            "first_in_intersection_at_every_top_n": bool(topn["교집합"].str.split("|").str[0].eq(lead).all()),
            "bootstrap_draws": int(len(draws)), "bootstrap_median_rank1": int(draws.rank1.sum()),
            "bootstrap_in_intersection": int(draws.in_intersection.sum()),
            "bootstrap_intersection_size_one": int(draws.intersection_size.eq(1).sum())},
    }

    early = read("week3_docking/top_poses.csv")
    late = read("docking_engine_comparison/control_scores.csv")
    docking = {"9J8D_gnina_auc": auc(early, "CNNaffinity"), "9J8D_candidates": int(early.role.eq("candidate").sum()),
               "8WFJ_controls": len(late), "8WFJ_gnina_auc": auc(late, "gnina_CNNaffinity"),
               "8WFJ_vina_auc": auc(late, "vina_affinity_kcal_mol", -1)}
    return {"activity_models": models, "positive_recovery": recovery, "scaffold_sets": generation,
            "first_candidate": priority, "selectivity_benchmark": direction, "docking": docking,
            "positive_control_audit": positive_control, "input_sha256": hashes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Write the recalculated results to this JSON file")
    parser.add_argument("--check", type=Path, help="Compare the recalculated results with a saved JSON file")
    args = parser.parse_args()
    results = recalculate()
    if args.check and json.loads(args.check.read_text(encoding="utf-8")) != results:
        raise ValueError(f"Source data or calculated comparisons differ from {args.check}")
    rendered = json.dumps(results, ensure_ascii=False, indent=2) + "\n"
    if args.output:
        args.output.write_text(rendered, encoding="utf-8", newline="\n")
    print(rendered)
