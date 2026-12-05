"""Compare two-target candidate predictions with exact and censored uptake pairs."""
import json
from pathlib import Path
import sys

import joblib
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
import model
from feedback.document_cv import parent_key
from feedback.selection_diagnostics import load_candidates


def attach_all(left, right, keys):
    merged = left.merge(right, on=keys, how="outer", validate="one_to_one", indicator=True)
    if not merged["_merge"].eq("both").all():
        raise ValueError(f"Unequal coverage joining by {keys}")
    return merged.drop(columns="_merge")


def score_table():
    qualified, rep_ids = load_candidates()
    cols = ["molecule_id", "qualified_rank", "representative", "predicted_pIC50", "chemprop_pIC50"]
    q = qualified[cols].rename(columns={"predicted_pIC50": "glyt1_rf_pIC50",
                                       "chemprop_pIC50": "glyt1_chemprop_pIC50"})
    q = attach_all(q, pd.read_csv(HERE / "single_candidates.csv.gz"), ["molecule_id"])
    q = attach_all(q, pd.read_csv(HERE / "multitask_scores.csv.gz"), ["molecule_id"])
    for method in ("rf", "chemprop", "multitask"):
        q[f"delta_{method}"] = q[f"glyt1_{method}_pIC50"] - q[f"glyt2_{method}_pIC50"]
    np.testing.assert_allclose(q.delta_multitask, q.multitask_delta_pIC50, atol=1e-6, rtol=0)
    q = q.drop(columns="multitask_delta_pIC50").sort_values("qualified_rank")
    q["delta_selected"] = q.glyt1_rf_pIC50 - q.glyt2_selected_pIC50
    deltas = q[["delta_rf", "delta_chemprop", "delta_multitask"]]
    if not np.isfinite(q.filter(regex=r"_pIC50$|^delta_").to_numpy()).all():
        raise ValueError("Missing or nonfinite target scores")
    representatives = q[q.representative]
    if representatives.molecule_id.tolist() != rep_ids:
        raise ValueError("Final three differ from the original screen")
    q.to_csv(HERE / "selectivity_scores.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    representatives.to_csv(HERE / "representatives.csv", index=False)
    return {"qualified": len(q), "representatives": rep_ids,
            "all_three_deltas_positive": int(deltas.gt(0).all(axis=1).sum()),
            "all_three_deltas_negative": int(deltas.lt(0).all(axis=1).sum()),
            "delta_spearman": deltas.corr(method="spearman").to_dict()}


def held_document_predictions(pairs, t1, t2):
    """Refit both RFs after holding a reference paper and all its observed parents out of both tasks."""
    sources = [EXP / "data/measurement_audit.csv", HERE / "curat_measurements.csv"]
    audit = pd.concat([pd.read_csv(path, usecols=["document_id", "smiles"]) for path in sources],
                      ignore_index=True).dropna().drop_duplicates()
    fit_sets = {}
    for task, frame in (("glyt1", t1), ("glyt2", t2)):
        fit = frame[frame.split.eq("train")].reset_index(drop=True).copy()
        fit["parent"] = fit.smiles.map(parent_key)
        fit_sets[task] = fit, model.fingerprint_matrix(fit.smiles)
    config = model.PROTOCOL["random_forest"]
    predictions = []
    for doc, group in pairs.groupby("document_id", sort=True):
        held_parents = set(group.smiles.map(parent_key))
        held_parents.update(audit.loc[audit.document_id.eq(doc), "smiles"].map(parent_key))
        held_features = model.fingerprint_matrix(group.smiles)
        rows = group[["document_id", "smiles"]].copy()
        for task, (fit, features) in fit_sets.items():
            usable = fit.document_id.ne(doc) & ~fit.parent.isin(held_parents)
            labels = fit.loc[usable, "pIC50"]
            if labels.nunique() < 2:
                raise ValueError(f"Too few training labels in {task} after withholding {doc}")
            forest = RandomForestRegressor(n_estimators=config["trees"], min_samples_leaf=config["min_samples_leaf"],
                                           random_state=model.SEED, n_jobs=1)
            forest.fit(features[usable], labels)
            rows[f"{task}_held_doc_rf"] = forest.predict(held_features)
            rows[f"{task}_held_doc_median"] = labels.median()
            rows[f"{task}_held_doc_fit_n"] = int(usable.sum())
        predictions.append(rows)
    return pd.concat(predictions, ignore_index=True)


def check_delta(pairs, predicted, prefix):
    relation = pairs.t2_over_t1_relation
    agrees = np.sign(predicted).eq(pairs.measured_direction)
    pairs[f"{prefix}direction_agrees"] = agrees.astype("boolean").where(pairs.measured_direction.ne(0))
    within = (relation.eq(">") & predicted.gt(pairs.delta_observed_boundary)
              | relation.eq("<") & predicted.lt(pairs.delta_observed_boundary))
    pairs[f"{prefix}within_reported_bound"] = within.astype("boolean").where(relation.ne("="))
    pairs[f"{prefix}exact_delta_error"] = (predicted - pairs.delta_observed_boundary).where(relation.eq("="))


def compare_pairs():
    pairs = pd.read_csv(EXP / "followup/glyt2_pairs.csv").query("endpoint == 'IC50'").copy()
    if pairs.smiles.duplicated().any():
        raise ValueError("Expected one paired IC50 context per structure in this release")
    single = pd.read_csv(HERE / "single_pairs.csv")
    keys = ["smiles", "document_id"]
    pairs = attach_all(pairs, single[keys + ["glyt2_rf_pIC50", "glyt2_chemprop_pIC50"]], keys)
    t1_selection = json.loads((model.RESULTS / "selection.json").read_text(encoding="utf-8"))
    rf_path = model.RESULTS / "random_forest.joblib"
    if t1_selection["selected_model"] != "RandomForest" or model.sha256(rf_path) != t1_selection["artifact_sha256"][rf_path.name]:
        raise ValueError("Unexpected frozen GlyT1 model")
    t2_selection = json.loads((HERE / "single_summary.json").read_text(encoding="utf-8"))["selected_model"]
    t2_name = {"RandomForest": "rf", "Chemprop": "chemprop"}[t2_selection]
    pairs["glyt1_rf_pIC50"] = joblib.load(rf_path).predict(model.fingerprint_matrix(pairs.smiles))
    pairs["glyt2_selected_pIC50"] = pairs[f"glyt2_{t2_name}_pIC50"]
    pairs["delta_predicted"] = pairs.glyt1_rf_pIC50 - pairs.glyt2_selected_pIC50
    for target in ("glyt1", "glyt2"):
        # IC50 > x nM is a left/downward bound after the negative log transform.
        pairs[f"{target}_pIC50_at_boundary"] = 9 - np.log10(pairs[f"{target}_nM"])
        pairs[f"{target}_pIC50_relation"] = pairs[f"{target}_relation"].map({"=": "=", ">": "<", "<": ">"})
    if pairs[["glyt1_pIC50_relation", "glyt2_pIC50_relation"]].isna().any().any():
        raise ValueError("Unrecognized concentration bound")
    pairs["delta_observed_boundary"] = np.log10(pairs.t2_over_t1_value)
    np.testing.assert_allclose(pairs.delta_observed_boundary,
                               pairs.glyt1_pIC50_at_boundary - pairs.glyt2_pIC50_at_boundary, atol=1e-8)
    relation = pairs.t2_over_t1_relation
    known_direction = np.select(
        [relation.isin(["=", ">"]) & pairs.delta_observed_boundary.gt(0),
         relation.isin(["=", "<"]) & pairs.delta_observed_boundary.lt(0)],
        [1, -1], default=0)
    pairs["measured_direction"] = known_direction
    check_delta(pairs, pairs.delta_predicted, "")

    t1 = pd.read_csv(model.RESULTS / "splits.csv").merge(
        pd.read_csv(model.CURATED, usecols=["molecule_id", "document_id"]), on="molecule_id", validate="one_to_one")
    t2 = pd.read_csv(HERE / "single_splits.csv")
    parent = pairs.smiles.map(parent_key)
    for name, frame in (("glyt1", t1), ("glyt2", t2)):
        dev = frame[frame.split.isin(["train", "validation"])]
        pairs[f"{name}_dev_parent_overlap"] = parent.isin(dev.smiles.map(parent_key))
        pairs[f"{name}_dev_document_overlap"] = pairs.document_id.isin(dev.document_id)
    pairs["outside_both_development_sets"] = ~pairs.filter(regex=r"_dev_(?:parent|document)_overlap$").any(axis=1)
    pairs = attach_all(pairs, held_document_predictions(pairs, t1, t2), keys)
    comparisons = []
    for method in ("rf", "median"):
        prefix = f"held_doc_{method}_"
        pairs[prefix + "delta"] = pairs[f"glyt1_held_doc_{method}"] - pairs[f"glyt2_held_doc_{method}"]
        check_delta(pairs, pairs[prefix + "delta"], prefix)
        for doc, group in [("all", pairs), *pairs.groupby("document_id", sort=True)]:
            counts = {"model": method, "document_id": doc, "pairs": len(group),
                      "direction_known": group[prefix+"direction_agrees"].count(),
                      "direction_agrees": group[prefix+"direction_agrees"].sum(),
                      "inequalities": group[prefix+"within_reported_bound"].count(),
                      "within_bound": group[prefix+"within_reported_bound"].sum()}
            for sign, target in ((1, "glyt1"), (-1, "glyt2")):
                relevant = group.loc[group.measured_direction.eq(sign), prefix+"direction_agrees"]
                counts[f"{target}_favored_n"] = len(relevant)
                counts[f"{target}_favored_correct"] = relevant.sum()
            comparisons.append(counts)
    pd.DataFrame(comparisons).to_csv(HERE / "pair_document_evaluation.csv", index=False)
    pairs.to_csv(HERE / "pair_checks.csv", index=False)
    groups = {}
    for name, rows in (("all", pairs), ("outside_both_development_sets", pairs[pairs.outside_both_development_sets])):
        groups[name] = {"pairs": len(rows), "documents": int(rows.document_id.nunique()),
                        "exact_pairs": int(rows.exact_delta_error.notna().sum()),
                        "direction_known": int(rows.direction_agrees.notna().sum()),
                        "direction_agrees": int(rows.direction_agrees.sum()),
                        "bounded_pairs": int(rows.within_reported_bound.notna().sum()),
                        "within_bound": int(rows.within_reported_bound.sum()),
                        "per_direction": {target: {"measured": int(rows.measured_direction.eq(sign).sum()),
                            "agrees": int(rows.loc[rows.measured_direction.eq(sign), "direction_agrees"].sum())}
                            for target, sign in (("GlyT1", 1), ("GlyT2", -1))}}
    return t2_selection, groups


def main():
    results = score_table()
    t2_selection, pairs = compare_pairs()
    results.update({"axis_models": {"GlyT1": "RandomForest", "GlyT2": t2_selection},
                    "delta_definition": "pIC50(GlyT1) minus pIC50(GlyT2), log10[IC50(GlyT2)/IC50(GlyT1)].",
                    "pair_checks": pairs})
    (HERE / "summary.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
