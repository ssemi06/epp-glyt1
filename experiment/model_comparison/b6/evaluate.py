"""Compare a frozen descriptor model on the original GlyT1 split, patent panel and pass set."""
import json
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

OUT = Path(__file__).resolve().parent
COMPARISON = OUT.parent
EXP = COMPARISON.parent
sys.path.insert(0, str(EXP / "week2_validation"))
sys.path.insert(0, str(EXP))
from model_comparison.compare import csv, digest, error_metrics, within_assay
from week2_validation.analyze import performance

MODEL = "LightGBM"
SCORE = "lightgbm_pic50"
ID = "molecule_id"
SELECTION = EXP / "full_library/selection"
PATENTS = EXP / "week2_validation"
RULE = json.loads((EXP / "screening/protocol.json").read_bytes())
PLAN = json.loads((COMPARISON / "evaluation_protocol.json").read_bytes())


def identities(table):
    if table[ID].isna().any() or not table[ID].is_unique:
        raise ValueError("Missing or duplicated molecule ID")
    return table.set_index(ID)


def pair(original, new, same, add):
    """Align two complete populations by ID and check their shared evidence columns."""
    if set(new.index) != set(original.index):
        raise ValueError("The prediction IDs do not match the frozen cohort")
    aligned = new.loc[original.index]
    pd.testing.assert_frame_equal(original[same], aligned[same], check_exact=True)
    if aligned[add].isna().any().any() or not np.isfinite(aligned[add].to_numpy()).all():
        raise ValueError("Missing or non-finite prediction")
    return original.join(aligned[add], validate="one_to_one")


def split_tables():
    original = identities(csv(EXP / "model_results/splits.csv"))
    split = pair(original, identities(csv(OUT / "split_predictions.csv")),
                 ["smiles", "scaffold", "split", "pIC50"], [SCORE])
    if split.split.value_counts().to_dict() != PLAN["split_counts"] or split.groupby("scaffold").split.nunique().max() != 1:
        raise ValueError("Original scaffold partitions do not reconcile")
    held = identities(csv(COMPARISON / "heldout_predictions.csv"))
    compare = pair(held, split.loc[split.split.isin(PLAN["splits"])],
                   ["smiles", "scaffold", "split", "pIC50"], [SCORE]).reset_index().rename(columns={SCORE: MODEL})
    models = [*PLAN["models"], MODEL]
    settings = {**PLAN["paired_uncertainty"], "reference": MODEL}
    metrics, contrasts = error_metrics(compare, models, settings)
    # Convert historical model minus LightGBM to LightGBM minus each historical model.
    paired = contrasts[contrasts.model.ne(MODEL)].copy()
    paired["reference"] = paired.model
    paired["model"] = MODEL
    paired["delta_mae"] = -paired.delta_mae
    paired["ci_low"], paired["ci_high"] = -paired.ci_high.copy(), -paired.ci_low.copy()
    archived = csv(COMPARISON / "metrics.csv").set_index(["split", "model"])
    pd.testing.assert_frame_equal(metrics.set_index(["split", "model"]).loc[archived.index], archived)
    hits, picks = within_assay(compare, {"models": models})
    return {"metrics.csv": metrics, "paired_mae.csv": paired, "heldout_paired.csv": compare,
            "heldout_top3.csv": hits, "heldout_top3_picks.csv": picks}


def patent_tables():
    historical = identities(csv(PATENTS / "predictions.csv"))
    data = pair(historical, identities(csv(OUT / "patent_predictions.csv")), ["smiles"], [SCORE])
    data = pair(data, identities(csv(COMPARISON / "patent_predictions.csv")),
                ["assay_id", "patent_id", "IC50_relation", "bound_nM", "observed_active"],
                ["ChemBERTa-2", "AttentiveFP"]).reset_index()
    cutoff = RULE["min_predicted_pIC50"]
    cutoff_nm = 10 ** (9 - cutoff)
    positive = data.patent_relation.eq("<=") & data.patent_bound_nM.le(cutoff_nm)
    negative = data.patent_relation.eq(">=") & data.patent_bound_nM.gt(cutoff_nm)
    if (not (positive | negative).all() or not positive.equals(data.observed_active)
            or (len(data), int(positive.sum()), int(negative.sum())) != (49, 46, 3)):
        raise ValueError("Patents contain unresolved or mismatched activity bounds")
    data = data.rename(columns={"train_median_pic50": "TrainMedian", "rf_pic50": "RF",
                                "chemprop_pic50": "Chemprop", SCORE: MODEL})
    models = ["TrainMedian", "RF", "Chemprop", "ChemBERTa-2", "AttentiveFP", MODEL]
    groups = [("pooled", "", "", data)]
    groups += [("document_assay", doc, assay, g) for (doc, assay), g in data.groupby(["document_id", "assay_id"])]
    metrics, picks = [], []
    budget = RULE["max_representatives"]
    for scope, doc, assay, g in groups:
        group = g.assign(number=g[ID].str.removeprefix("CHEMBL").astype(int))
        for model in models:
            group["predicted_active"] = group[model].ge(cutoff)
            row = performance(group, model, "predicted_active", scope, doc, assay)
            row["AUROC"] = roc_auc_score(group.observed_active, group[model]) if group.observed_active.nunique() == 2 else np.nan
            metrics.append(row)
            if scope == "document_assay" and model != "TrainMedian":
                top = group.sort_values([model, "number"], ascending=[False, True]).head(budget)
                picks.append(dict(patent_id=group.patent_id.iat[0], document_id=doc, assay_id=assay, model=model,
                                  n=len(group), known_actives=int(group.observed_active.sum()),
                                  both_classes=(group.observed_active.nunique() == 2), n_selected=len(top),
                                  selected_ids="|".join(top[ID]), hits=int(top.observed_active.sum()),
                                  called_active_in_top3=int(top.predicted_active.sum()),
                                  hits_called_active_in_top3=int((top.predicted_active & top.observed_active).sum()),
                                  random_expected_hits=budget * group.observed_active.mean()))
    metrics = pd.DataFrame(metrics)
    archived = pd.read_csv(COMPARISON / "patent_metrics.csv", keep_default_na=False,
                           na_values={"specificity": [""], "balanced_accuracy": [""]})
    keys = ["scope", "document_id", "assay_id", "model"]
    cols = [c for c in archived if c not in keys]
    pd.testing.assert_frame_equal(metrics.set_index(keys).loc[archived.set_index(keys).index, cols],
                                  archived.set_index(keys)[cols])
    data["lightgbm_active"] = data[MODEL].ge(cutoff)
    fields = [ID, "patent_id", "document_id", "assay_id", "activity_id", "patent_examples", "patent_relation",
              "patent_bound_nM", "IC50_relation", "bound_nM", "observed_active", *models, "lightgbm_active"]
    return {"patent_metrics.csv": metrics, "patent_top3.csv": pd.DataFrame(picks),
            "patent_paired.csv": data[fields]}


def library_tables():
    original = identities(csv(SELECTION / "qualified.csv.gz"))
    base = pair(original, identities(csv(OUT / "qualified_predictions.csv.gz")), ["smiles"], [SCORE])
    old = identities(csv(COMPARISON / "qualified_predictions.csv.gz"))
    old_scores = ["RF", "RF_rank", "Chemprop", "Chemprop_rank", "ChemBERTa-2", "ChemBERTa-2_rank",
                  "AttentiveFP", "AttentiveFP_rank"]
    base = pair(base, old, ["smiles", "scaffold", "representative"], old_scores).reset_index()
    if (len(base), base.scaffold.nunique()) != (24962, 11891) or not np.array_equal(base.RF_rank, base.qualified_rank):
        raise ValueError("Original parent or scaffold counts or RF ranking changed")
    base["number"] = base[ID].str.removeprefix("CHEMBL").astype(int)
    ordered = base.sort_values([SCORE, "nearest_train_similarity", "number"], ascending=[False, False, True]).copy()
    ordered["lightgbm_score_rank"] = ordered[SCORE].rank(method="min", ascending=False).astype(int)
    ordered["lightgbm_pool_rank"] = np.arange(1, len(ordered) + 1)
    ordered["lightgbm_within_scaffold_rank"] = ordered.groupby("scaffold").cumcount() + 1
    leaders = ordered[ordered.lightgbm_within_scaffold_rank.eq(1)].copy()
    leaders["representative_rank"] = np.arange(1, len(leaders) + 1)
    top = leaders.head(RULE["max_representatives"])
    ranks = [SCORE, "lightgbm_score_rank", "lightgbm_pool_rank", "lightgbm_within_scaffold_rank"]
    fields = [ID, "smiles", "scaffold", "nearest_train_similarity", "representative", *old_scores, *ranks]
    leads = ordered[ordered.representative].sort_values("RF_rank")
    if leads[ID].tolist() != csv(SELECTION / "representatives_all_models.csv")[ID].tolist():
        raise ValueError("Original three nominated representatives changed")
    summary = pd.DataFrame([{
        "qualified_parents": len(ordered), "qualified_scaffolds": len(leaders),
        "lightgbm_unique_scores": ordered[SCORE].nunique(),
        "lightgbm_parents_in_score_ties": int(ordered[SCORE].duplicated(keep=False).sum()),
        "lightgbm_at_or_above_original_cutoff": int(ordered[SCORE].ge(RULE["min_predicted_pIC50"]).sum()),
        "rf_lightgbm_spearman": ordered.RF.corr(ordered[SCORE], method="spearman"),
        "chemprop_lightgbm_spearman": ordered.Chemprop.corr(ordered[SCORE], method="spearman"),
        "original_parents_in_top3": len(set(top[ID]) & set(leads[ID])),
        "original_scaffolds_in_top3": len(set(top.scaffold) & set(leads.scaffold)),
    }])
    return {"qualified_ranks.csv.gz": ordered[fields], "lead_ranks.csv": leads[fields],
            "scaffold_top3.csv": top[["representative_rank", *fields]], "pool_summary.csv": summary}


def main():
    b23 = json.loads((COMPARISON / "evaluation_manifest.json").read_bytes())
    frozen = {COMPARISON / name: val for name, val in b23["table_sha256"].items() if name in ("heldout_predictions.csv", "metrics.csv")}
    app = json.loads((COMPARISON / "application_protocol.json").read_bytes())
    frozen.update({EXP / name: val for name, val in {**PLAN["frozen_files_sha256"], **app["sources_sha256"]}.items()})
    fitted = json.loads((OUT / "model_manifest.json").read_bytes())
    frozen[OUT / "protocol.json"] = fitted["protocol_sha256"]
    for name in ["booster.txt", "split_predictions.csv", "qualified_predictions.csv.gz", "patent_predictions.csv"]:
        frozen[OUT / name] = fitted["outputs_sha256"][name]
    for path, sha in frozen.items():
        if digest(path) != sha:
            raise ValueError(f"Archived comparison input changed: {path}")
    results = {**split_tables(), **patent_tables(), **library_tables()}
    extra = [OUT / "model_manifest.json"]
    extra += [COMPARISON / name for name in ("evaluation_protocol.json", "application_protocol.json",
                                             "patent_metrics.csv", "patent_predictions.csv", "qualified_predictions.csv.gz")]
    with tempfile.TemporaryDirectory(dir=OUT) as temp:
        staging = Path(temp)
        for name, table in results.items():
            compression = {"method": "gzip", "mtime": 0} if name.endswith(".gz") else None
            table.to_csv(staging / name, index=False, lineterminator="\n", compression=compression)
        manifest = {"evaluation_code_sha256": digest(Path(__file__)),
                    "input_sha256": {p.relative_to(EXP).as_posix(): digest(p) for p in [*frozen, *extra]},
                    "output_sha256": {name: digest(staging / name) for name in results},
                    "outputs_rows": {name: len(table) for name, table in results.items()},
                    "uncertainty": PLAN["paired_uncertainty"]["resampling"],
                    "delta_mae_definition": "LightGBM MAE minus comparator MAE; negative favors LightGBM.",
                    "patent_rules": "Class from reviewed inclusive uptake bounds at fixed pIC50 6.5. Top three per patent by descending score then ascending numeric ID; a one-class assay has no specificity, balanced accuracy or AUROC. No regression error on a bound.",
                    "conditional_pool": "All 24,962 separately RF-qualified ChEMBL parents. Shared minimum ranks use score alone. Operational ranks break score ties by descending nearest-train similarity then ascending numeric ID. Select the first parent per scaffold for the three-place comparison."}
        (staging / "evaluation_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for name in [*results, "evaluation_manifest.json"]:
            (staging / name).replace(OUT / name)
    print(results["metrics.csv"].query("model == 'LightGBM'").to_string(index=False))
    print(results["patent_metrics.csv"].query("model == 'LightGBM'").to_string(index=False))
    print(results["lead_ranks.csv"][[ID, SCORE, "lightgbm_score_rank", "lightgbm_pool_rank"]].to_string(index=False))


if __name__ == "__main__":
    main()
