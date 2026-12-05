"""Measure how a separately curated publication with indirect uptake evidence changes RF results."""
import argparse
from pathlib import Path
import json

import joblib
import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.metrics import mean_absolute_error

from single_task import EXPERIMENT, OUT, RF, SPLITS, model, parent_key


def run(source):
    extra = pd.read_csv(source)
    strict = pd.read_csv(SPLITS)
    train, held = strict[strict.split.eq("train")], strict[strict.split.ne("train")]
    locked_t1 = pd.read_csv(EXPERIMENT / "model_results/splits.csv").query("split == 'test'")
    external = pd.read_csv(EXPERIMENT / "week2_validation/predictions.csv")
    protected_parents = set(locked_t1.smiles.map(parent_key)) | set(external.parent_connectivity)
    extra["parent"] = extra.smiles.map(parent_key)
    if extra.smiles.duplicated().any() or not np.isfinite(extra.pIC50).all():
        raise ValueError("Invalid secondary exact-label structures")
    extra["status"] = np.select(
        [extra.parent.isin(protected_parents), extra.parent.isin(held.parent),
         extra.scaffold.isin(held.scaffold), extra.parent.isin(train.parent)],
        ["protected_external_parent", "held_glyt2_parent", "held_glyt2_scaffold", "existing_fit_parent"],
        default="used")
    added = extra[extra.status.eq("used")]
    combined = pd.concat([train, added], ignore_index=True).sort_values("smiles")
    if set(combined.parent) & set(held.parent) or set(combined.scaffold) & set(held.scaffold):
        raise ValueError("Held-out GlyT2 overlap in secondary fit")
    forest = joblib.load(RF)
    augmented = clone(forest).fit(model.fingerprint_matrix(combined.smiles), combined.pIC50)
    reps = pd.read_csv(EXPERIMENT / "full_library/selection/representatives.csv")
    results = {}
    for name, part in [("validation", held[held.split.eq("validation")]), ("test", held[held.split.eq("test")])]:
        features = model.fingerprint_matrix(part.smiles)
        results[name] = {"n": len(part), "strict_RF_MAE": mean_absolute_error(part.pIC50, forest.predict(features)),
                         "augmented_RF_MAE": mean_absolute_error(part.pIC50, augmented.predict(features))}
    rep_features = model.fingerprint_matrix(reps.smiles)
    reps = reps[["molecule_id"]].copy()
    reps["strict_rf_pIC50"] = forest.predict(rep_features)
    reps["augmented_rf_pIC50"] = augmented.predict(rep_features)
    reps["change_in_glyt2_pIC50"] = reps.augmented_rf_pIC50 - reps.strict_rf_pIC50
    extra.to_csv(OUT / "single_sensitivity_eligibility.csv", index=False)
    reps.to_csv(OUT / "single_sensitivity_candidates.csv", index=False)
    record = {
        "design": "Exploratory sensitivity analysis; retain original primary train/validation/test assignments, RF features and hyperparameters. Add only the secondary publication's training-eligible structures after excluding primary held-out scaffolds, locked parent structures, and parents already in the primary fit. Score primary GlyT2 validation/test and original three GlyT1 candidates. Secondary fit not used to select or score the library.",
        "source": source.name, "source_sha256": model.sha256(source), "strict_model_sha256": model.sha256(RF),
        "split_sha256": model.sha256(SPLITS), "strict_train_structures": len(train),
        "secondary_available": len(extra), "secondary_eligible": len(added),
        "secondary_dispositions": extra.status.value_counts().to_dict(), "augmented_train_structures": len(combined),
        "source_documents": sorted(extra.document_id.unique()), "held_metrics": results,
    }
    (OUT / "single_sensitivity_summary.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(results), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    run(parser.parse_args().source.resolve())
