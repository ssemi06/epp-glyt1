"""Repeat split conformal after reserving calibration scaffolds from the original training set."""
import json
from math import ceil
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
sys.path.insert(0, str(EXP))
import model


def partition():
    data = pd.read_csv(model.RESULTS / "splits.csv")
    train = data.split.eq("train")
    groups = sorted(data.loc[train, "scaffold"].unique())
    cal_groups = np.random.default_rng(model.SEED).permutation(groups)[:ceil(len(groups) / 4)]
    data["role"] = data.split.replace({"train": "fit", "validation": "early_stop"})
    data.loc[train & data.scaffold.isin(cal_groups), "role"] = "calibration"
    if not data.molecule_id.is_unique or not data.smiles.is_unique or data.groupby("scaffold").role.nunique().max() != 1:
        raise ValueError("Structure or scaffold leakage in the refit")
    parts = {name: rows.sort_values("smiles") for name, rows in data.groupby("role")}
    if set(parts) != {"fit", "early_stop", "calibration", "test"}:
        raise ValueError("Incomplete refit split")
    return data, parts


def summarize(cal, test):
    rows = []
    for column in ["RandomForest", "Chemprop"]:
        residuals = (cal[column] - cal.pIC50).abs()
        group_max = residuals.groupby(cal.scaffold).max()
        for unit, scores in [("molecule", residuals), ("scaffold_max", group_max)]:
            k = ceil(0.90 * (len(scores) + 1))
            radius = np.inf if k > len(scores) else np.sort(scores)[k-1]
            low, high = test[column] - radius, test[column] + radius
            inside = test.pIC50.between(low, high)
            by_scaffold = inside.groupby(test.scaffold)
            rows.append({"model": column, "calibration_unit": unit, "calibration_units": len(scores),
                         "order_statistic": k, "radius": radius, "width": 2*radius,
                         "test_molecules": len(test), "covered_molecules": int(inside.sum()),
                         "test_scaffolds": test.scaffold.nunique(), "fully_covered_scaffolds": int(by_scaffold.all().sum())})
    return pd.DataFrame(rows)


def main():
    data, parts = partition()
    train, early = parts["fit"], parts["early_stop"]
    cfg = model.PROTOCOL["random_forest"]
    rf = RandomForestRegressor(n_estimators=cfg["trees"], min_samples_leaf=cfg["min_samples_leaf"],
                               random_state=model.SEED, n_jobs=1)
    rf.fit(model.fingerprint_matrix(train.smiles), train.pIC50)
    graph, checkpoint, history = model.fit_chemprop(train, early)
    evaluation = pd.concat([parts["calibration"], parts["test"]]).copy()
    evaluation["RandomForest"] = rf.predict(model.fingerprint_matrix(evaluation.smiles))
    evaluation["Chemprop"] = model.graph_predict(graph, model.graphs(evaluation.smiles), checkpoint["mean"], checkpoint["scale"])
    if not np.isfinite(evaluation[["RandomForest", "Chemprop"]]).all().all():
        raise ValueError("Nonfinite refit prediction")
    results = summarize(evaluation.loc[evaluation.role.eq("calibration")], evaluation.loc[evaluation.role.eq("test")])
    data[["molecule_id", "scaffold", "split", "role"]].to_csv(OUT / "refit_splits.csv", index=False)
    evaluation[["role", "molecule_id", "scaffold", "pIC50", "RandomForest", "Chemprop"]].to_csv(
        OUT / "refit_predictions.csv", index=False)
    results.to_csv(OUT / "refit_coverage.csv", index=False)
    protocol = {
        "design": "Sensitivity analysis refitting both original model classes. No refit prediction is used as a shortlist center.",
        "seed": model.SEED,
        "calibration_assignment": "Shuffle sorted original training scaffolds with NumPy default_rng(seed). Reserve the first ceil(25% of scaffold count). Assignment uses no activities.",
        "fitting": "Use original hyperparameters; train on remaining scaffolds. Original validation is used only for Chemprop early stopping. Keep both models.",
        "evaluation": "All original test molecules, including those used in earlier project evaluations. Coverage in the frozen-model experiment and in this refit is not independent.",
        "radius": "For calibration size n use ascending order ceil(0.9*(n+1)), with +infinity beyond n. A scaffold score is its maximum absolute residual.",
        "parts": {name: {"molecules": len(group), "scaffolds": group.scaffold.nunique()} for name, group in parts.items()},
        "chemprop_best_epoch": checkpoint["epoch"], "chemprop_epochs_run": len(history),
        "inputs_sha256": {p.name: model.sha256(p) for p in (model.RESULTS / "splits.csv", model.PROTOCOL_PATH, EXP / "model.py")}
    }
    (OUT / "refit_protocol.json").write_text(json.dumps(protocol, indent=2) + "\n", encoding="utf-8")
    print(results.to_string(index=False))


if __name__ == "__main__":
    main()
