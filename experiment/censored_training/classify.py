"""Paired binary classifiers on the frozen original and repeated scaffold partitions."""

import argparse
from datetime import datetime, timezone
from importlib.metadata import version
import json
import time
from pathlib import Path
import sys

import joblib
import numpy as np
import pandas as pd
import torch
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import average_precision_score, roc_auc_score

from curate import EXP, OUT, attach_split, source_tables
import model
from metrics_ranking import classification

ID = ["molecule_id", "smiles", "scaffold"]
CONTEXT = ["document_id", "assay_id"]
SCORES = ["TrainPrevalence", "RandomForest", "Chemprop"]
ARMS = ["exact_only", "exact_plus_bounds"]


def metrics(rows, name):
    y = rows.active.eq(1)
    pos = rows[name].ge(classification.DECISION_THRESHOLD)
    tp, fn, tn, fp = int((y & pos).sum()), int((y & ~pos).sum()), int((~y & ~pos).sum()), int((~y & pos).sum())
    sens = tp / (tp + fn) if tp + fn else np.nan
    spec = tn / (tn + fp) if tn + fp else np.nan
    return {"n": len(rows), "active": int(y.sum()), "tp": tp, "fn": fn, "tn": tn, "fp": fp,
            "sensitivity": sens, "specificity": spec, "balanced_accuracy": (sens + spec) / 2,
            "AUROC": roc_auc_score(y, rows[name]) if y.nunique() == 2 else np.nan,
            "AP": average_precision_score(y, rows[name]) if y.any() else np.nan}


def fit_and_score(part, features, graphs, seed, arm, include_external):
    train = part[part.split.eq("train") | (part.split.eq("extra") & (arm == "exact_plus_bounds"))]
    validation = part[part.split.eq("validation")]
    evaluation = part[part.split.isin(["validation", "test", "external"] if include_external else ["validation", "test"])]
    if set(train.scaffold) & set(evaluation.scaffold) or not train.molecule_id.is_unique:
        raise ValueError("A held-out scaffold or a duplicate training ID entered fitting")
    labels = part.active.to_numpy(dtype=int)
    cfg = model.PROTOCOL["random_forest"]
    forest = RandomForestClassifier(n_estimators=cfg["trees"], min_samples_leaf=cfg["min_samples_leaf"],
                                    max_features=1.0, random_state=model.SEED, n_jobs=1)
    forest.fit(features[train.index], labels[train.index])
    net, best_epoch, epochs = classification.fit_graph_classifier(graphs, labels, train, validation)
    scored = evaluation[["molecule_id", *CONTEXT, "split", "active"]].copy()
    scored["split_seed"], scored["arm"] = seed, arm
    scored["TrainPrevalence"] = labels[train.index].mean()
    scored["RandomForest"] = forest.predict_proba(features[evaluation.index])[:, 1]
    eval_graphs = [graphs[i] for i in evaluation.index]
    scored["Chemprop"] = model.graph_predict(net, eval_graphs, 0.0, 1.0)
    if not scored[SCORES].apply(lambda c: c.between(0, 1)).all().all():
        raise ValueError("Probabilities outside [0,1]")
    if include_external:
        joblib.dump(forest, OUT / f"{arm}_rf.joblib", compress=3)
        torch.save(net.state_dict(), OUT / f"{arm}_chemprop.pt")
        rf_restored = joblib.load(OUT / f"{arm}_rf.joblib")
        net.load_state_dict(torch.load(OUT / f"{arm}_chemprop.pt", map_location="cpu", weights_only=True))
        np.testing.assert_array_equal(rf_restored.predict_proba(features[evaluation.index])[:, 1], scored.RandomForest)
        np.testing.assert_array_equal(model.graph_predict(net, eval_graphs, 0.0, 1.0), scored.Chemprop)
    fit = {"split_seed": seed, "arm": arm, "train": len(train), "active": int(train.active.sum()),
           "below_threshold": int(train.active.eq(0).sum()), "train_scaffolds": train.scaffold.nunique(),
           "best_epoch": best_epoch, "epochs_run": epochs}
    return scored, fit


def score_partition(split, seed, bounds, exact, external, include_external):
    base = split.merge(exact[ID + ["pIC50", *CONTEXT]], on=ID + ["pIC50"], validate="one_to_one")
    if len(base) != len(exact) or {name: int(n) for name, n in base.split.value_counts().items()} != {
        "train": 213, "validation": 46, "test": 46
    }:
        raise ValueError("Invalid frozen partition")
    base["active"] = base.pIC50.ge(classification.ACTIVE_THRESHOLD).astype(int)
    candidates = attach_split(bounds[bounds.source_disposition.eq("candidate")], split)
    extras = candidates.loc[candidates.training_disposition.eq("added")].copy()
    extras["active"] = extras.class_from_bound.eq("active_side").astype(int)
    extras["split"] = "extra"
    held = external.assign(active=external.observed_active.astype(int), split="external")
    cols = ID + CONTEXT + ["split", "active"]
    part = pd.concat([base[cols], extras[cols], held[cols]] if include_external else
                     [base[cols], extras[cols]], ignore_index=True)
    if not part.molecule_id.is_unique:
        raise ValueError("A parent ID occurs in more than one partition")
    features, graphs = model.fingerprint_matrix(part.smiles), model.graphs(part.smiles)
    scores, fits = [], []
    for arm in ARMS:
        predictions, fit = fit_and_score(part, features, graphs, seed, arm, include_external)
        scores.append(predictions)
        fits.append(fit)
        print(seed, arm, len(extras), fit["epochs_run"], flush=True)
    pair_keys = ["molecule_id", "split", "active"]
    pd.testing.assert_frame_equal(scores[0][pair_keys], scores[1][pair_keys])
    candidates["split_seed"] = seed
    return pd.concat(scores, ignore_index=True), fits, candidates[["split_seed", "molecule_id", "activity_id",
                                                                   "exact_scaffold_split", "training_disposition"]]


def tabulate(scored):
    results = []
    for (seed, arm, split), group in scored.groupby(["split_seed", "arm", "split"], sort=False):
        groups = [("all", group)]
        if split == "external":
            groups.extend(group.groupby("document_id"))
        for scope, rows in groups:
            for name in SCORES:
                results.append({"split_seed": seed, "arm": arm, "split": split, "scope": scope,
                                "model": name, **metrics(rows, name)})
    return pd.DataFrame(results)


def deltas(table):
    keys = ["split_seed", "split", "scope", "model"]
    cols = ["AUROC", "AP", "balanced_accuracy", "sensitivity", "specificity"]
    keyed = table.set_index(keys + ["arm"])[cols]
    diff = keyed.xs(ARMS[1], level="arm") - keyed.xs(ARMS[0], level="arm")
    return diff.reset_index()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--partitions", choices=["original", "repeated"], default="original")
    args = parser.parse_args()
    t0 = time.perf_counter()
    utc = datetime.now(timezone.utc).isoformat()
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    bounds, exact, external = source_tables()
    original = args.partitions == "original"
    split_path = EXP / ("model_results/splits.csv" if original else "repeated_cv/splits.csv")
    splits = pd.read_csv(split_path)
    chosen = [(model.SEED, splits)] if original else splits.groupby("split_seed")
    tables, fit_rows, disposition_rows = [], [], []
    for seed, split in chosen:
        scored, fits, dispositions = score_partition(split, int(seed), bounds, exact, external, original)
        tables.append(scored)
        fit_rows.extend(fits)
        disposition_rows.append(dispositions)
    scored = pd.concat(tables, ignore_index=True)
    table = tabulate(scored)
    prefix = args.partitions
    comparison = deltas(table)
    outputs = {"predictions": scored, "fits": pd.DataFrame(fit_rows), "metrics": table, "deltas": comparison,
               "eligibility": pd.concat(disposition_rows, ignore_index=True)}
    for key, frame in outputs.items():
        frame.to_csv(OUT / f"{prefix}_{key}.csv", index=False)
    dependencies = [OUT / "protocol.json", Path(__file__), OUT / "curate.py", model.PROTOCOL_PATH,
                    split_path, model.CURATED, Path(classification.__file__), Path(model.__file__),
                    EXP / "week2_validation/source_review.csv", EXP / "week2_validation/predictions.csv",
                    EXP / "feedback/censored_measurements.csv", EXP / "data/measurement_audit.csv",
                    EXP / "screening/protocol.json", EXP / "screen.py", EXP / "chemistry.py"]
    files = [OUT / f"{prefix}_{key}.csv" for key in outputs]
    if original:
        files.extend(OUT / f"{arm}_{suffix}" for arm in ARMS for suffix in ["rf.joblib", "chemprop.pt"])
    manifest = {"started_utc": utc, "elapsed_seconds": time.perf_counter() - t0, "fixed_model_seed": model.SEED,
                "cpu_threads": torch.get_num_threads(), "partitions": len(disposition_rows),
                "fits": 2 * len(fit_rows), "restored_checkpoints_identical": 4 if original else 0,
                "versions": {k: version(k) for k in ["chemprop", "torch", "rdkit", "scikit-learn", "numpy", "pandas"]},
                "input_sha256": {p.relative_to(EXP).as_posix(): model.sha256(p) for p in dependencies},
                "output_sha256": {p.name: model.sha256(p) for p in files}}
    (OUT / f"{prefix}_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(comparison.query("split == 'test' and model != 'TrainPrevalence'").groupby("model")[
          ["AUROC", "AP", "balanced_accuracy"]].median().to_string())


if __name__ == "__main__":
    main()
