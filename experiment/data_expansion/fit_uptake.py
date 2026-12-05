"""Evaluate exact uptake expansion against frozen original and A-4 regression predictions."""

import argparse
import hashlib
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import torch
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, roc_auc_score

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
sys.path.insert(0, str(EXP))
from repeated_cv.primary import fit as baseline
import model

MODELS = baseline.MODELS
SEEDS = [model.SEED, *json.loads((EXP / "repeated_cv/protocol.json").read_text())["split_seeds"]]
STUDY = OUT / "fits"


def checksum(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def inputs(seed):
    base = baseline.destination(seed)
    files = [Path(__file__), OUT / "protocol.json", OUT / "uptake_audit.csv",
             model.PROTOCOL_PATH, Path(model.__file__), Path(baseline.__file__),
             base / "predictions.csv", base / "lead_predictions.csv", base / "decision.csv",
             baseline.LEADS, EXP / "repeated_cv/splits.csv", model.RESULTS / "splits.csv",
             EXP / "week2_validation/predictions.csv"]
    return {p.relative_to(EXP).as_posix(): checksum(p) for p in files}


def fit_one(seed):
    start = time.perf_counter()
    dest = STUDY / str(seed)
    dest.mkdir(parents=True, exist_ok=True)
    manifest_path = dest / "run.json"
    signature = inputs(seed)
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())
        if manifest["inputs"] == signature and all((dest / k).is_file() and checksum(dest / k) == v
                                                   for k, v in manifest["outputs"].items()):
            return
    frame, leads = baseline.partition(seed)
    tr, va = frame[frame.split.eq("train")], frame[frame.split.eq("validation")]
    extra = pd.read_csv(OUT / "uptake_audit.csv")
    extra = extra[extra.disposition.eq("eligible_before_split")
                  & ~extra.scaffold.isin(frame.loc[~frame.split.eq("train"), "scaffold"])].sort_values("smiles")
    train = pd.concat([tr[baseline.IDENTITY], extra[baseline.IDENTITY]], ignore_index=True)
    if not train.smiles.is_unique or not train.molecule_id.is_unique:
        raise ValueError("Duplicate enlarged training members")
    if set(train.scaffold) & set(frame.loc[~frame.split.eq("train"), "scaffold"]):
        raise ValueError("Held-out scaffold in training")
    cfg = model.PROTOCOL["random_forest"]
    rf = RandomForestRegressor(n_estimators=cfg["trees"], min_samples_leaf=cfg["min_samples_leaf"],
                               random_state=model.SEED, n_jobs=1)
    rf.fit(model.fingerprint_matrix(train.smiles), train.pIC50)
    net, bundle, history = model.fit_chemprop(train, va)
    validation = baseline.score(rf, net, bundle, va)
    selected = min(MODELS, key=lambda m: mean_absolute_error(validation.pIC50, validation[m]))
    evaluation = pd.concat([validation, baseline.score(rf, net, bundle, frame[frame.split.eq("test")])])
    base = baseline.destination(seed)
    frozen = pd.read_csv(base / "predictions.csv").drop(columns=["split_seed"])
    outcomes = evaluation.merge(frozen[baseline.IDENTITY + ["split", *MODELS]],
                                on=baseline.IDENTITY + ["split"], validate="one_to_one", suffixes=("_expanded", "_baseline"))
    if len(outcomes) != 92:
        raise ValueError("Unequal paired evaluation")
    outcomes.to_csv(dest / "predictions.csv", index=False)
    decisions = pd.read_csv(base / "decision.csv").iloc[0]
    lead_scores = baseline.score(rf, net, bundle, leads)
    lead_scores["selected_model"] = selected
    lead_scores["selected_pIC50"] = lead_scores[selected]
    lead_scores.to_csv(dest / "leads.csv", index=False)
    history.to_csv(dest / "history.csv", index=False)
    extra[["molecule_id", "source", "smiles", "scaffold", "pIC50"]].to_csv(dest / "additions.csv", index=False)
    artifacts = ["leads.csv", "predictions.csv", "history.csv", "additions.csv"]
    if seed == model.SEED:
        ext = pd.read_csv(EXP / "week2_validation/predictions.csv")
        if set(train.scaffold) & set(ext.scaffold):
            raise ValueError("External patent scaffold in training")
        ext = baseline.score(rf, net, bundle, ext)
        ext[["molecule_id", "observed_active", "rf_pic50", "chemprop_pic50", *MODELS]].to_csv(
            dest / "external.csv", index=False)
        joblib.dump(rf, dest / "random_forest.joblib", compress=3)
        torch.save(bundle, dest / "chemprop.pt")
        artifacts += ["external.csv", "random_forest.joblib", "chemprop.pt"]
    manifest = {"inputs": signature, "outputs": {name: checksum(dest / name) for name in artifacts},
                "seed": seed, "model_seed": model.SEED, "train_n": len(train), "scaffolds": train.scaffold.nunique(),
                "baseline_selection": decisions.selected_model, "expanded_selection": selected,
                "chemprop_best_epoch": bundle["epoch"], "versions": baseline.versions(),
                "seconds": round(time.perf_counter()-start, 3)}
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"{seed}: {len(train)} molecules, {len(history)} epochs", flush=True)


def summarize():
    records, leads, external = [], [], []
    for seed in SEEDS:
        dest = STUDY / str(seed)
        info = json.loads((dest / "run.json").read_text())
        if info["inputs"] != inputs(seed) or any(checksum(dest / k) != v for k, v in info["outputs"].items()):
            raise ValueError(f"Inputs or outputs have changed for {seed}")
        df = pd.read_csv(dest / "predictions.csv")
        for split, part in df.groupby("split"):
            for name in [*MODELS, "ValidationSelected"]:
                row = {"split_seed": seed, "split": split, "model": name, "train_expanded": info["train_n"]}
                for arm in ["baseline", "expanded"]:
                    selected = info[arm + "_selection"] if name == "ValidationSelected" else name
                    scores = part[selected + "_" + arm]
                    row["MAE_" + arm] = mean_absolute_error(part.pIC50, scores)
                    row["AUROC_" + arm] = roc_auc_score(part.pIC50.ge(6.5), scores)
                for metric in ("MAE", "AUROC"):
                    row[metric + "_delta"] = row[metric + "_expanded"] - row[metric + "_baseline"]
                records.append(row)
        for arm, folder, name in [("baseline", baseline.destination(seed), "lead_predictions.csv"),
                                   ("expanded", dest, "leads.csv")]:
            result = pd.read_csv(folder / name)
            result["rank_within_three"] = result.selected_pIC50.rank(ascending=False, method="min")
            result["split_seed"], result["arm"] = seed, arm
            leads.append(result)
        if seed == model.SEED:
            ext = pd.read_csv(dest / "external.csv")
            for label, mdl in zip(["rf_pic50", "chemprop_pic50"], MODELS, strict=True):
                for arm, col in [("baseline", label), ("expanded", mdl)]:
                    truth, pred = ext.observed_active, ext[col].ge(6.5)
                    external.append({"arm": arm, "model": mdl, "AUROC": roc_auc_score(truth, ext[col]),
                                     "TP": sum(truth & pred), "FN": sum(truth & ~pred),
                                     "TN": sum(~truth & ~pred), "FP": sum(~truth & pred)})
    metrics = pd.DataFrame(records)
    metrics.to_csv(OUT / "uptake_metrics.csv", index=False)
    pd.concat(leads, ignore_index=True).to_csv(OUT / "uptake_leads.csv", index=False)
    pd.DataFrame(external).to_csv(OUT / "uptake_external.csv", index=False)
    repeated = metrics[(metrics.split_seed != model.SEED) & metrics.split.eq("test")]
    summary = []
    for mdl, group in repeated.groupby("model"):
        summary.append({"model": mdl, "baseline_median_test_MAE": group.MAE_baseline.median(),
                        "expanded_median_test_MAE": group.MAE_expanded.median(),
                        "median_paired_MAE_delta": group.MAE_delta.median(),
                        "lower_MAE_n": int(group.MAE_delta.lt(0).sum()),
                        "median_paired_AUROC_delta": group.AUROC_delta.median(),
                        "higher_AUROC_n": int(group.AUROC_delta.gt(0).sum()), "n": len(group)})
    pd.DataFrame(summary).to_csv(OUT / "uptake_repeated_summary.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-only", action="store_true")
    parser.add_argument("--workers", default=2, type=int)
    args = parser.parse_args()
    if not args.verify_only:
        with ProcessPoolExecutor(max_workers=args.workers) as executor:
            list(executor.map(fit_one, SEEDS))
    summarize()
