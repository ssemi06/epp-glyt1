"""Refit the original GlyT1 RF and Chemprop models on the A-4 scaffold partitions."""

import argparse
import json
import platform
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import torch
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
EXP = STUDY.parent
sys.path.insert(0, str(EXP))
import model

IDENTITY = ["molecule_id", "smiles", "scaffold", "pIC50"]
LEADS = EXP / "full_library/selection/representatives_all_models.csv"
MODELS = ["RandomForest", "Chemprop"]
SCORES = ["TrainMedian", *MODELS]


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def sources():
    files = [Path(__file__), Path(model.__file__), STUDY / "protocol.json", STUDY / "splits.csv",
             model.CURATED, model.PROTOCOL_PATH, LEADS, model.RESULTS / "splits.csv",
             model.RESULTS / "predictions.csv", model.RESULTS / "selection.json"]
    return {p.relative_to(EXP).as_posix(): model.sha256(p) for p in files}


def versions():
    return {p: version(p) for p in ["chemprop", "torch", "rdkit", "scikit-learn", "pandas", "numpy", "joblib"]}


def partition(seed):
    original = seed == model.SEED
    curated = pd.read_csv(model.CURATED, keep_default_na=False)[IDENTITY].sort_values("smiles").reset_index(drop=True)
    if original:
        frame = pd.read_csv(model.RESULTS / "splits.csv", keep_default_na=False)
    else:
        shared = pd.read_csv(STUDY / "splits.csv", keep_default_na=False)
        frame = shared.loc[shared.split_seed.eq(seed), IDENTITY + ["split"]]
    frame = frame.sort_values("smiles").reset_index(drop=True)
    pd.testing.assert_frame_equal(curated, frame[IDENTITY], check_exact=True)
    if original and not np.array_equal(model.split_by_scaffold(curated), frame.split):
        raise ValueError("Original assignment differs from the original splitter")
    if (frame.molecule_id.duplicated().any() or frame.smiles.duplicated().any()
            or frame.groupby("scaffold").split.nunique().max() != 1
            or frame.split.value_counts().to_dict() != {"train": 213, "validation": 46, "test": 46}):
        raise ValueError(f"Invalid scaffold partition for seed {seed}")
    leads = pd.read_csv(LEADS, usecols=["molecule_id", "smiles"])
    if (len(leads) != 3 or not leads.molecule_id.is_unique or set(leads.molecule_id) & set(frame.molecule_id)
            or set(leads.smiles) & set(frame.smiles)):
        raise ValueError("Expected the three original unseen candidate structures")
    return frame, leads


def score(rf, net, bundle, rows):
    out = rows.copy()
    out["RandomForest"] = rf.predict(model.fingerprint_matrix(rows.smiles))
    out["Chemprop"] = model.graph_predict(net, model.graphs(rows.smiles), bundle["mean"], bundle["scale"])
    if not np.isfinite(out[MODELS]).all().all():
        raise ValueError("Nonfinite prediction")
    return out


def check_reference(predictions, leads, decision):
    saved = pd.read_csv(model.RESULTS / "predictions.csv", keep_default_na=False)
    pd.testing.assert_frame_equal(predictions[IDENTITY + ["split"]], saved[IDENTITY + ["split"]])
    delta = (predictions[SCORES] - saved[SCORES]).abs().max().to_dict()
    original_leads = pd.read_csv(LEADS).set_index("molecule_id").loc[leads.molecule_id]
    lead_delta = {
        name: float(np.max(np.abs(leads[name].to_numpy() - original_leads[old].to_numpy())))
        for name, old in [("RandomForest", "predicted_pIC50"), ("Chemprop", "chemprop_pIC50")]
    }
    archived = json.loads((model.RESULTS / "selection.json").read_text(encoding="utf-8"))
    if (max(delta.values()) > 1e-5 or max(lead_delta.values()) > 1e-5
            or decision["selected_model"] != archived["selected_model"]
            or decision["chemprop_best_epoch"] != archived["chemprop_best_epoch"]):
        raise ValueError(f"Original partition refit differs from archived results: {delta}, {lead_delta}")
    return {"heldout_n": len(saved), "max_abs_difference_pIC50": delta,
            "three_lead_max_abs_difference_pIC50": lead_delta, "absolute_tolerance_pIC50": 1e-5,
            "selected_model": decision["selected_model"], "chemprop_best_epoch": decision["chemprop_best_epoch"]}


def destination(seed):
    return HERE / ("reference" if seed == model.SEED else f"seed_{seed}")


def verify_seed(seed, inputs):
    directory = destination(seed)
    manifest = json.loads((directory / "manifest.json").read_text(encoding="utf-8"))
    if (manifest["sources_sha256"] != inputs or manifest["split_seed"] != seed
            or manifest["initialization_seed"] != model.SEED or manifest["versions"] != versions()):
        raise ValueError(f"Inputs, settings or environment changed for {directory.name}")
    for name, expected in manifest["outputs_sha256"].items():
        if model.sha256(directory / name) != expected:
            raise ValueError(f"Checksum mismatch: {directory.name}/{name}")
    return manifest


def fit_seed(seed, inputs):
    directory = destination(seed)
    try:
        return verify_seed(seed, inputs)
    except (FileNotFoundError, KeyError, ValueError):
        pass
    started, clock = utc_now(), time.perf_counter()
    frame, leads = partition(seed)
    train = frame.loc[frame.split.eq("train")]
    val = frame.loc[frame.split.eq("validation")]
    cfg = model.PROTOCOL["random_forest"]
    rf = RandomForestRegressor(n_estimators=cfg["trees"], min_samples_leaf=cfg["min_samples_leaf"],
                               random_state=model.SEED, n_jobs=1)
    rf.fit(model.fingerprint_matrix(train.smiles), train.pIC50)
    net, bundle, history = model.fit_chemprop(train, val)
    validation = score(rf, net, bundle, val)
    losses = {m: mean_absolute_error(validation.pIC50, validation[m]) for m in MODELS}
    selected = min(MODELS, key=losses.get)
    decision = {"split_seed": seed, "selected_model": selected, "RF_validation_MAE": losses["RandomForest"],
                "Chemprop_validation_MAE": losses["Chemprop"], "chemprop_best_epoch": bundle["epoch"]}
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        staging = Path(tmp)
        pd.DataFrame([decision]).to_csv(staging / "decision.csv", index=False)
        # The original selection is fixed using only the validation measurements.
        test = score(rf, net, bundle, frame.loc[frame.split.eq("test")])
        predictions = pd.concat([validation, test], ignore_index=True)
        predictions.insert(0, "split_seed", seed)
        predictions["TrainMedian"] = float(train.pIC50.median())
        predictions = predictions[["split_seed", *IDENTITY, "split", *SCORES]]
        lead_scores = score(rf, net, bundle, leads)
        lead_scores.insert(0, "split_seed", seed)
        lead_scores["selected_model"] = selected
        lead_scores["selected_pIC50"] = lead_scores[selected]
        predictions.to_csv(staging / "predictions.csv", index=False)
        lead_scores.to_csv(staging / "lead_predictions.csv", index=False)
        history.to_csv(staging / "chemprop_training.csv", index=False)
        joblib.dump(rf, staging / "random_forest.joblib", compress=3)
        torch.save(bundle, staging / "chemprop.pt")
        # Reference results remain separate from the ten repeated-split outcomes.
        if seed == model.SEED:
            result = check_reference(predictions, lead_scores, decision)
            (staging / "reference_replay.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        output_hashes = {p.name: model.sha256(p) for p in sorted(staging.iterdir())}
        manifest = {"split_seed": seed, "initialization_seed": model.SEED, "sources_sha256": inputs,
                    "outputs_sha256": output_hashes, "started_utc": started, "finished_utc": utc_now(),
                    "elapsed_seconds": time.perf_counter() - clock, "versions": versions(),
                    "python": platform.python_version(), "torch_threads": torch.get_num_threads(),
                    "rf_jobs": rf.n_jobs, "chemprop_epochs_run": len(history), "decision": decision}
        (staging / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        directory.mkdir(exist_ok=True)
        for name in [*output_hashes, "manifest.json"]:
            (staging / name).replace(directory / name)
    print(f"{directory.name}: {selected}; {len(history)} epochs; {manifest['elapsed_seconds']:.1f} s", flush=True)
    return manifest


def per_seed_task(args):
    return fit_seed(*args)


def aggregate(seeds, inputs, verify_only):
    manifests = [verify_seed(seed, inputs) for seed in [model.SEED, *seeds]]
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        staging = Path(tmp)
        for source, name in [("predictions.csv", "predictions.csv"), ("lead_predictions.csv", "lead_predictions.csv"),
                             ("decision.csv", "decisions.csv")]:
            # Preserve the decimal representation emitted by the fitting process.
            rows = [pd.read_csv(destination(seed) / source, dtype=str, keep_default_na=False) for seed in seeds]
            pd.concat(rows, ignore_index=True).to_csv(staging / name, index=False)
        (staging / "reference_replay.json").write_bytes((destination(model.SEED) / "reference_replay.json").read_bytes())
        report = {"split_seeds": seeds, "reference_seed": model.SEED,
                  "per_fit_manifest_sha256": {destination(m["split_seed"]).name:
                                              model.sha256(destination(m["split_seed"]) / "manifest.json")
                                              for m in manifests},
                  "aggregate_sha256": {p.name: model.sha256(p) for p in sorted(staging.iterdir())}}
        (staging / "manifest.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        for name in [*report["aggregate_sha256"], "manifest.json"]:
            if verify_only:
                if model.sha256(staging / name) != model.sha256(HERE / name):
                    raise ValueError(f"Aggregate differs from per-seed outputs: {name}")
            else:
                (staging / name).replace(HERE / name)
    print(f"Verified original reference and {len(seeds)} split-specific refits per model.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=[1, 2], default=2)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    plan = json.loads((STUDY / "protocol.json").read_text(encoding="utf-8"))
    seeds = plan["split_seeds"]
    if (len(seeds) != len(set(seeds)) or model.SEED in seeds or plan["training_seed"] != model.SEED):
        raise ValueError("Split or training seeds disagree with the analysis design")
    inputs = sources()
    for name, expected in plan["sources_sha256"].items():
        if name in inputs and inputs[name] != expected:
            raise ValueError(f"Pre-registered source changed: {name}")
    if not args.verify_only:
        jobs = [(seed, inputs) for seed in [model.SEED, *seeds]]
        if args.workers == 1:
            for job in jobs:
                per_seed_task(job)
        else:
            with ProcessPoolExecutor(max_workers=args.workers) as pool:
                list(pool.map(per_seed_task, jobs, chunksize=1))
    aggregate(seeds, inputs, args.verify_only)
