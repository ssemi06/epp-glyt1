"""Repeat the archived ChemBERTa-2 tokenizer comparison on the A-4 scaffold partitions."""

import argparse
import hashlib
import json
import os
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from pathlib import Path
from unittest.mock import patch

# Avoid nested worker threads when independent fine-tunes run concurrently.
os.environ["TOKENIZERS_PARALLELISM"] = "false"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import roc_auc_score


HERE = Path(__file__).resolve().parent
A4 = HERE.parent
EXP = A4.parent
B2 = EXP / "model_comparison/b2"
LEADS = EXP / "full_library/selection/representatives_all_models.csv"
sys.path.insert(0, str(B2))
import chemberta as b2

VARIANTS = ("official", "atom_aware")
DATA_COLUMNS = ["molecule_id", "smiles", "scaffold", "pIC50", "split"]


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_json(path):
    return json.loads(path.read_bytes())


def prepare_runtime():
    torch.set_num_threads(b2.PLAN["cpu_threads"])
    torch.use_deterministic_algorithms(True)
    for asset in b2.PLAN["source_files_sha256"]:
        if asset != "pytorch_model.bin":
            b2.check_file(B2 / "tokenizer" / asset)
    source = digest(B2 / "chemberta.py")
    for variant in VARIANTS:
        folder = B2 if variant == "official" else B2 / variant
        manifest = read_json(folder / "manifest.json")
        if manifest["implementation_sha256"] != source or manifest["protocol_sha256"] != digest(B2 / "protocol.json"):
            raise ValueError("Original model training implementation or protocol has changed")


def reference_replay(output):
    prepare_runtime()
    archive = EXP / "model_results/splits.csv"
    if digest(archive) != b2.PLAN["splits_sha256"]:
        raise ValueError("Archived B-2 reference split checksum differs")
    reference = pd.read_csv(archive).query("split in ['validation', 'test']")
    checks = {}
    with tempfile.TemporaryDirectory() as temporary:
        tmp = Path(temporary)
        input_file = tmp / "input.csv"
        reference[["molecule_id", "smiles"]].to_csv(input_file, index=False)
        for variant in VARIANTS:
            folder = B2 if variant == "official" else B2 / variant
            b2.predict(input_file, tmp / "scores.csv", variant)
            predictions = pd.read_csv(tmp / "scores.csv")
            original = pd.read_csv(folder / "predictions.csv")
            pd.testing.assert_series_equal(predictions.molecule_id, original.molecule_id)
            error = float(np.max(np.abs(original.predicted_pIC50 - predictions.predicted_pIC50)))
            if error > 1e-5:
                raise ValueError(f"{variant} original checkpoint replay differed by {error}")
            checks[variant] = {"heldout_rows": len(reference), "max_abs_prediction_difference": error,
                               "checkpoint_sha256": digest(folder / "model.pt")}
    record = {"training_function": "experiment/model_comparison/b2/chemberta.py:fit",
              "implementation_sha256": digest(B2 / "chemberta.py"),
              "original_protocol_sha256": digest(B2 / "protocol.json"), "archive_split_sha256": digest(archive),
              "original_repeated_training_sha256": digest(B2 / "training_replay.json"), "variants": checks}
    b2.save_json(output / "reference_replay.json", record)


def inputs(seed):
    frame = pd.read_csv(A4 / "splits.csv", keep_default_na=False)
    subset = frame.loc[frame.split_seed.eq(seed), DATA_COLUMNS].sort_values("smiles").reset_index(drop=True)
    source = pd.read_csv(EXP / "model_results/splits.csv", keep_default_na=False).sort_values("smiles")
    pd.testing.assert_frame_equal(subset.drop(columns="split"), source[DATA_COLUMNS[:-1]].reset_index(drop=True))
    if subset.groupby("scaffold").split.nunique().max() != 1:
        raise ValueError(f"Scaffolds cross partitions on split {seed}")
    return subset


def check_run(folder, seed, variant):
    record = read_json(folder / "run.json")
    expected = {"split_seed": seed, "variant": variant, "a4_protocol_sha256": digest(A4 / "protocol.json"),
                "all_splits_sha256": digest(A4 / "splits.csv"), "b2_protocol_sha256": digest(B2 / "protocol.json"),
                "b2_implementation_sha256": digest(B2 / "chemberta.py"), "leads_sha256": digest(LEADS)}
    if any(record.get(key) != value for key, value in expected.items()):
        raise ValueError(f"Frozen sources differ at {folder}")
    for name, expected_sha in record["outputs_sha256"].items():
        if digest(folder / name) != expected_sha:
            raise ValueError(f"Archived result differs at {folder / name}")
    return record


def fit_one(job):
    seed, variant, output = job
    target = output / "runs" / str(seed) / variant
    if target.is_dir():
        check_run(target, seed, variant)
        return
    prepare_runtime()
    subset = inputs(seed)
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as temporary:
        work = Path(temporary)
        staging = work / "ready"
        staging.mkdir()
        split_file = work / "split.csv"
        subset.to_csv(split_file, index=False)
        plan = {**b2.PLAN, "splits_sha256": digest(split_file), "a4_split_seed": seed,
                "a4_protocol_sha256": digest(A4 / "protocol.json")}
        b2.save_json(work / "protocol.json", plan)
        # Only split input and output location vary. Training uses the complete, archived B-2 fit function.
        with patch.multiple(b2, HERE=work, SPLITS=split_file, PLAN=plan):
            torch.manual_seed(plan["seed"])
            b2.fit(variant)
            fitted = work if variant == "official" else work / variant
            held = pd.read_csv(fitted / "predictions.csv")
            b2.predict(fitted / "predictions.csv", work / "replayed.csv", variant)
            replay = pd.read_csv(work / "replayed.csv")
            pd.testing.assert_series_equal(held.molecule_id, replay.molecule_id)
            difference = float(np.max(np.abs(replay.predicted_pIC50 - held.predicted_pIC50)))
            if difference > 1e-5:
                raise ValueError(f"{variant} {seed}: checkpoint replay differed by {difference}")
            b2.predict(LEADS, work / "lead_detail.csv", variant)
            leads = pd.read_csv(work / "lead_detail.csv")
            leads[["molecule_id", "smiles", "predicted_pIC50"]].to_csv(staging / "leads.csv", index=False)
            fit_manifest = read_json(fitted / "manifest.json")
            for name, expected in fit_manifest["outputs_sha256"].items():
                if digest(fitted / name) != expected:
                    raise ValueError(f"Incomplete new fit {seed} / {variant} / {name}")
                (fitted / name).replace(staging / name)
            (fitted / "manifest.json").replace(staging / "fit.json")
        (work / "protocol.json").replace(staging / "protocol.json")
        record = {"split_seed": seed, "variant": variant, "fixed_optimization_seed": plan["seed"],
                  "a4_protocol_sha256": digest(A4 / "protocol.json"), "all_splits_sha256": digest(A4 / "splits.csv"),
                  "b2_protocol_sha256": digest(B2 / "protocol.json"), "b2_implementation_sha256": digest(B2 / "chemberta.py"),
                  "leads_sha256": digest(LEADS), "checkpoint_replay_rows": len(held),
                  "max_abs_checkpoint_replay_difference": difference,
                  "outputs_sha256": {path.name: digest(path) for path in sorted(staging.iterdir())}}
        b2.save_json(staging / "run.json", record)
        try:
            staging.rename(target)
        except OSError:
            if not target.is_dir():
                raise
            other = check_run(target, seed, variant)
            if other["outputs_sha256"]["model.pt"] != record["outputs_sha256"]["model.pt"]:
                raise ValueError(f"Concurrent refits disagreed for split {seed}, {variant}") from None
    print(f"Completed {seed} {variant}", flush=True)


def summarize(output, seeds):
    predictions, history, lead_rows, token_rows = [], [], [], []
    fit_windows = []
    elapsed = []
    max_replay = 0.
    for seed in seeds:
        split = inputs(seed).set_index("molecule_id")
        for variant in VARIANTS:
            folder = output / "runs" / str(seed) / variant
            run = check_run(folder, seed, variant)
            max_replay = max(max_replay, run["max_abs_checkpoint_replay_difference"])
            held = pd.read_csv(folder / "predictions.csv", keep_default_na=False)
            check = split.loc[split.split.ne("train")].sort_index()
            pd.testing.assert_frame_equal(held.set_index("molecule_id")[check.columns].sort_index(), check)
            predictions.append(held.assign(split_seed=seed, variant=variant))
            lead_rows.append(pd.read_csv(folder / "leads.csv").assign(split_seed=seed, variant=variant))
            fit = read_json(folder / "fit.json")
            fit_windows.append((datetime.fromisoformat(fit["utc_start"]), datetime.fromisoformat(fit["utc_finish"])))
            elapsed.append(fit["elapsed_seconds"])
            history.append(pd.read_csv(folder / "training.csv").assign(split_seed=seed, variant=variant,
                                                                      selected_epoch=fit["selected_epoch"]))
            audit = pd.read_csv(folder / "token_audit.csv")
            train_keys = set(audit.loc[audit.split.eq("train"), "token_ids_sha256"])
            for name, part in audit.loc[audit.split.ne("train")].groupby("split"):
                token_rows.append({"split_seed": seed, "variant": variant, "split": name, "n": len(part),
                                   "uncovered_rows": int(part.uncovered_chars.gt(0).sum()),
                                   "token_sequences_seen_in_train_rows": int(part.token_ids_sha256.isin(train_keys).sum())})
    predicted = pd.concat(predictions, ignore_index=True)
    threshold = read_json(EXP / "screening/protocol.json")["min_predicted_pIC50"]
    paired = []
    for (seed, name), group in predicted.groupby(["split_seed", "split"]):
        row = {"split_seed": seed, "split": name, "n": int(group.molecule_id.nunique())}
        wide = group.pivot(index="molecule_id", columns="variant", values="predicted_pIC50")
        measured = group.drop_duplicates("molecule_id").set_index("molecule_id").loc[wide.index, "pIC50"]
        active = measured.ge(threshold)
        for variant in VARIANTS:
            error = wide[variant] - measured
            row[variant + "_MAE"] = float(error.abs().mean())
            row[variant + "_RMSE"] = float(np.sqrt(error.pow(2).mean()))
            row[variant + "_AUROC"] = float(roc_auc_score(active, wide[variant])) if active.nunique() == 2 else np.nan
        row["delta_MAE"] = row["atom_aware_MAE"] - row["official_MAE"]
        paired.append(row)
    paired = pd.DataFrame(paired)
    summary = {"seeds": seeds, "fits": len(seeds) * len(VARIANTS), "paired_delta_definition": "atom-aware minus official MAE",
               "units": "pIC50", "fixed_training_seed": b2.PLAN["seed"], "max_abs_checkpoint_replay_difference": max_replay,
               "split_results": {}, "a4_protocol_sha256": digest(A4 / "protocol.json"),
               "all_splits_sha256": digest(A4 / "splits.csv"), "runner_sha256": digest(Path(__file__))}
    starts, ends = zip(*fit_windows)
    summary["fit_window_wall_seconds"] = (max(ends) - min(starts)).total_seconds()
    summary["sum_individual_fit_elapsed_seconds"] = sum(elapsed)
    summary["peak_concurrent_fits"] = max(sum(start <= t < end for start, end in fit_windows) for t in starts)
    original = {variant: pd.read_csv((B2 if variant == "official" else B2 / variant) / "metrics.csv")
                .set_index("split").MAE for variant in VARIANTS}
    summary["historical_delta_MAE"] = (original["atom_aware"] - original["official"]).to_dict()
    for name, group in paired.groupby("split"):
        d = group.delta_MAE
        summary["split_results"][name] = {"n_splits": len(d), "mean_delta_MAE": float(d.mean()),
            "mean_official_MAE": float(group.official_MAE.mean()), "mean_atom_aware_MAE": float(group.atom_aware_MAE.mean()),
            "median_delta_MAE": float(d.median()), "min_delta_MAE": float(d.min()), "max_delta_MAE": float(d.max()),
            "atom_aware_lower_MAE": int(d.lt(0).sum()), "official_lower_MAE": int(d.gt(0).sum()),
            "equal_MAE": int(d.eq(0).sum())}
    with tempfile.TemporaryDirectory(dir=output) as temporary:
        tmp = Path(temporary)
        predicted[["split_seed", "variant", *DATA_COLUMNS, "predicted_pIC50"]].to_csv(tmp / "predictions.csv", index=False)
        paired.to_csv(tmp / "paired_metrics.csv", index=False)
        pd.concat(lead_rows, ignore_index=True).to_csv(tmp / "lead_predictions.csv", index=False)
        pd.concat(history, ignore_index=True).to_csv(tmp / "training_history.csv", index=False)
        pd.DataFrame(token_rows).to_csv(tmp / "token_overlap.csv", index=False)
        summary["outputs_sha256"] = {f.name: digest(f) for f in sorted(tmp.iterdir())}
        b2.save_json(tmp / "summary.json", summary)
        for f in sorted(tmp.iterdir(), key=lambda path: path.name == "summary.json"):
            f.replace(output / f.name)
    print(json.dumps(summary["split_results"], indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["train", "summarize", "reference"])
    parser.add_argument("--workers", type=int, choices=[1, 2], default=2)
    parser.add_argument("--seeds", type=int, nargs="+", help="Train only these prespecified split seeds")
    parser.add_argument("--output-dir", type=Path, default=HERE)
    args = parser.parse_args()
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if args.action == "reference":
        reference_replay(out)
    else:
        seeds = read_json(A4 / "protocol.json")["split_seeds"]
        if args.action == "train":
            requested = seeds if args.seeds is None else args.seeds
            if len(set(requested)) != len(requested) or not set(requested).issubset(seeds):
                parser.error("--seeds requires distinct seeds from the frozen A-4 protocol.")
            jobs = [(s, v, out) for s in requested for v in VARIANTS]
            if args.workers == 1:
                for job in jobs:
                    fit_one(job)
            else:
                with ProcessPoolExecutor(max_workers=args.workers) as pool:
                    list(pool.map(fit_one, jobs))
        if args.action == "summarize" or args.seeds is None:
            summarize(out, seeds)
