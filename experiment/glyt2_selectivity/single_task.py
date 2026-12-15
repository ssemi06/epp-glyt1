"""Fit the frozen single-target GlyT2 regressors and replay predictions on qualified structures."""
import argparse
import itertools
import json
from pathlib import Path
import sys
import time

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, root_mean_squared_error
import torch

OUT = Path(__file__).resolve().parent
EXPERIMENT = OUT.parent
sys.path.insert(0, str(EXPERIMENT))
import model
from feedback.document_cv import parent_key
from screen import MORGAN

CURATED = OUT / "curated.csv"
QUALIFIED = EXPERIMENT / "full_library/selection/qualified.csv.gz"
PAIRS = EXPERIMENT / "followup/glyt2_pairs.csv"
RF = OUT / "single_forest.joblib"
NETWORK = OUT / "single_chemprop.pt"
SPLITS = OUT / "single_splits.csv"
SUMMARY = OUT / "single_summary.json"
HERE_RUNTIME = OUT / "single_runtime.json"
FIELDS = ["molecule_id", "smiles", "scaffold", "document_id", "assay_id", "pIC50"]
METHODS = ("TrainMedian", "RandomForest", "Chemprop")


def scaffold_split(frame):
    frame = frame[FIELDS].sort_values("smiles").reset_index(drop=True).copy()
    if frame.isna().any().any() or frame.smiles.duplicated().any() or frame.molecule_id.duplicated().any():
        raise ValueError("Incomplete or duplicate curated structures in GlyT2 inputs")
    if not np.isfinite(frame.pIC50).all():
        raise ValueError("Nonfinite GlyT2 labels")
    frame["parent"] = frame.smiles.map(parent_key)
    frame["split"] = model.split_by_scaffold(frame)
    for a, b in itertools.combinations(model.SPLITS, 2):
        left, right = frame[frame.split.eq(a)], frame[frame.split.eq(b)]
        for field in ["molecule_id", "smiles", "parent", "scaffold"]:
            if set(left[field]) & set(right[field]):
                raise ValueError(f"Overlapping {field} in {a} and {b}")
    counts = frame.groupby("split").scaffold.agg(["size", "nunique"])
    for name in model.SPLITS:
        if (name not in counts.index or counts.loc[name, "size"] < model.PROTOCOL["minimum_rows"][name]
                or counts.loc[name, "nunique"] < model.PROTOCOL["minimum_scaffolds_per_split"]):
            raise ValueError(f"GlyT2 cannot support original scaffold split size requirements: {counts}")
    return frame


def fit_models(train, validation):
    cfg = model.PROTOCOL["random_forest"]
    forest = RandomForestRegressor(n_estimators=cfg["trees"], min_samples_leaf=cfg["min_samples_leaf"],
                                   random_state=model.SEED, n_jobs=1)
    forest.fit(model.fingerprint_matrix(train.smiles), train.pIC50)
    net, checkpoint, history = model.fit_chemprop(train, validation)
    return forest, net, checkpoint, history


def evaluate(forest, net, checkpoint, train, held):
    scores = held.copy()
    scores["TrainMedian"] = train.pIC50.median()
    scores["RandomForest"] = forest.predict(model.fingerprint_matrix(held.smiles))
    scores["Chemprop"] = model.graph_predict(net, model.graphs(held.smiles),
                                            checkpoint["mean"], checkpoint["scale"])
    return scores


def error_metrics(frame, key, name):
    return [{key: name, "model": method, "n": len(frame),
             "MAE": mean_absolute_error(frame.pIC50, frame[method]),
             "RMSE": root_mean_squared_error(frame.pIC50, frame[method])} for method in METHODS]


def neighbors(smiles, training_ids, fingerprints):
    nearest_ids, similarities = [], []
    for text in smiles:
        scores = DataStructs.BulkTanimotoSimilarity(MORGAN.GetFingerprint(Chem.MolFromSmiles(text)), fingerprints)
        index = int(np.argmax(scores))
        nearest_ids.append(training_ids[index])
        similarities.append(scores[index])
    return nearest_ids, similarities


def neighbor_reference(train):
    rows = train.assign(number=train.molecule_id.str.removeprefix("CHEMBL").astype(int)).sort_values("number")
    return rows.molecule_id.tolist(), [MORGAN.GetFingerprint(Chem.MolFromSmiles(s)) for s in rows.smiles]


def train():
    frame = scaffold_split(pd.read_csv(CURATED))
    frame.to_csv(SPLITS, index=False)
    fitting = frame[frame.split.eq("train")]
    val = frame[frame.split.eq("validation")]
    forest, net, checkpoint, history = fit_models(fitting, val)
    history.to_csv(OUT / "single_training.csv", index=False)
    validation = evaluate(forest, net, checkpoint, fitting, val)
    validation_mae = {m: float(mean_absolute_error(validation.pIC50, validation[m])) for m in METHODS[1:]}
    selected = min(validation_mae, key=validation_mae.get)
    joblib.dump(forest, RF, compress=3)
    torch.save(checkpoint, NETWORK)
    test = evaluate(forest, net, checkpoint, fitting, frame[frame.split.eq("test")])
    predictions = pd.concat([validation, test], ignore_index=True)
    predictions["nearest_glyt2_train_id"], predictions["nearest_glyt2_train_tanimoto"] = neighbors(
        predictions.smiles, *neighbor_reference(fitting))
    predictions.to_csv(OUT / "single_predictions.csv", index=False)
    metrics = pd.DataFrame(error_metrics(validation, "split", "validation") + error_metrics(test, "split", "test"))
    metrics.to_csv(OUT / "single_metrics.csv", index=False)
    context = {}
    for name, rows in frame.groupby("split"):
        context[name] = {"molecules": len(rows), "scaffolds": rows.scaffold.nunique(),
                         "documents": rows.document_id.nunique(), "assays": rows.assay_id.nunique(),
                         "documents_also_in_train": len(set(rows.document_id) & set(fitting.document_id)),
                         "scaffolds_also_in_train": len(set(rows.scaffold) & set(fitting.scaffold))}
    inputs = [model.PROTOCOL_PATH, CURATED, SPLITS, RF, NETWORK]
    summary = {
        "selected_model": selected, "validation_MAE": validation_mae, "split_counts": context,
        "rule": "Frozen original GlyT1 scaffold allocation and RF/Chemprop settings. Select by lower validation MAE before test; exact tie favors RF. No refitting.",
        "test_comparator": "Median pIC50 of the GlyT2 training structures. All labels are source-curated exact IC50 in human GlyT2 uptake assays.",
        "train_pIC50_min": fitting.pIC50.min(), "train_pIC50_max": fitting.pIC50.max(),
        "train_pIC50_median": fitting.pIC50.median(), "seed": model.SEED,
        "chemprop_best_epoch": checkpoint["epoch"], "chemprop_epochs_run": len(history),
        "device": "CPU", "torch_threads": torch.get_num_threads(),
        "sha256": {p.name: model.sha256(p) for p in inputs},
    }
    SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(metrics.to_string(index=False), flush=True)


def score_population(rows, forest, net, checkpoint, selected, reference):
    names = {"RandomForest": "glyt2_rf_pIC50", "Chemprop": "glyt2_chemprop_pIC50"}
    chunks = []
    for start in range(0, len(rows), 256):
        part = rows.iloc[start:start + 256].copy()
        part["glyt2_rf_pIC50"] = forest.predict(model.fingerprint_matrix(part.smiles))
        part["glyt2_chemprop_pIC50"] = model.graph_predict(
            net, model.graphs(part.smiles), checkpoint["mean"], checkpoint["scale"])
        part["glyt2_selected_pIC50"] = part[names[selected]]
        part["nearest_glyt2_train_id"], part["nearest_glyt2_train_tanimoto"] = neighbors(part.smiles, *reference)
        chunks.append(part)
    scored = pd.concat(chunks, ignore_index=True)
    if not np.isfinite(scored[[*names.values(), "nearest_glyt2_train_tanimoto"]]).all().all():
        raise ValueError("Nonfinite candidate predictions or similarities")
    return scored


def record_elapsed(stages):
    """Wall-clock seconds for the stages just run. Kept beside the frozen summary, not inside it,
    so the recorded input hashes of earlier audits stay valid."""
    path = HERE_RUNTIME
    previous = json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}
    stages = {**previous.get("elapsed_seconds", {}), **stages}
    path.write_text(json.dumps({
        "scope": "프로젝트 계산 환경(CPU)에서 각 단계의 경과시간(초). 뒤 단계는 저장된 체크포인트를 다시 읽는다.",
        "elapsed_seconds": stages,
        "total_elapsed_seconds": round(sum(stages.values()), 3),
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

def score():
    summary = json.loads(SUMMARY.read_text(encoding="utf-8"))
    for path in [model.PROTOCOL_PATH, CURATED, SPLITS, RF, NETWORK]:
        if model.sha256(path) != summary["sha256"][path.name]:
            raise ValueError(f"Inputs or checkpoints changed: {path}")
    torch.set_num_threads(2)
    splits = pd.read_csv(SPLITS)
    train = splits[splits.split.eq("train")]
    forest = joblib.load(RF)
    bundle = torch.load(NETWORK, map_location="cpu", weights_only=True)
    net = model.graph_model()
    net.load_state_dict(bundle["state"])
    selected, reference = summary["selected_model"], neighbor_reference(train)
    pairs = pd.read_csv(PAIRS).query("endpoint == 'IC50'")[["document_id", "smiles"]]
    scored_pairs = score_population(pairs, forest, net, bundle, selected, reference)
    scored_pairs.to_csv(OUT / "single_pairs.csv", index=False)
    qualified = pd.read_csv(QUALIFIED, usecols=["molecule_id", "smiles", "scaffold"])
    if qualified.empty or qualified.molecule_id.duplicated().any() or qualified.smiles.isna().any():
        raise ValueError("Unexpected qualified population")
    predictions = score_population(qualified, forest, net, bundle, selected, reference)
    if not predictions.molecule_id.equals(qualified.reset_index(drop=True).molecule_id):
        raise ValueError("Scored IDs differ from the qualified set")
    predictions["glyt2_seen_train_scaffold"] = predictions.scaffold.isin(train.scaffold)
    predictions["glyt2_seen_train_parent"] = predictions.smiles.map(parent_key).isin(train.parent)
    output = OUT / "single_candidates.csv.gz"
    predictions.drop(columns=["smiles", "scaffold"]).to_csv(output, index=False, compression=dict(method="gzip", mtime=0))
    summary.update({"qualified_molecules": len(predictions), "paired_reference_rows": len(scored_pairs),
                    "qualified_on_glyt2_train_scaffolds": int(predictions.glyt2_seen_train_scaffold.sum()),
                    "qualified_with_glyt2_train_parent": int(predictions.glyt2_seen_train_parent.sum()),
                    "similarity": "Maximum Morgan radius 2, 2048 bits, achiral Tanimoto to a fitted GlyT2 training structure; ties select the lowest numeric ChEMBL ID.",
                    "scoring_sha256": {p.name: model.sha256(p) for p in [QUALIFIED, PAIRS, output, OUT / "single_pairs.csv"]}})
    SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Scored {len(qualified):,} qualified structures and {len(pairs)} paired controls.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["train", "score", "all"], default="all", nargs="?")
    args = parser.parse_args()
    timings = {}
    for name, stage in (("train", train), ("score", score)):
        if args.action in (name, "all"):
            started = time.perf_counter()
            stage()
            timings[name] = round(time.perf_counter() - started, 3)
    record_elapsed(timings)
