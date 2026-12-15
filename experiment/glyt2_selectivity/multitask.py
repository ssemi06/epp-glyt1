"""Fit a two-output GlyT1/GlyT2 Chemprop model using the single-task GlyT2 splits."""

import argparse
import copy
import json
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd
import torch
from chemprop import models, nn
from chemprop.featurizers import CuikmolmakerMolGraphFeaturizer
from rdkit import Chem
from sklearn.metrics import mean_absolute_error, root_mean_squared_error

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
import model
from screen import connectivity

T1 = EXP / "model_results/splits.csv"
T2 = HERE / "single_splits.csv"
PATENTS = EXP / "week2_validation/predictions.csv"
QUALIFIED = EXP / "full_library/selection/qualified.csv.gz"
WEIGHTS = HERE / "multitask.pt"
SUMMARY = HERE / "multitask_summary.json"
HERE_RUNTIME = HERE / "multitask_runtime.json"
LABELS = ["glyt1_pIC50", "glyt2_pIC50"]


def two_task_model():
    config = model.PROTOCOL["chemprop"]
    hidden = config["hidden_size"]
    message = nn.BondMessagePassing(d_h=hidden, depth=config["depth"], dropout=config["dropout"])
    head = nn.RegressionFFN(n_tasks=2, input_dim=hidden, hidden_dim=hidden,
                            n_layers=config["ffn_hidden_layers"], dropout=config["dropout"])
    return models.MPNN(message, nn.MeanAggregation(), head)


def parent_keys(frame):
    return frame.smiles.map(lambda s: connectivity(Chem.MolFromSmiles(s)))


def training_data(t2):
    t1 = pd.read_csv(T1)
    primary = t2[t2.split.eq("train")].copy()
    held = t2[~t2.split.eq("train")]
    protected = set(parent_keys(t1[t1.split.eq("test")]))
    protected.update(pd.read_csv(PATENTS, usecols=["parent_connectivity"]).parent_connectivity)
    held_parents = set(parent_keys(held))
    if set(parent_keys(primary)) & (protected | held_parents):
        raise ValueError("Shared split puts a reserved test or patent parent into GlyT2 training")
    if set(primary.scaffold) & set(held.scaffold):
        raise ValueError("GlyT2 training and holdout scaffolds overlap")

    auxiliary = t1.loc[t1.split.eq("train")].copy()
    parent = parent_keys(auxiliary)
    reason = np.select(
        [parent.isin(protected), parent.isin(held_parents), auxiliary.scaffold.isin(held.scaffold)],
        ["reserved_parent", "glyt2_holdout_parent", "glyt2_holdout_scaffold"], default="used",
    )
    auxiliary["auxiliary_status"] = reason
    auxiliary[["molecule_id", "smiles", "scaffold", "auxiliary_status"]].to_csv(
        HERE / "multitask_auxiliary.csv", index=False)
    used = auxiliary[auxiliary.auxiliary_status.eq("used")]
    tasks = used[["smiles", "pIC50"]].rename(columns={"pIC50": LABELS[0]}).merge(
        primary[["smiles", "pIC50"]].rename(columns={"pIC50": LABELS[1]}),
        on="smiles", how="outer", validate="one_to_one").sort_values("smiles").reset_index(drop=True)
    if set(parent_keys(tasks)) & (protected | held_parents):
        raise ValueError("Reserved connectivity entered the two-task training data")
    if not tasks[LABELS].notna().any(axis=1).all():
        raise ValueError("A training graph has no observed target")
    counts = {
        "training_graphs": len(tasks), "glyt1_training_labels": len(used),
        "glyt2_training_labels": len(primary), "graphs_with_both_labels": len(tasks.dropna()),
        "original_glyt1_training_labels": len(auxiliary),
        "glyt1_auxiliary_dispositions": auxiliary.auxiliary_status.value_counts().to_dict(),
        "glyt1_original_test_and_week2_parent_overlaps_in_training": 0,
        "glyt2_heldout_parent_and_scaffold_overlaps_in_training": 0,
    }
    return tasks, counts


@torch.inference_mode()
def predict_graphs(net, graphs, means, scales):
    net.eval()
    result = [net(batch).numpy() for _, batch in model.graph_batches(graphs, range(len(graphs)))]
    return np.concatenate(result).astype(float) * scales + means


def fit(tasks, validation):
    cfg = model.PROTOCOL["chemprop"]
    rng = np.random.default_rng(model.SEED)
    torch.manual_seed(model.SEED)
    net = two_task_model()
    optimizer = torch.optim.Adam(net.parameters(), lr=cfg["learning_rate"])
    graphs = model.graphs(tasks.smiles)
    val_graphs = model.graphs(validation.smiles)
    labels = tasks[LABELS].to_numpy(dtype=float)
    means = np.nanmean(labels, axis=0)
    scales = np.nanstd(labels, axis=0)
    if not np.isfinite(scales).all() or np.any(scales <= 0):
        raise ValueError("Both targets need variable, observed training labels")
    observed = torch.from_numpy(np.isfinite(labels))
    standardized = (labels - means) / scales
    targets = torch.as_tensor(np.nan_to_num(standardized), dtype=torch.float32)
    # Equal total weight per task over an epoch, including singly labelled structures.
    weight = len(tasks) / (len(LABELS) * observed.sum(dim=0))
    best_epoch, best_mae, best_state = 0, np.inf, None
    history = []
    for epoch in range(1, cfg["max_epochs"] + 1):
        net.train()
        for indices, batch in model.graph_batches(graphs, rng.permutation(len(tasks))):
            optimizer.zero_grad()
            errors = (net(batch) - targets[indices]).square()
            loss = (errors * observed[indices] * weight).sum() / len(indices)
            loss.backward()
            optimizer.step()
        val = predict_graphs(net, val_graphs, means, scales)
        val_mae = mean_absolute_error(validation.pIC50, val[:, 1])
        history.append({"epoch": epoch, "glyt2_validation_MAE": val_mae})
        if val_mae < best_mae:
            best_mae, best_epoch = val_mae, epoch
            best_state = copy.deepcopy(net.state_dict())
        elif epoch - best_epoch >= cfg["patience"]:
            break
    net.load_state_dict(best_state)
    checkpoint = {"state": best_state, "means": means.tolist(), "scales": scales.tolist(), "epoch": best_epoch}
    return net, checkpoint, pd.DataFrame(history)


def train():
    t2 = pd.read_csv(T2)
    if set(t2.split) != set(model.SPLITS) or not t2.smiles.is_unique or not t2.molecule_id.is_unique:
        raise ValueError("Expected the single-task GlyT2 split with one row per molecule")
    tasks, counts = training_data(t2)
    net, bundle, history = fit(tasks, t2[t2.split.eq("validation")])
    torch.save(bundle, WEIGHTS)
    history.to_csv(HERE / "multitask_epochs.csv", index=False)
    held = t2.loc[t2.split.isin(["validation", "test"]),
                  ["molecule_id", "smiles", "scaffold", "split", "pIC50"]].copy()
    held["glyt2_multitask_pIC50"] = predict_graphs(
        net, model.graphs(held.smiles), bundle["means"], bundle["scales"])[:, 1]
    held.to_csv(HERE / "multitask_predictions.csv", index=False)
    metadata = {
        **counts, "seed": model.SEED, "epochs_run": len(history), "selected_epoch": bundle["epoch"],
        "train_label_order": LABELS, "training_target_means": bundle["means"], "training_target_sds": bundle["scales"],
        "training": "Shared Chemprop D-MPNN, two regression outputs. Merge exact standardized isomeric SMILES. Each target is scaled on fit labels. Missing labels are masked, and observed labels are inversely weighted by the training count of their target. Fixed single-task optimizer, seed and maximum epochs. Choose the earliest minimum GlyT2 validation MAE under the original patience rule.",
        "comparison": "Single-task and multitask use identical GlyT2 train, validation and test IDs and labels. The original GlyT1 training partition supplies auxiliary labels after removing GlyT2 validation/test scaffolds and reserved parent connectivities. The GlyT1 output is exploratory and was not used for checkpoint selection.",
        "input_sha256": {p.relative_to(EXP).as_posix(): model.sha256(p)
                         for p in (T1, T2, PATENTS, model.PROTOCOL_PATH)},
        "checkpoint_sha256": model.sha256(WEIGHTS),
    }
    SUMMARY.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Multitask fit: {len(tasks)} graphs, selected epoch {bundle['epoch']}", flush=True)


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

def compare():
    source = pd.read_csv(HERE / "single_predictions.csv")
    held = pd.read_csv(HERE / "multitask_predictions.csv")
    joined = held.merge(source[["molecule_id", "smiles", "split", "pIC50", "Chemprop"]],
                        on=["molecule_id", "smiles", "split"], how="outer", validate="one_to_one",
                        suffixes=("", "_single"))
    if joined.isna().any().any() or not np.allclose(joined.pIC50, joined.pIC50_single, rtol=0, atol=1e-10):
        raise ValueError("Independent single/multitask prediction rows differ")
    rows = []
    for split in ["validation", "test"]:
        g = joined[joined.split.eq(split)]
        single_error = (g.pIC50 - g.Chemprop).abs()
        multi_error = (g.pIC50 - g.glyt2_multitask_pIC50).abs()
        scores = {"split": split, "n": len(g), "scaffolds": g.scaffold.nunique(),
                  "smaller_multitask_error_n": int((multi_error < single_error).sum())}
        for prefix, name in [("single_chemprop", "Chemprop"), ("multitask", "glyt2_multitask_pIC50")]:
            scores[prefix + "_MAE"] = mean_absolute_error(g.pIC50, g[name])
            scores[prefix + "_RMSE"] = root_mean_squared_error(g.pIC50, g[name])
        scores["MAE_change_multitask_minus_single"] = scores["multitask_MAE"] - scores["single_chemprop_MAE"]
        rows.append(scores)
    pd.DataFrame(rows).to_csv(HERE / "multitask_comparison.csv", index=False)
    print(pd.DataFrame(rows).to_string(index=False), flush=True)


@torch.inference_mode()
def score():
    metadata = json.loads(SUMMARY.read_text(encoding="utf-8"))
    if model.sha256(WEIGHTS) != metadata["checkpoint_sha256"]:
        raise ValueError("Multitask checkpoint differs from training record")
    for name, digest in metadata["input_sha256"].items():
        if model.sha256(EXP / name) != digest:
            raise ValueError(f"Model training input has changed: {name}")
    bundle = torch.load(WEIGHTS, weights_only=True, map_location="cpu")
    net = two_task_model()
    net.load_state_dict(bundle["state"])
    net.eval()
    encoder = CuikmolmakerMolGraphFeaturizer(atom_featurizer_mode="V2")
    molecules = pd.read_csv(QUALIFIED, usecols=["molecule_id", "smiles"])
    if not molecules.molecule_id.is_unique or not molecules.smiles.is_unique:
        raise ValueError("Qualified candidates must be unique")
    chunks = []
    for start in range(0, len(molecules), 64):
        batch = molecules.smiles.iloc[start:start + 64].tolist()
        graph = encoder(batch)
        if torch.unique_consecutive(graph.batch).numel() != len(batch):
            raise ValueError("A qualified structure could not be encoded")
        chunks.append(net(graph).numpy().astype(float) * bundle["scales"] + bundle["means"])
    scores = np.concatenate(chunks)
    if scores.shape != (len(molecules), 2) or not np.isfinite(scores).all():
        raise ValueError("Incomplete two-task scores")
    replay_indices = np.unique(np.linspace(0, len(molecules) - 1, min(len(molecules), 64), dtype=int))
    reference = predict_graphs(net, model.graphs(molecules.smiles.iloc[replay_indices]),
                               bundle["means"], bundle["scales"])
    maximum_error = float(np.abs(scores[replay_indices] - reference).max())
    if maximum_error > 1e-4:
        raise ValueError("Reference and optimized Chemprop graph predictions disagree")
    result = molecules[["molecule_id"]].copy()
    result["glyt1_multitask_pIC50"], result["glyt2_multitask_pIC50"] = scores.T
    result["multitask_delta_pIC50"] = scores[:, 0] - scores[:, 1]
    result.to_csv(HERE / "multitask_scores.csv.gz", index=False,
                  compression={"method": "gzip", "compresslevel": 5, "mtime": 0})
    metadata["candidate_scoring"] = {"qualified_input_sha256": model.sha256(QUALIFIED), "scored": len(result),
                                     "reference_replay_n": len(replay_indices),
                                     "reference_replay_max_abs_error": maximum_error}
    SUMMARY.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Scored {len(result)} candidates on both outputs", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["all", "train", "score", "compare"], default="all", nargs="?")
    stage = parser.parse_args().stage
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    timings = {}
    for name, step in (("train", train), ("compare", compare), ("score", score)):
        if stage in ("all", name):
            started = time.perf_counter()
            step()
            timings[name] = round(time.perf_counter() - started, 3)
    record_elapsed(timings)
