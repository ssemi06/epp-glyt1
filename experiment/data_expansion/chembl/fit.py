"""Paired Chemprop experiment using a primary uptake IC50 head and auxiliary EC50/Ki heads."""

import argparse
import copy
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from chemprop import nn
from chemprop.data import BatchMolGraph
from sklearn.metrics import mean_absolute_error, root_mean_squared_error, roc_auc_score

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path.insert(0, str(EXP))
import model
from curate import FIT_TASKS, PATENTS, SPLITS, digest

AUX = HERE / "auxiliary_labels.csv"
LEADS = EXP / "full_library/selection/representatives.csv"
CHECKPOINT = HERE / "auxiliary_chemprop.pt"
CONFIG = model.PROTOCOL["chemprop"]


def multitask_model():
    net = model.graph_model()
    # Constructing auxiliary heads must not advance the primary dropout stream.
    with torch.random.fork_rng(devices=[]):
        net.aux_heads = torch.nn.ModuleDict({
            name: nn.RegressionFFN(input_dim=CONFIG["hidden_size"], hidden_dim=CONFIG["hidden_size"],
                                   n_layers=CONFIG["ffn_hidden_layers"], dropout=CONFIG["dropout"])
            for name in FIT_TASKS
        })
    return net


def standardized(x):
    values = x.to_numpy(dtype=float)
    mu, sd = float(values.mean()), float(values.std())
    if not sd > 0:
        raise ValueError("Variable training observations are required")
    return torch.tensor((values - mu) / sd, dtype=torch.float32), mu, sd


def fit(train, validation, auxiliary):
    torch.manual_seed(model.SEED)
    primary_rng = np.random.default_rng(model.SEED)
    aux_rng = np.random.default_rng(model.SEED + 1)
    aux_dropout = torch.Generator().manual_seed(model.SEED + 1).get_state()
    net = multitask_model()
    opt = torch.optim.Adam(net.parameters(), lr=CONFIG["learning_rate"])
    y, mu, sd = standardized(train.pIC50)
    train_graphs = model.graphs(train.smiles)
    val_graphs = model.graphs(validation.smiles)
    graphs, targets, scale = {}, {}, {}
    for task in FIT_TASKS:
        rows = auxiliary[auxiliary.task.eq(task)].sort_values("smiles")
        graphs[task] = model.graphs(rows.smiles)
        targets[task], mean, sigma = standardized(rows.target)
        scale[task] = {"mean": mean, "scale": sigma}
    steps = (len(train) + CONFIG["batch_size"] - 1) // CONFIG["batch_size"]
    best, best_epoch, hist = np.inf, 0, []
    for epoch in range(1, CONFIG["max_epochs"] + 1):
        net.train()
        schedules = {t: np.array_split(aux_rng.permutation(len(graphs[t])), steps) for t in FIT_TASKS}
        for b, (indices, graph) in enumerate(model.graph_batches(train_graphs, primary_rng.permutation(len(y)))):
            opt.zero_grad()
            loss = torch.nn.functional.mse_loss(net(graph).flatten(), y[indices])
            with torch.random.fork_rng(devices=[]):
                torch.random.set_rng_state(aux_dropout)
                for task in FIT_TASKS:
                    ix = schedules[task][b]
                    batch = BatchMolGraph([graphs[task][i] for i in ix])
                    pred = net.aux_heads[task](net.fingerprint(batch)).flatten()
                    loss = loss + torch.nn.functional.mse_loss(pred, targets[task][ix])
                aux_dropout = torch.random.get_rng_state()
            (loss / (1 + len(FIT_TASKS))).backward()
            opt.step()
        val = model.graph_predict(net, val_graphs, mu, sd)
        mae = float(mean_absolute_error(validation.pIC50, val))
        hist.append({"epoch": epoch, "primary_validation_MAE": mae})
        if mae < best:
            best, best_epoch = mae, epoch
            state = copy.deepcopy(net.state_dict())
        elif epoch - best_epoch >= CONFIG["patience"]:
            break
    return {"state": state, "epoch": best_epoch, "mean": mu, "scale": sd,
            "auxiliary_scaling": scale}, pd.DataFrame(hist)


def paired_bootstrap(frame, seed):
    rng = np.random.default_rng(seed)
    difference = (frame.with_auxiliary - frame.pIC50).abs() - (frame.baseline - frame.pIC50).abs()
    clustered = difference.groupby(frame.scaffold).agg(["sum", "size"]).to_numpy()
    draws = rng.integers(0, len(clustered), size=(2000, len(clustered)))
    stats = clustered[draws].sum(axis=1)
    return np.quantile(stats[:, 0] / stats[:, 1], [0.025, 0.975])


def evaluate(bundle):
    splits = pd.read_csv(SPLITS)
    evaluation = splits[splits.split.ne("train")].sort_values(["split", "smiles"]).copy()
    evaluation["observed_active"] = evaluation.pIC50.ge(6.5).astype(int)
    patent = pd.read_csv(PATENTS)[["molecule_id", "smiles", "scaffold", "observed_active"]]
    patent["observed_active"] = patent.observed_active.astype(int)
    leads = pd.read_csv(LEADS)[["molecule_id", "smiles", "scaffold"]]
    evaluation = pd.concat([evaluation, patent.assign(split="external_patent"), leads.assign(split="original_leads")],
                           ignore_index=True)
    baseline_path = EXP / "model_results/chemprop.pt"
    baseline = torch.load(baseline_path, map_location="cpu", weights_only=True)
    graphs = model.graphs(evaluation.smiles)
    for name, net, weights in [("baseline", model.graph_model(), baseline),
                               ("with_auxiliary", multitask_model(), bundle)]:
        net.load_state_dict(weights["state"])
        evaluation[name] = model.graph_predict(net, graphs, weights["mean"], weights["scale"])
    archived = pd.read_csv(EXP / "model_results/predictions.csv")[["molecule_id", "Chemprop"]]
    reference = evaluation[evaluation.split.isin(["validation", "test"])].merge(
        archived, on="molecule_id", validate="one_to_one")
    max_diff = float((reference.baseline - reference.Chemprop).abs().max())
    if len(reference) != 92 or max_diff > 1e-5:
        raise ValueError(f"Replayed baseline deviates from archived predictions: {max_diff}")
    metrics = []
    for split, group in evaluation[evaluation.split.ne("original_leads")].groupby("split"):
        for name in ["baseline", "with_auxiliary"]:
            y = group.observed_active.astype(bool)
            score = group[name]
            t = score.ge(6.5)
            metrics.append({"split": split, "model": name, "molecules": len(y),
                            "scaffolds": group.scaffold.nunique(), "actives": int(y.sum()),
                            "AUROC": roc_auc_score(y, score), "TP": (t & y).sum(), "TN": (~t & ~y).sum(),
                            "FP": (t & ~y).sum(), "FN": (~t & y).sum(),
                            "MAE": mean_absolute_error(group.pIC50, score) if split != "external_patent" else np.nan,
                            "RMSE": root_mean_squared_error(group.pIC50, score) if split != "external_patent" else np.nan})
    pairs = []
    for split in ["validation", "test"]:
        g = evaluation[evaluation.split.eq(split)]
        low, high = paired_bootstrap(g, model.SEED)
        delta = (g.with_auxiliary - g.pIC50).abs() - (g.baseline - g.pIC50).abs()
        pairs.append({"split": split, "MAE_difference_auxiliary_minus_baseline": delta.mean(),
                      "scaffold_bootstrap_2.5pct": low, "scaffold_bootstrap_97.5pct": high,
                      "molecules_lower_absolute_error": delta.lt(0).sum(), "molecules": len(g)})
    return evaluation, pd.DataFrame(metrics), pd.DataFrame(pairs), max_diff


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    summary_path = HERE / "fit_summary.json"
    inputs = [SPLITS, PATENTS, AUX, LEADS, EXP / "model_results/chemprop.pt",
              EXP / "model_results/predictions.csv", model.PROTOCOL_PATH, HERE / "protocol.json"]
    hashes = {p.relative_to(EXP).as_posix(): digest(p) for p in inputs}
    curation = json.loads((HERE / "curation_summary.json").read_text(encoding="utf-8"))
    for relpath, checksum in curation["sha256"].items():
        if digest(EXP / relpath) != checksum:
            raise ValueError(f"Curation input changed: {relpath}")
    if args.verify_only:
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        if hashes != summary["input_sha256"] or digest(CHECKPOINT) != summary["checkpoint_sha256"]:
            raise ValueError("Saved inputs or checkpoint have changed")
    else:
        splits = pd.read_csv(SPLITS)
        train = splits[splits.split.eq("train")]
        validation = splits[splits.split.eq("validation")]
        bundle, history = fit(train, validation, pd.read_csv(AUX))
        torch.save(bundle, CHECKPOINT)
        history.to_csv(HERE / "epochs.csv", index=False)
    bundle = torch.load(CHECKPOINT, map_location="cpu", weights_only=True)
    evaluation, metrics, pairs, max_diff = evaluate(bundle)
    outputs = {"predictions.csv": evaluation, "metrics.csv": metrics, "paired_comparison.csv": pairs}
    if args.verify_only:
        for filename, frame in outputs.items():
            pd.testing.assert_frame_equal(pd.read_csv(HERE / filename), frame, check_dtype=False,
                                          check_exact=False, rtol=1e-11, atol=1e-11)
        print("Replayed both checkpoints and all predictions and metrics.")
    else:
        for filename, frame in outputs.items():
            frame.to_csv(HERE / filename, index=False)
        summary = {"input_sha256": hashes, "checkpoint_sha256": digest(CHECKPOINT),
                   "archived_primary_baseline_replay_max_abs_error": max_diff,
                   "best_epoch": bundle["epoch"], "epochs_run": len(history),
                   "seed": model.SEED, "primary_train_labels": len(train),
                   "auxiliary_structure_labels": curation["task_structure_labels"],
                   "combined_training_graphs": curation["combined_train_graphs"],
                   "combined_training_scaffolds": curation["combined_train_scaffolds"]}
        summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        print(metrics.to_string(index=False), flush=True)
        print(pairs.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
