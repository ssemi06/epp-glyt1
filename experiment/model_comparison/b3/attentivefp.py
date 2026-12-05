"""Fit and replay a PyG AttentiveFP on the project's frozen GlyT1 scaffold split."""

import argparse
import copy
import hashlib
import json
import platform
import tempfile
import time
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from chemprop.featurizers import SimpleMoleculeMolGraphFeaturizer
from rdkit import Chem
from torch_geometric.data import Batch, Data
from torch_geometric.nn.models import AttentiveFP

HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parents[1]
PLAN_PATH = HERE / "protocol.json"
PLAN = json.loads(PLAN_PATH.read_text(encoding="utf-8"))
SPLITS = EXPERIMENT / PLAN["split_file"]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def configure():
    torch.set_num_threads(PLAN["threads"])
    torch.set_num_interop_threads(1)
    torch.manual_seed(PLAN["seed"])
    torch.use_deterministic_algorithms(True)


def molecular_graphs(smiles, featurizer):
    graphs = []
    for text in smiles:
        molecule = Chem.MolFromSmiles(text)
        if molecule is None or molecule.GetNumAtoms() == 0:
            raise ValueError(f"Invalid molecular input: {text!r}")
        g = featurizer(molecule)
        graphs.append(Data(x=torch.from_numpy(g.V).float(), edge_index=torch.from_numpy(g.edge_index).long(),
                           edge_attr=torch.from_numpy(g.E).float()))
    return graphs


def network(featurizer):
    atoms, bonds = featurizer.shape
    return AttentiveFP(in_channels=atoms, edge_dim=bonds, out_channels=1, **PLAN["architecture"])


def minibatches(graphs, indices):
    size = PLAN["optimization"]["batch_size"]
    for start in range(0, len(indices), size):
        ids = indices[start:start + size]
        yield ids, Batch.from_data_list([graphs[i] for i in ids])


def forward(model, batch):
    return model(batch.x, batch.edge_index, batch.edge_attr, batch.batch).flatten()


@torch.inference_mode()
def score_graphs(model, graphs, mean, scale):
    model.eval()
    chunks = [forward(model, batch).numpy().astype(float) for _, batch in minibatches(graphs, range(len(graphs)))]
    pred = np.concatenate(chunks) * scale + mean
    if not np.isfinite(pred).all():
        raise ValueError("Nonfinite AttentiveFP predictions.")
    return pred


def load_split():
    if digest(SPLITS) != PLAN["split_sha256"] or digest(EXPERIMENT / "model_protocol.json") != PLAN["original_protocol_sha256"]:
        raise ValueError("The original split or model protocol differs from the frozen input.")
    rows = pd.read_csv(SPLITS, keep_default_na=False)
    if rows.split.value_counts().to_dict() != PLAN["counts"]:
        raise ValueError("Unexpected split sizes.")
    if rows.molecule_id.duplicated().any() or rows.smiles.duplicated().any() or rows.groupby("scaffold").split.nunique().max() != 1:
        raise ValueError("The input split has overlapping structures or scaffolds.")
    return {name: rows.loc[rows.split.eq(name)].reset_index(drop=True) for name in PLAN["counts"]}


def train(output_dir):
    started = datetime.now(timezone.utc)
    wall = time.perf_counter()
    parts = load_split()
    featurizer = SimpleMoleculeMolGraphFeaturizer()
    model = network(featurizer)
    train_part, val_part = parts["train"], parts["validation"]
    train_graphs = molecular_graphs(train_part.smiles, featurizer)
    val_graphs = molecular_graphs(val_part.smiles, featurizer)
    y = train_part.pIC50.to_numpy(dtype=float)
    mean, scale = float(np.mean(y)), float(np.std(y))
    targets = torch.tensor((y - mean) / scale, dtype=torch.float32)
    config = PLAN["optimization"]
    optimizer = torch.optim.Adam(model.parameters(), lr=config["lr"])
    rng = np.random.default_rng(PLAN["seed"])
    initial_state = copy.deepcopy(model.state_dict())
    best_mae, best_epoch, history = np.inf, 0, []
    for epoch in range(1, config["max_epochs"] + 1):
        model.train()
        mse_sum = 0.0
        for indices, batch in minibatches(train_graphs, rng.permutation(len(y))):
            optimizer.zero_grad()
            loss = torch.nn.functional.mse_loss(forward(model, batch), targets[indices])
            loss.backward()
            optimizer.step()
            mse_sum += loss.item() * len(indices)
        predicted = score_graphs(model, val_graphs, mean, scale)
        mae = float(np.mean(np.abs(val_part.pIC50.to_numpy() - predicted)))
        history.append({"epoch": epoch, "train_standardized_MSE": mse_sum / len(y), "validation_MAE": mae})
        if mae < best_mae:
            best_epoch, best_mae = epoch, mae
            best_state = copy.deepcopy(model.state_dict())
        elif epoch - best_epoch >= config["patience"]:
            break
    model.load_state_dict(best_state)
    predictions, metrics = [], []
    for name in ["validation", "test"]:
        frame = parts[name].copy()
        graphs = val_graphs if name == "validation" else molecular_graphs(frame.smiles, featurizer)
        frame["predicted_pIC50"] = score_graphs(model, graphs, mean, scale)
        error = frame.predicted_pIC50 - frame.pIC50
        predictions.append(frame)
        metrics.append({"split": name, "model": "AttentiveFP", "n": len(frame),
                        "MAE": float(error.abs().mean()), "RMSE": float(np.sqrt(np.square(error).mean()))})
    parameters = dict(model.named_parameters())
    bundle = {"state": best_state, "mean": mean, "scale": scale, "epoch": best_epoch,
              "protocol_sha256": digest(PLAN_PATH)}
    output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output_dir) as work:
        staging = Path(work)
        torch.save(bundle, staging / "checkpoint.pt")
        pd.DataFrame(history).to_csv(staging / "training_history.csv", index=False)
        pd.concat(predictions, ignore_index=True).to_csv(staging / "predictions.csv", index=False)
        pd.DataFrame(metrics).to_csv(staging / "metrics.csv", index=False)
        artifacts = {p.name: digest(p) for p in sorted(staging.iterdir())}
        manifest = {
            "model": "AttentiveFP", "started_utc": started.isoformat(),
            "finished_utc": datetime.now(timezone.utc).isoformat(), "elapsed_seconds": time.perf_counter() - wall,
            "feature_source": "Chemprop SimpleMoleculeMolGraphFeaturizer default V, E and edge_index",
            "atom_features": featurizer.shape[0], "bond_features": featurizer.shape[1],
            "trainable_parameters": sum(p.numel() for p in parameters.values()),
            "parameter_tensors": len(parameters),
            "parameter_tensors_changed": sum(not torch.equal(initial_state[k], best_state[k]) for k in parameters),
            "best_epoch": best_epoch, "epochs_run": len(history), "validation_MAE_at_best_epoch": best_mae,
            "training_pIC50_mean": mean, "training_pIC50_population_sd": scale,
            "cpu_threads": torch.get_num_threads(), "platform": platform.platform(), "python": platform.python_version(),
            "versions": {p: version(p) for p in ("torch", "torch-geometric", "chemprop", "rdkit", "numpy", "pandas")},
            "split_counts": PLAN["counts"], "protocol_sha256": digest(PLAN_PATH), "split_sha256": digest(SPLITS),
            "script_sha256": digest(Path(__file__)), "outputs_sha256": artifacts,
        }
        (staging / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for name in [*artifacts, "manifest.json"]:
            (staging / name).replace(output_dir / name)
    print(pd.DataFrame(metrics).to_string(index=False))


def load_fitted(directory):
    manifest = json.loads((directory / "manifest.json").read_text(encoding="utf-8"))
    path = directory / "checkpoint.pt"
    if digest(path) != manifest["outputs_sha256"]["checkpoint.pt"]:
        raise ValueError("Checkpoint checksum differs from the saved fit.")
    bundle = torch.load(path, map_location="cpu", weights_only=True)
    if bundle["protocol_sha256"] != digest(PLAN_PATH):
        raise ValueError("The checkpoint was trained using a different protocol.")
    f = SimpleMoleculeMolGraphFeaturizer()
    model = network(f)
    model.load_state_dict(bundle["state"])
    return model, f, bundle


def predict(input_path, output_path, model_dir):
    model, featurizer, bundle = load_fitted(model_dir)
    if input_path.resolve() == output_path.resolve():
        raise ValueError("Input and output paths must differ.")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ids = set()
    with tempfile.TemporaryDirectory(dir=output_path.parent) as work:
        saved = Path(work) / output_path.name
        # One gzip stream also keeps the output independent of the chunk boundaries.
        import gzip
        opener = gzip.open if output_path.suffix == ".gz" else open
        with opener(saved, "wt", encoding="utf-8", newline="") as out:
            for chunk in pd.read_csv(input_path, usecols=["molecule_id", "smiles"], keep_default_na=False, chunksize=512):
                chunk = chunk[["molecule_id", "smiles"]].copy()
                if chunk.empty or chunk.isin([""]).any().any() or chunk.molecule_id.duplicated().any() or ids.intersection(chunk.molecule_id):
                    raise ValueError("Every input needs one unique ID and a nonempty SMILES.")
                graphs = molecular_graphs(chunk.smiles, featurizer)
                chunk["predicted_pIC50"] = score_graphs(model, graphs, bundle["mean"], bundle["scale"])
                chunk.to_csv(out, index=False, header=not ids)
                ids.update(chunk.molecule_id)
        if not ids:
            raise ValueError("No structures were supplied.")
        saved.replace(output_path)
    print(f"Scored {len(ids)} molecules with the frozen AttentiveFP checkpoint.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    fit = actions.add_parser("train")
    fit.add_argument("--output-dir", type=Path, default=HERE)
    apply = actions.add_parser("predict")
    apply.add_argument("--input", type=Path, required=True)
    apply.add_argument("--output", type=Path, required=True)
    apply.add_argument("--model-dir", type=Path, default=HERE)
    args = parser.parse_args()
    configure()
    if args.action == "train":
        train(args.output_dir)
    else:
        predict(args.input, args.output, args.model_dir)


if __name__ == "__main__":
    main()

