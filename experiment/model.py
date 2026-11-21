"""Fit the scaffold-split GlyT1 models or predict with the validation winner."""
import argparse
import copy
import hashlib
import itertools
import json
import platform
from importlib.metadata import version
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, root_mean_squared_error


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "model_results"
CURATED = ROOT / "data" / "curated.csv"
PROTOCOL_PATH = ROOT / "model_protocol.json"
PROTOCOL = json.loads(PROTOCOL_PATH.read_text(encoding="utf-8"))
SEED = PROTOCOL["seed"]
SPLITS = list(PROTOCOL["split_fractions"])


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def split_by_scaffold(frame):
    """Balance molecule counts across partitions without reading activity values."""
    rng = np.random.default_rng(SEED)
    groups = frame.groupby("scaffold", sort=True).size()
    shuffled = rng.permutation(groups.index)
    ordered = sorted(shuffled, key=lambda scaffold: -groups[scaffold])
    target = np.array(list(PROTOCOL["split_fractions"].values())) * len(frame)
    allocated = np.zeros(len(target))
    assignment = {}
    for scaffold in ordered:
        size = groups[scaffold]
        change = ((allocated + size - target) ** 2 - (allocated - target) ** 2) / target
        destination = int(np.argmin(change))
        assignment[scaffold] = SPLITS[destination]
        allocated[destination] += size
    return frame["scaffold"].map(assignment)


def fingerprint_matrix(smiles):
    cfg = PROTOCOL["random_forest"]
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=cfg["fingerprint_radius"], fpSize=cfg["fingerprint_bits"],
        includeChirality=cfg["include_chirality"],
    )
    return np.stack([generator.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)) for s in smiles])


def graphs(smiles):
    from chemprop.featurizers import SimpleMoleculeMolGraphFeaturizer

    featurizer = SimpleMoleculeMolGraphFeaturizer()
    return [featurizer(Chem.MolFromSmiles(s)) for s in smiles]


def graph_model():
    from chemprop import models, nn

    cfg = PROTOCOL["chemprop"]
    hidden = cfg["hidden_size"]
    mp = nn.BondMessagePassing(d_h=hidden, depth=cfg["depth"], dropout=cfg["dropout"])
    head = nn.RegressionFFN(
        input_dim=hidden, hidden_dim=hidden,
        n_layers=cfg["ffn_hidden_layers"], dropout=cfg["dropout"],
    )
    return models.MPNN(mp, nn.MeanAggregation(), head)


def graph_batches(items, indices):
    from chemprop.data import BatchMolGraph

    size = PROTOCOL["chemprop"]["batch_size"]
    for start in range(0, len(indices), size):
        batch = indices[start:start + size]
        yield batch, BatchMolGraph([items[i] for i in batch])


def graph_predict(model, items, mean, scale):
    import torch

    model.eval()
    outputs = []
    with torch.inference_mode():
        for _, batch in graph_batches(items, range(len(items))):
            outputs.append(model(batch).flatten().numpy())
    return np.concatenate(outputs).astype(float) * scale + mean


def summarize_splits():
    """Describe label balance and assay provenance after freezing model selection."""
    source = pd.read_csv(CURATED, usecols=["molecule_id", "assay_id", "document_id"])
    splits = pd.read_csv(RESULTS / "splits.csv").merge(source, on="molecule_id", validate="one_to_one")
    train = splits.loc[splits.split == "train"]
    rows = []
    for name in SPLITS:
        part = splits.loc[splits.split == name]
        source_sizes = part.document_id.value_counts()
        rows.append({
            "split": name, "molecules": len(part), "scaffolds": part.scaffold.nunique(),
            "pIC50_min": part.pIC50.min(), "pIC50_median": part.pIC50.median(),
            "pIC50_max": part.pIC50.max(), "largest_scaffold_molecules": part.scaffold.value_counts().max(),
            "assays": part.assay_id.nunique(), "documents": part.document_id.nunique(),
            "assays_also_in_train": len(set(part.assay_id) & set(train.assay_id)),
            "documents_also_in_train": len(set(part.document_id) & set(train.document_id)),
            "most_frequent_document": "|".join(sorted(source_sizes[source_sizes == source_sizes.max()].index)),
            "most_frequent_document_molecules": source_sizes.max(),
        })
    pd.DataFrame(rows).to_csv(RESULTS / "split_context.csv", index=False)


def fit_chemprop(train, validation):
    import torch

    torch.manual_seed(SEED)
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    rng = np.random.default_rng(SEED)
    cfg = PROTOCOL["chemprop"]
    model = graph_model()
    optimizer = torch.optim.Adam(model.parameters(), lr=cfg["learning_rate"])
    train_graphs = graphs(train.smiles)
    val_graphs = graphs(validation.smiles)
    y = train.pIC50.to_numpy(dtype=float)
    mean, scale = float(y.mean()), float(y.std())
    if scale <= 0:
        raise ValueError("Training targets have zero variance.")
    targets = torch.tensor((y - mean) / scale, dtype=torch.float32)
    history, best_state = [], None
    best_loss, best_epoch = np.inf, 0
    for epoch in range(1, cfg["max_epochs"] + 1):
        model.train()
        squared_error = 0.0
        for indices, batch in graph_batches(train_graphs, rng.permutation(len(y))):
            optimizer.zero_grad()
            loss = torch.nn.functional.mse_loss(model(batch).flatten(), targets[indices])
            loss.backward()
            optimizer.step()
            squared_error += loss.item() * len(indices)
        predictions = graph_predict(model, val_graphs, mean, scale)
        mae = float(mean_absolute_error(validation.pIC50, predictions))
        history.append({"epoch": epoch, "train_standardized_MSE": squared_error / len(y),
                        "validation_MAE": mae})
        if mae < best_loss:
            best_epoch, best_loss = epoch, mae
            best_state = copy.deepcopy(model.state_dict())
        elif epoch - best_epoch >= cfg["patience"]:
            break
    model.load_state_dict(best_state)
    bundle = {"state": best_state, "mean": mean, "scale": scale, "epoch": best_epoch}
    return model, bundle, pd.DataFrame(history)


def train_models():
    import torch

    frame = pd.read_csv(CURATED, keep_default_na=False)
    frame = frame[["molecule_id", "smiles", "scaffold", "pIC50"]].sort_values("smiles").copy()
    if frame.empty or frame[["smiles", "scaffold", "molecule_id"]].eq("").any().any():
        raise ValueError("Curated data are empty or lack structure information.")
    if frame.smiles.duplicated().any() or frame.molecule_id.duplicated().any():
        raise ValueError("Duplicate molecules in curated data.")
    if not np.isfinite(frame.pIC50.to_numpy(dtype=float)).all():
        raise ValueError("Nonfinite curated targets.")
    frame["split"] = split_by_scaffold(frame)
    parts = {name: frame.loc[frame.split == name] for name in SPLITS}
    counts = frame.groupby("split").agg(molecules=("smiles", "size"), scaffolds=("scaffold", "nunique"))
    for name, part in parts.items():
        if (len(part) < PROTOCOL["minimum_rows"][name] or
                part.scaffold.nunique() < PROTOCOL["minimum_scaffolds_per_split"]):
            raise ValueError(f"Insufficient molecules or scaffolds in {name}:\n{counts}")
    checks = []
    for left, right in itertools.combinations(parts, 2):
        for key in ["molecule_id", "smiles", "scaffold"]:
            overlap = len(set(parts[left][key]) & set(parts[right][key]))
            checks.append({"split_a": left, "split_b": right, "field": key, "overlap_count": overlap})
            if overlap:
                raise ValueError(f"{key} overlap between {left} and {right}.")
    train, val = parts["train"], parts["validation"]
    RESULTS.mkdir(parents=True, exist_ok=True)
    frame.to_csv(RESULTS / "splits.csv", index=False)
    counts.reindex(SPLITS).to_csv(RESULTS / "split_counts.csv")
    pd.DataFrame(checks).to_csv(RESULTS / "leakage_checks.csv", index=False)

    median = float(train.pIC50.median())
    rf_cfg = PROTOCOL["random_forest"]
    rf = RandomForestRegressor(
        n_estimators=rf_cfg["trees"], min_samples_leaf=rf_cfg["min_samples_leaf"],
        random_state=SEED, n_jobs=1,
    ).fit(fingerprint_matrix(train.smiles), train.pIC50)
    chemprop, checkpoint, history = fit_chemprop(train, val)
    history.to_csv(RESULTS / "chemprop_training.csv", index=False)

    def predict_all(part):
        rows = part.copy()
        rows["TrainMedian"] = median
        rows["RandomForest"] = rf.predict(fingerprint_matrix(rows.smiles))
        rows["Chemprop"] = graph_predict(chemprop, graphs(rows.smiles), checkpoint["mean"], checkpoint["scale"])
        return rows

    validation = predict_all(val)
    validation_mae = {name: mean_absolute_error(validation.pIC50, validation[name])
                      for name in ("RandomForest", "Chemprop")}
    selected = min(validation_mae, key=validation_mae.get)
    # Both fitted models and the winner are now frozen, before evaluation on test.
    test = predict_all(parts["test"])
    predictions = pd.concat([validation, test], ignore_index=True)
    metrics = []
    for name, rows in predictions.groupby("split", sort=False):
        for model in ["TrainMedian", "RandomForest", "Chemprop"]:
            metrics.append({"split": name, "model": model, "n": len(rows),
                            "MAE": mean_absolute_error(rows.pIC50, rows[model]),
                            "RMSE": root_mean_squared_error(rows.pIC50, rows[model])})
    predictions.to_csv(RESULTS / "predictions.csv", index=False)
    pd.DataFrame(metrics).to_csv(RESULTS / "metrics.csv", index=False)
    joblib.dump(rf, RESULTS / "random_forest.joblib", compress=3)
    torch.save(checkpoint, RESULTS / "chemprop.pt")
    manifest = {
        "selected_model": selected, "validation_MAE": validation_mae,
        "chemprop_best_epoch": checkpoint["epoch"], "chemprop_epochs_run": len(history),
        "device": "CPU", "torch_threads": torch.get_num_threads(), "seed": SEED,
        "python": platform.python_version(),
        "versions": {p: version(p) for p in ("chemprop", "torch", "rdkit", "scikit-learn", "pandas", "numpy", "joblib")},
        "curated_sha256": sha256(CURATED), "protocol_sha256": sha256(PROTOCOL_PATH),
        "artifact_sha256": {name: sha256(RESULTS / name) for name in ("random_forest.joblib", "chemprop.pt")},
    }
    (RESULTS / "selection.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    summarize_splits()
    print(counts.to_string(), pd.DataFrame(metrics).to_string(index=False), f"Selection: {selected}", sep="\n")


def predict_candidates(input_path, output_path):
    rows = pd.read_csv(input_path, keep_default_na=False)[["molecule_id", "smiles"]]
    manifest = json.loads((RESULTS / "selection.json").read_text(encoding="utf-8"))
    if sha256(PROTOCOL_PATH) != manifest["protocol_sha256"]:
        raise ValueError("Training and prediction protocol differ. Re-run training.")
    selected = manifest["selected_model"]
    filename = {"RandomForest": "random_forest.joblib", "Chemprop": "chemprop.pt"}[selected]
    path = RESULTS / filename
    if sha256(path) != manifest["artifact_sha256"][filename]:
        raise ValueError("Model checksum differs from the recorded checkpoint.")
    if rows.empty:
        scores = np.array([])
    elif selected == "RandomForest":
        scores = joblib.load(path).predict(fingerprint_matrix(rows.smiles))
    else:
        import torch

        torch.set_num_threads(2)
        model = graph_model()
        bundle = torch.load(path, weights_only=True, map_location="cpu")
        model.load_state_dict(bundle["state"])
        scores = graph_predict(model, graphs(rows.smiles), bundle["mean"], bundle["scale"])
    result = rows[["molecule_id"]].copy()
    result["predicted_pIC50"] = scores
    result["selected_model"] = selected
    output_path.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output_path, index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("train")
    commands.add_parser("summarize")
    predict = commands.add_parser("predict")
    predict.add_argument("--input", required=True, type=Path)
    predict.add_argument("--output", required=True, type=Path)
    arguments = parser.parse_args()
    if arguments.command == "train":
        train_models()
    elif arguments.command == "summarize":
        summarize_splits()
    else:
        predict_candidates(arguments.input, arguments.output)
