"""Estimate per-structure spread using the frozen GlyT1 trees and dropout layers."""
import hashlib
import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import torch
from chemprop.data import BatchMolGraph

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
import model

TEST_PREDICTIONS = model.RESULTS / "predictions.csv"
CANDIDATES = EXP / "full_library" / "selection" / "representatives_all_models.csv"
RF_PATH = model.RESULTS / "random_forest.joblib"
GRAPH_PATH = model.RESULTS / "chemprop.pt"
DRAWS = 200
BATCH_SIZE = model.PROTOCOL["chemprop"]["batch_size"]
SCALE_FLOOR = 0.05


def panel():
    fields = ["molecule_id", "smiles", "RandomForest", "Chemprop"]
    test = pd.read_csv(TEST_PREDICTIONS, usecols=fields + ["split"]).query("split == 'test'")
    representatives = pd.read_csv(CANDIDATES, usecols=["molecule_id", "smiles", "predicted_pIC50", "chemprop_pIC50"])
    representatives = representatives.rename(columns={"predicted_pIC50": "RandomForest", "chemprop_pIC50": "Chemprop"})
    rows = pd.concat([test[fields], representatives[fields]], ignore_index=True)
    if len(test) != 46 or len(representatives) != 3 or not rows.molecule_id.is_unique or not rows.smiles.is_unique:
        raise ValueError("Expected the archived 46 test compounds and three distinct representatives")
    return rows


def dropout_draws(network, graph, smiles, mean, scale):
    # Each replicated graph receives independent elementwise masks in the forward pass.
    # The feature-based seed makes draws independent of the input file's row order.
    seed_bytes = hashlib.sha256(f"{model.SEED}/{smiles}".encode("utf8")).digest()[:8]
    torch.manual_seed(int.from_bytes(seed_bytes, "big"))
    values = []
    full_batch = BatchMolGraph([graph] * BATCH_SIZE)
    for start in range(0, DRAWS, BATCH_SIZE):
        size = min(DRAWS - start, BATCH_SIZE)
        batch = full_batch if size == BATCH_SIZE else BatchMolGraph([graph] * size)
        values.append(network(batch).flatten().numpy().astype(float))
    return np.concatenate(values) * scale + mean


def main():
    manifest = json.loads((model.RESULTS / "selection.json").read_text(encoding="utf8"))
    checksums = {path.name: model.sha256(path) for path in [RF_PATH, GRAPH_PATH]}
    if checksums != manifest["artifact_sha256"] or model.sha256(model.PROTOCOL_PATH) != manifest["protocol_sha256"]:
        raise ValueError("Checkpoint or model recipe differs from the archived screening model")
    rows = panel()
    features = model.fingerprint_matrix(rows.smiles)
    forest = joblib.load(RF_PATH)
    trees = np.stack([tree.predict(features) for tree in forest.estimators_], axis=1)
    rf_centers = forest.predict(features)
    if trees.shape != (len(rows), model.PROTOCOL["random_forest"]["trees"]):
        raise ValueError("Unexpected forest dimensions")
    np.testing.assert_allclose(trees.mean(axis=1), rf_centers, rtol=0, atol=1e-12)

    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    checkpoint = torch.load(GRAPH_PATH, weights_only=True, map_location="cpu")
    network = model.graph_model()
    network.load_state_dict(checkpoint["state"])
    graphs = model.graphs(rows.smiles)
    mean, scale = checkpoint["mean"], checkpoint["scale"]
    graph_centers = model.graph_predict(network, graphs, mean, scale)
    dropout = {name: module for name, module in network.named_modules() if isinstance(module, torch.nn.Dropout)}
    if not dropout or any(module.p != model.PROTOCOL["chemprop"]["dropout"] for module in dropout.values()):
        raise ValueError("Expected nonzero dropout at the training probability")
    for module in dropout.values():
        module.train()
    if any(m.training and not isinstance(m, torch.nn.Dropout) for m in network.modules()):
        raise ValueError("Only dropout layers should be in training mode")
    with torch.inference_mode():
        draws = np.stack([dropout_draws(network, graph, smiles, mean, scale)
                          for graph, smiles in zip(graphs, rows.smiles, strict=True)])
        repeat = dropout_draws(network, graphs[0], rows.smiles.iloc[0], mean, scale)
        np.testing.assert_array_equal(repeat, draws[0])
    center_discrepancies = {}
    parts = []
    for name, values, centers in [("RandomForest", trees, rf_centers), ("Chemprop", draws, graph_centers)]:
        np.testing.assert_allclose(centers, rows[name], rtol=0, atol=2e-5)
        center_discrepancies[name] = float(np.abs(centers - rows[name]).max())
        spread = values.std(axis=1, ddof=1)
        if not np.isfinite(values).all() or not (spread > 0).all():
            raise ValueError(f"Invalid draws or zero empirical spread in {name}")
        parts.append(pd.DataFrame({"molecule_id": rows.molecule_id, "model": name, "spread": spread,
                                   "deterministic_prediction": centers, "prediction_mean": values.mean(axis=1),
                                   "n_draws": values.shape[1]}))
    frame = pd.concat(parts, ignore_index=True)
    frame.to_csv(HERE / "spread.csv", index=False)
    first, second = np.hsplit(draws, 2)
    relative_half_difference = abs(first.std(axis=1, ddof=1) - second.std(axis=1, ddof=1)) / draws.std(axis=1, ddof=1)
    audit = {
        "population": "Archived scaffold test and original three ChEMBL representatives",
        "molecules": len(rows), "checkpoints_sha256": checksums,
        "model_protocol_sha256": manifest["protocol_sha256"],
        "source_sha256": {path.name: model.sha256(path) for path in [TEST_PREDICTIONS, CANDIDATES]},
        "output_sha256": model.sha256(HERE / "spread.csv"),
        "units": "pIC50", "sample_sd_ddof": 1,
        "RF": "SD of the individual tree predictions of the archived random forest",
        "RF_trees": trees.shape[1],
        "Chemprop": "SD across independent dropout masks on a frozen D-MPNN. All other layers are in evaluation mode.",
        "Chemprop_MC_draws": DRAWS, "MC_batch_size": BATCH_SIZE, "cpu_threads": torch.get_num_threads(),
        "dropout_layers": {name: module.p for name, module in dropout.items()},
        "MC_seed": f"First 8 big-endian bytes of SHA-256(UTF-8 '{model.SEED}/' plus archived SMILES)",
        "MC_repeat_check": "Exact 200-draw replay on first molecule after computing the entire panel",
        "MC_first_vs_second_100_SD_difference_divided_by_full_SD_median": float(np.median(relative_half_difference)),
        "MC_first_vs_second_100_SD_difference_divided_by_full_SD_max": float(np.max(relative_half_difference)),
        "max_abs_deterministic_minus_archived": center_discrepancies,
        "conformal_normalization": "Use max(spread, floor) as the scale around the archived deterministic center.",
        "normalization_floor_pIC50": SCALE_FLOOR,
        "number_below_floor": frame.assign(below=frame.spread.lt(SCALE_FLOOR)).groupby("model").below.sum().to_dict(),
        "MC_dropout_method_reference": "https://proceedings.mlr.press/v48/gal16.html",
    }
    (HERE / "spread_audit.json").write_text(json.dumps(audit, indent=2, allow_nan=False) + "\n", encoding="utf8")
    print(f"Saved RF tree and MC-dropout spread for {len(rows)} compounds")


if __name__ == "__main__":
    main()
