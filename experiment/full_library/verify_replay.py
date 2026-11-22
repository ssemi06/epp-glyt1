"""Recompute a seeded sample and all representatives directly from original ChEMBL SMILES."""
import gzip
import json
from pathlib import Path
import sys

import joblib
import numpy as np
import pandas as pd
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as fitted
from chemistry import standardize_smiles


def main():
    rows = pd.read_csv(HERE / "selection/replay_sample.csv")
    ids = {key.encode("ascii") for key in rows.molecule_id}
    source = json.loads((HERE / "source_manifest.json").read_text(encoding="utf-8"))
    archive = HERE / source["structure_archive"]["file"]
    if fitted.sha256(CHECKPOINT) != json.loads((fitted.RESULTS / "selection.json").read_text(
            encoding="utf-8"))["artifact_sha256"]["chemprop.pt"]:
        raise ValueError("Unexpected D-MPNN checkpoint")
    raw = {}
    with gzip.open(archive, "rb") as f:
        next(f)
        for line in f:
            key, _, remaining = line.partition(b"\t")
            if key in ids:
                raw[key.decode("ascii")] = remaining.split(b"\t", 1)[0].decode("ascii")
    if len(raw) != len(rows):
        raise ValueError("Replay sample is incomplete or contains duplicate IDs")
    parents = rows.molecule_id.map(raw).map(standardize_smiles)
    forest = joblib.load(fitted.RESULTS / "random_forest.joblib")
    rf_values = forest.predict(fitted.fingerprint_matrix(parents))
    torch.set_num_threads(2)
    network = fitted.graph_model()
    weights = torch.load(CHECKPOINT, weights_only=True, map_location="cpu")
    network.load_state_dict(weights["state"])
    deep_values = fitted.graph_predict(network, fitted.graphs(parents), weights["mean"], weights["scale"])
    rf_error = np.abs(rf_values - rows.predicted_pIC50.to_numpy())
    deep_error = np.abs(deep_values - rows.chemprop_pIC50.to_numpy())
    if not np.isfinite(rf_error).all() or not np.isfinite(deep_error).all():
        raise ValueError("Nonfinite replay result")
    summary = {"checked_ids": len(rows), "representatives": int(rows.source.eq("representative").sum()),
               "source": "Original ChEMBL canonical_smiles, then reference standardization and model code",
               "rf_max_absolute_prediction_difference": float(rf_error.max()),
               "chemprop_max_absolute_prediction_difference": float(deep_error.max()),
               "rf_tolerance": 1e-9, "chemprop_tolerance": 1e-4,
               "all_within_tolerance": bool(rf_error.max() <= 1e-9 and deep_error.max() <= 1e-4)}
    (HERE / "selection/replay_audit.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    if not summary["all_within_tolerance"]:
        raise ValueError("Bulk predictions differ from the reference path: " + str(summary))
    print(json.dumps(summary, indent=2))


CHECKPOINT = fitted.RESULTS / "chemprop.pt"

if __name__ == "__main__":
    main()
