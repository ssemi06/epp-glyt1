"""Reload each saved RF/Chemprop pair and reproduce held-out and candidate predictions."""

import json
import os
from tempfile import NamedTemporaryFile

import joblib
import numpy as np
import pandas as pd
import torch

import fit


def main():
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    inputs = fit.sources()
    seeds = json.loads((fit.STUDY / "protocol.json").read_text(encoding="utf-8"))["split_seeds"]
    rows = []
    for seed in [fit.model.SEED, *seeds]:
        fit.verify_seed(seed, inputs)
        directory = fit.destination(seed)
        rf = joblib.load(directory / "random_forest.joblib")
        bundle = torch.load(directory / "chemprop.pt", weights_only=True, map_location="cpu")
        net = fit.model.graph_model()
        net.load_state_dict(bundle["state"], strict=True)
        heldout = pd.read_csv(directory / "predictions.csv")
        leads = pd.read_csv(directory / "lead_predictions.csv")
        for group, raw in [*heldout.groupby("split", sort=False), ("original_three_leads", leads)]:
            predicted = fit.score(rf, net, bundle, raw[["molecule_id", "smiles"]])
            differences = (predicted[fit.MODELS] - raw[fit.MODELS]).abs().max()
            if not np.isfinite(differences).all() or differences.max() > 1e-5:
                raise ValueError(f"Frozen checkpoint differs for split seed {seed}, group {group}")
            rows.append({"split_seed": seed, "group": group, "n": len(raw),
                         **{f"{m}_max_abs_difference": differences[m] for m in fit.MODELS}})
    result = pd.DataFrame(rows)
    with NamedTemporaryFile(dir=fit.HERE, mode="w", encoding="utf-8", newline="", delete=False) as temp:
        result.to_csv(temp, index=False)
    os.replace(temp.name, fit.HERE / "checkpoint_replay.csv")
    print(f"Replayed {len(seeds) + 1} checkpoint pairs, {result.n.sum()} molecule instances per model.")
    print(result.filter(like="max_abs_difference").max().to_string())


if __name__ == "__main__":
    main()
