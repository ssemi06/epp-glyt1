"""Replay the public ADMET-AI API and quantify checkpoint variation for the shortlist."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from admet_ai import ADMETModel
from rdkit import Chem

HERE = Path(__file__).resolve().parent
SELECTION = HERE.parent / "full_library/selection"
ARCHIVE = HERE / "predictions.csv.gz"
ATOL, RTOL = 1e-4, 1e-5


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def select_sample():
    qualified = pd.read_csv(SELECTION / "qualified.csv.gz", usecols=["molecule_id", "smiles", "qualified_rank"])
    qualified = qualified.sort_values("qualified_rank").reset_index(drop=True)
    historical = pd.read_csv(SELECTION / "admet_profile.csv")
    locations = np.linspace(0, len(qualified)-1, 11).round().astype(int)
    sample = pd.concat([historical[["molecule_id", "smiles"]], qualified.iloc[locations][["molecule_id", "smiles"]]])
    return historical, sample.drop_duplicates("molecule_id").reset_index(drop=True)


def reference_outputs():
    historical, sample = select_sample()
    torch.set_num_threads(2)
    engine = ADMETModel(include_physchem=False, drugbank_path=None, num_workers=0)
    native = engine.predict(sample.smiles.tolist())
    if native.index.tolist() != sample.smiles.tolist() or not np.isfinite(native.to_numpy()).all():
        raise ValueError("The official predictor skipped a molecule or returned a nonfinite value")
    official = sample.join(native.reset_index(drop=True))
    official.to_csv(HERE / "verification_reference.csv", index=False)
    ids = historical.molecule_id.tolist()
    selected = official.set_index("molecule_id").loc[ids]
    batches = list(engine._build_dataloader([Chem.MolFromSmiles(s) for s in selected.smiles]))
    results = []
    with torch.inference_mode():
        for endpoints, ensemble in zip(engine.task_lists, engine.model_lists, strict=True):
            if len(ensemble) != 5:
                raise ValueError("Expected the five released checkpoints per task")
            predictions = []
            for net in ensemble:
                net.eval()
                predictions.append(torch.cat([net.predict_step(batch, j) for j, batch in enumerate(batches)]).cpu())
            values = torch.stack(predictions).numpy()
            np.testing.assert_allclose(values.mean(axis=0), selected[endpoints].to_numpy(), atol=ATOL, rtol=RTOL)
            for ei, endpoint in enumerate(endpoints):
                for i, mol in enumerate(ids):
                    row = values[:, i, ei]
                    results.append({"molecule_id": mol, "endpoint": endpoint, "prediction": selected.at[mol, endpoint],
                                    **{f"member_{m}": value for m, value in enumerate(row)},
                                    "member_min": row.min(), "member_max": row.max()})
    pd.DataFrame(results).to_csv(HERE / "shortlist_ensemble.csv", index=False)


def compare():
    historical, sample = select_sample()
    native = pd.read_csv(HERE / "verification_reference.csv").set_index("molecule_id")
    production = pd.read_csv(ARCHIVE).set_index("molecule_id")
    if not production.index.is_unique:
        raise ValueError("Duplicate molecule ID in the production matrix")
    endpoints = native.columns.drop("smiles").tolist()
    if set(production.columns) != set(endpoints) | {"smiles", "role"} or len(endpoints) != 41:
        raise ValueError("The production and API endpoint sets differ")
    if native.index.tolist() != sample.molecule_id.tolist() or not native.smiles.equals(production.loc[native.index, "smiles"]):
        raise ValueError("Reference or archive structures differ from the verification panel")
    official_values = native[endpoints].to_numpy()
    stored = production.loc[native.index, endpoints].to_numpy()
    np.testing.assert_allclose(stored, official_values, atol=ATOL, rtol=RTOL)
    legacy = historical.set_index("molecule_id")
    original = production.loc[legacy.index, "Caco2_Wang"]
    np.testing.assert_allclose(original, legacy.Caco2_Wang, atol=ATOL, rtol=0)
    largest = pd.DataFrame(abs(official_values-stored), index=native.index, columns=endpoints).max()
    result = {"reference": "Unmodified ADMETModel.predict on four original comparators and 11 equally spaced "
                           "positions from the original qualified rank; overlapping IDs sampled once.",
              "molecules_replayed": len(native), "endpoint_count": len(endpoints), "comparisons": int(stored.size),
              "atol": ATOL, "rtol": RTOL, "max_absolute_difference": float(largest.max()),
              "max_absolute_difference_by_endpoint": largest.to_dict(),
              "legacy_caco2_molecules": len(legacy), "legacy_caco2_max_absolute_difference": float(abs(original-legacy.Caco2_Wang).max()),
              "shortlist_ensemble": "Five native model outputs within each endpoint. Member min/max describe "
                                    "variation across these checkpoints and have no calibrated coverage level.",
              "files_sha256": {p.name: digest(p) for p in [ARCHIVE, HERE / "verification_reference.csv",
                               HERE / "shortlist_ensemble.csv", SELECTION / "admet_profile.csv"]}}
    (HERE / "verification.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Verified {len(native)} structures x {len(endpoints)} native outputs and {len(legacy)} historical Caco-2 results.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["reference", "compare", "all"], default="all", nargs="?")
    stage = parser.parse_args().stage
    if stage in ("reference", "all"):
        reference_outputs()
    if stage in ("compare", "all"):
        compare()
