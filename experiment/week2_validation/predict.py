"""Replay the two frozen GlyT1 models on the structures used in the source assays."""

import hashlib
import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import torch
from rdkit import Chem

EXP = Path(__file__).resolve().parents[1]
FULL = EXP / "full_library"
sys.path.insert(0, str(EXP))
sys.path.insert(0, str(FULL))
import model
from chemistry import standardize_smiles
from select_features import make_reference_data, similarity_features

RF_TOLERANCE = 1e-9
CHEMPROP_TOLERANCE = 1e-4


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def check_hash(path, expected):
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    if digest != expected:
        raise ValueError(f"Checksum differs from the archived manifest for {path.name}")


def archived_scores(ids, checkpoints):
    rf_dir = FULL / "results"
    deep_dir = FULL / "chemprop_results"
    rf_path = rf_dir / "score_manifest.json"
    rf = read_json(rf_path)
    deep = read_json(deep_dir / "chemprop_manifest.json")
    check_hash(rf_path, deep["source_manifest_sha256"])
    if (rf["signature"]["rf_sha256"] != checkpoints["random_forest.joblib"]
            or deep["checkpoint_sha256"] != checkpoints["chemprop.pt"]):
        raise ValueError("Release score manifests refer to different model weights")
    deep_shards = {s["signature"]["source_sha256"]: s for s in deep["shards"]}
    found = []
    for shard in rf["shards"]:
        path = rf_dir / shard["file"]
        frame = pd.read_csv(path, usecols=["molecule_id", "smiles", "predicted_pIC50"],
                            float_precision="round_trip")
        hits = frame[frame.molecule_id.isin(ids)]
        if hits.empty:
            continue
        check_hash(path, shard["sha256"])
        cp = deep_shards[shard["sha256"]]
        cp_path = deep_dir / cp["file"]
        check_hash(cp_path, cp["sha256"])
        scores = pd.read_csv(cp_path, usecols=["molecule_id", "chemprop_pIC50"], float_precision="round_trip")
        if not frame.molecule_id.equals(scores.molecule_id):
            raise ValueError(f"Release model rows differ in {shard['file']} and {cp['file']}")
        found.append(hits.merge(scores, on="molecule_id", validate="one_to_one"))
    columns = ["molecule_id", "archive_smiles", "predicted_pIC50", "chemprop_pIC50"]
    if not found:
        return pd.DataFrame(columns=columns)
    return pd.concat(found, ignore_index=True).rename(columns={"smiles": "archive_smiles"})


def frozen_predictions(candidates):
    """Return one verified dual-model prediction per molecule ID and a JSON-ready audit."""
    frame = candidates[["molecule_id", "smiles"]].copy().reset_index(drop=True)
    if frame.empty or frame.molecule_id.isna().any() or not frame.molecule_id.is_unique:
        raise ValueError("Supply one source structure per unique molecule ID")
    frame["input_parent"] = frame.smiles.map(standardize_smiles)
    if frame.input_parent.isna().any():
        raise ValueError("Unparseable assay structure(s): " + ", ".join(frame.loc[
            frame.input_parent.isna(), "molecule_id"]))

    selection = read_json(model.RESULTS / "selection.json")
    checkpoints = selection["artifact_sha256"]
    check_hash(model.PROTOCOL_PATH, selection["protocol_sha256"])
    for name, digest in checkpoints.items():
        check_hash(model.RESULTS / name, digest)
    archive = archived_scores(set(frame.molecule_id), checkpoints)
    frame = frame.merge(archive, on="molecule_id", how="left", validate="one_to_one", indicator=True)

    forest = joblib.load(model.RESULTS / "random_forest.joblib")
    forest.n_jobs = 1
    frame["rf_pic50"] = forest.predict(model.fingerprint_matrix(frame.input_parent))
    torch.set_num_threads(selection["torch_threads"])
    network = model.graph_model()
    weights = torch.load(model.RESULTS / "chemprop.pt", weights_only=True, map_location="cpu")
    network.load_state_dict(weights["state"])
    frame["chemprop_pic50"] = model.graph_predict(
        network, model.graphs(frame.input_parent), weights["mean"], weights["scale"])
    if not np.isfinite(frame[["rf_pic50", "chemprop_pic50"]]).all().all():
        raise ValueError("Checkpoint prediction is nonfinite")

    frame["archived_structure_match"] = frame.input_parent.eq(frame.archive_smiles).fillna(False)
    archive_values = frame[["predicted_pIC50", "chemprop_pIC50"]].astype(float)
    reusable = frame.archived_structure_match & np.isfinite(archive_values).all(axis=1)
    audit = {
        "rows": len(frame),
        "release_ids_found": int(frame._merge.eq("both").sum()),
        "same_isomeric_parent": int(frame.archived_structure_match.sum()),
        "release_scores_replayed_and_used": int(reusable.sum()),
        "fresh_source_parent_scores_used": int((~reusable).sum()),
        "checkpoint_sha256": checkpoints, "model_protocol_sha256": selection["protocol_sha256"],
        "method": "Verify weights and score shards, replay both models on each source isomeric parent, "
                  "use stored scores on exact parent matches with finite release scores. Otherwise use replay.",
    }
    for output, saved, tolerance in (("rf_pic50", "predicted_pIC50", RF_TOLERANCE),
                                      ("chemprop_pic50", "chemprop_pIC50", CHEMPROP_TOLERANCE)):
        diff = (frame.loc[reusable, output] - frame.loc[reusable, saved]).abs()
        if (diff > tolerance).any():
            raise ValueError(f"Checkpoint replay differs from archived {output} beyond tolerance")
        audit[output + "_max_abs_difference"] = float(diff.max()) if len(diff) else None
        audit[output + "_tolerance"] = tolerance
        frame.loc[reusable, output] = frame.loc[reusable, saved]
    references = make_reference_data()
    neighbors = [similarity_features(Chem.MolFromSmiles(s), references) for s in frame.input_parent]
    frame["nearest_train_similarity"] = [similarity for _, similarity, _ in neighbors]
    frame["nearest_train_id"] = [identifier for _, _, identifier in neighbors]
    frame["score_source"] = np.where(reusable, "verified_release", "source_parent_replay")
    return frame[["molecule_id", "rf_pic50", "chemprop_pic50", "nearest_train_id",
                  "nearest_train_similarity", "archived_structure_match", "score_source"]], audit
