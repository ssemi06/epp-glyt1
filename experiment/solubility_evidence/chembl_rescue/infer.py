"""Predict the five fixed ADMET endpoints for the original screen's ESOL-only exclusions."""
import gzip
import hashlib
import json
import os
import sys
import tempfile
import time
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from admet_ai import ADMETModel
from admet_ai.constants import DEFAULT_ADMET_PATH, DEFAULT_MODELS_DIR

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path.insert(0, str(EXP))
from admet_full import predict as native


def main():
    start = time.perf_counter()
    cohort_path = HERE / "cohort.csv.gz"
    ref_manifest = native.MANIFEST
    prior = json.loads(ref_manifest.read_text(encoding="utf-8"))
    gate_path = EXP / "selection_audit/admet_gate.json"
    gate = json.loads(gate_path.read_text(encoding="utf-8"))
    keep = [rule["endpoint"] for rule in gate["thresholds"]]
    fields = ["molecule_id", "smiles"]
    cohort = pd.read_csv(cohort_path, usecols=fields)
    if (len(cohort) != 16_888 or cohort.isna().any().any()
            or not cohort.molecule_id.is_unique or not cohort.smiles.is_unique):
        raise ValueError("Expected 16,888 unique ESOL-only exclusions")
    weights = {path.relative_to(DEFAULT_MODELS_DIR).as_posix(): native.digest(path)
               for path in Path(DEFAULT_MODELS_DIR).rglob("*.pt")}
    versions = {name: version(name) for name in prior["versions"]}
    if weights != prior["weights_sha256"] or versions != prior["versions"]:
        raise ValueError("ADMET-AI weights or package versions differ from the original run")
    digest = native.digest
    if (digest(native.OUTPUT) != prior["output_sha256"]
            or digest(Path(native.__file__)) != prior["program_sha256"]
            or digest(Path(DEFAULT_ADMET_PATH)) != prior["endpoint_metadata_sha256"]):
        raise ValueError("Archived predictions, inference implementation or task definitions have changed")
    baseline = pd.read_csv(native.OUTPUT, usecols=[*fields, "role", *keep])
    if set(baseline.molecule_id) & set(cohort.molecule_id) or set(baseline.smiles) & set(cohort.smiles):
        raise ValueError("New predictions overlap the archived cohort")
    finalist_path = EXP / "selection_audit/finalist_decisions.csv"
    finalist_ids = pd.read_csv(finalist_path).query("scenario == 'fixed'").molecule_id
    controls = baseline.loc[baseline.role.eq("bitopertin") | baseline.molecule_id.isin(finalist_ids)]
    if len(controls) != 4 or controls.role.eq("bitopertin").sum() != 1 or len(finalist_ids) != 3:
        raise ValueError("Replay requires bitopertin and the three fixed finalists")
    signature = {
        "cohort_sha256": digest(cohort_path), "program_sha256": digest(Path(__file__)),
        "original_manifest_sha256": digest(ref_manifest), "original_predictions_sha256": prior["output_sha256"],
        "fixed_gates_sha256": digest(gate_path), "finalist_decisions_sha256": digest(finalist_path),
        "weights_sha256": weights, "versions": versions, "selected_endpoints": keep,
        "device": "cpu", "torch_threads": native.THREADS, "batch_size": native.BATCH, "chunk_size": native.CHUNK,
    }
    run_key = hashlib.sha256(json.dumps(signature, sort_keys=True).encode()).hexdigest()
    output, record = HERE / "predictions.csv.gz", HERE / "inference_manifest.json"
    if output.is_file() and record.is_file():
        saved = json.loads(record.read_text(encoding="utf-8"))
        if saved.get("run_key") == run_key and digest(output) == saved.get("predictions_sha256"):
            print("Verified previously completed predictions on all 16,888 structures.", flush=True)
            return
    cache = Path(tempfile.gettempdir()) / "EPP_GlyT1_chembl_rescue" / run_key
    cache.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(native.THREADS)
    model = ADMETModel(include_physchem=False, drugbank_path=None, num_workers=0)
    for ensemble in model.model_lists:
        for member in ensemble:
            member.to("cpu").eval()
    endpoints = [task for tasks in model.task_lists for task in tasks]
    if endpoints != prior["endpoints"]:
        raise ValueError("Native model output labels differ from the original experiment")
    cols = [endpoints.index(col) for col in keep]
    task = pd.read_csv(DEFAULT_ADMET_PATH).set_index("id").loc[endpoints, "task_type"]
    is_classification = task.eq("classification").to_numpy()
    check = native.predict_chunk(model, controls.smiles.tolist())
    native.check_values(check, len(controls), is_classification)
    tol = 1e-4
    errors = np.abs(controls[keep].to_numpy() - check[:, cols]).max(axis=0)
    if not np.isfinite(errors).all() or errors.max() > tol:
        raise ValueError(f"Replay differs from the five original endpoint predictions: {errors}")
    print(f"Verified four controls on five endpoints (max difference {errors.max():.3g}).", flush=True)
    pieces = []
    reused = 0
    for offset in range(0, len(cohort), native.CHUNK):
        frame = cohort.iloc[offset:offset + native.CHUNK]
        values, cached = native.chunk_result(model, frame, cache, offset, is_classification)
        pieces.append(values[:, cols])
        reused += int(cached)
        print(f"{offset + len(frame):,}/{len(cohort):,}   {time.perf_counter()-start:.1f} s", flush=True)
    result = pd.concat([cohort.reset_index(drop=True), pd.DataFrame(np.concatenate(pieces), columns=keep)], axis=1)
    with tempfile.NamedTemporaryFile(dir=HERE, delete=False) as handle:
        tmp = Path(handle.name)
        with gzip.GzipFile(fileobj=handle, filename="", mode="wb", mtime=0) as gz:
            result.to_csv(gz, index=False, lineterminator="\n")
    os.replace(tmp, output)
    receipt = {**signature, "run_key": run_key, "predictions_sha256": digest(output),
               "molecules": len(result), "stored_predictions": len(result)*len(keep),
               "native_ensemble_sizes": [len(members) for members in model.model_lists],
               "reference_replay_ids": controls.molecule_id.tolist(),
               "reference_replay_max_abs_difference": dict(zip(keep, errors.tolist())),
               "absolute_tolerance": tol, "reused_chunks": reused, "elapsed_seconds": round(time.perf_counter()-start, 2)}
    with tempfile.NamedTemporaryFile(dir=HERE, delete=False, mode="w", encoding="utf-8", newline="\n") as handle:
        tmp = Path(handle.name)
        json.dump(receipt, handle, indent=2)
        handle.write("\n")
    os.replace(tmp, record)
    print(f"Saved {len(result):,} molecules and {len(keep)} endpoints.", flush=True)


if __name__ == "__main__":
    main()
