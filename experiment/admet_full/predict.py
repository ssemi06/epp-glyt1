"""Profile every qualified ChEMBL parent and bitopertin using the native ADMET-AI ensembles."""
import gzip
import hashlib
import json
import os
import tempfile
import time
import zipfile
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from admet_ai import ADMETModel
from admet_ai.constants import DEFAULT_ADMET_PATH, DEFAULT_MODELS_DIR
from chemprop.data import MoleculeDatapoint, MoleculeDataset, build_dataloader
from rdkit import Chem


HERE = Path(__file__).resolve().parent
SELECTION = HERE.parent / "full_library/selection"
QUALIFIED = SELECTION / "qualified.csv.gz"
REFERENCE = SELECTION / "reference.csv"
OLD_PROFILE = SELECTION / "admet_profile.csv"
OLD_METADATA = SELECTION / "admet_metadata.json"
OUTPUT = HERE / "predictions.csv.gz"
MANIFEST = HERE / "predict_manifest.json"
CHUNK = 512
BATCH = 64
THREADS = 4


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def load_inputs():
    cols = ["molecule_id", "smiles"]
    qualified = pd.read_csv(QUALIFIED, usecols=cols).assign(role="qualified")
    ref = pd.read_csv(REFERENCE, usecols=cols).assign(role="bitopertin")
    cases = pd.concat([qualified, ref], ignore_index=True)
    expected = json.loads((SELECTION / "selection_audit.json").read_text(encoding="utf-8"))["passed_all_filters"]
    if (len(qualified) != expected or len(ref) != 1 or cases.isna().any().any()
            or not cases.molecule_id.is_unique or not cases.smiles.is_unique):
        raise ValueError("Qualified set and reference must contain unique complete IDs and standardized structures")
    return cases


@torch.inference_mode()
def predict_chunk(model, smiles):
    # ADMETModel.predict builds this native dataset, but rebuilds each batch for each checkpoint.
    # Here the ten checkpoint predict_steps consume the identical, unmodified molecular graph batch.
    mols = [Chem.MolFromSmiles(s) for s in smiles]
    if any(mol is None for mol in mols):
        raise ValueError("Invalid standardized input SMILES")
    data = MoleculeDataset([MoleculeDatapoint(mol=mol) for mol in mols])
    loader = build_dataloader(data, batch_size=BATCH, shuffle=False, num_workers=0, drop_last=False)
    batches = []
    for batch_index, batch in enumerate(loader):
        outputs = []
        for ensemble in model.model_lists:
            members = [member.predict_step(batch, batch_index) for member in ensemble]
            outputs.append(torch.stack(members).mean(dim=0))
        batches.append(torch.cat(outputs, dim=1).cpu().numpy())
    return np.concatenate(batches)


def check_values(values, n_rows, class_mask):
    if values.shape != (n_rows, len(class_mask)) or not np.isfinite(values).all():
        raise ValueError("Incomplete or nonfinite ADMET output")
    probabilities = values[:, class_mask]
    if (probabilities < 0).any() or (probabilities > 1).any():
        raise ValueError("Classification score outside [0,1]")


def chunk_result(model, frame, cache, offset, class_mask):
    checkpoint = cache / f"{offset:06d}.npz"
    if checkpoint.is_file():
        try:
            with np.load(checkpoint, allow_pickle=False) as data:
                values = data["predictions"]
                if np.array_equal(data["ids"], frame.molecule_id.to_numpy(dtype=str)):
                    check_values(values, len(frame), class_mask)
                    return values, True
        except (ValueError, OSError, EOFError, KeyError, zipfile.BadZipFile):
            pass
    values = predict_chunk(model, frame.smiles.tolist())
    check_values(values, len(frame), class_mask)
    with tempfile.NamedTemporaryFile(dir=cache, suffix=".npz", delete=False) as handle:
        np.savez_compressed(handle, predictions=values, ids=frame.molecule_id.to_numpy(dtype=str))
        tmp = Path(handle.name)
    os.replace(tmp, checkpoint)
    return values, False


def main():
    started = time.perf_counter()
    rows = load_inputs()
    package_data = pd.read_csv(DEFAULT_ADMET_PATH).set_index("id")
    versions = {name: version(name) for name in ("admet-ai", "chemprop", "torch", "rdkit", "numpy", "pandas")}
    weights = {p.relative_to(DEFAULT_MODELS_DIR).as_posix(): digest(p) for p in sorted(Path(DEFAULT_MODELS_DIR).rglob("*.pt"))}
    old = json.loads(OLD_METADATA.read_text(encoding="utf-8"))
    if versions["admet-ai"] != old["version"] or weights != old["weights_sha256"]:
        raise ValueError("Installed ADMET-AI model differs from the existing Caco2 assay model")
    torch.set_num_threads(THREADS)
    model = ADMETModel(include_physchem=False, drugbank_path=None, num_workers=0)
    for ensemble in model.model_lists:
        for member in ensemble:
            member.to("cpu").eval()
    endpoints = [task for tasks in model.task_lists for task in tasks]
    if len(endpoints) != 41 or len(set(endpoints)) != 41:
        raise ValueError(f"Expected 41 distinct ADMET tasks, got {len(endpoints)}")
    types = package_data.loc[endpoints, "task_type"]
    if not types.isin(["regression", "classification"]).all():
        raise ValueError("Unrecognized task type in model metadata")
    class_mask = types.eq("classification").to_numpy()
    signature = {
        "versions": versions, "weights_sha256": weights,
        "inputs_sha256": {path.name: digest(path) for path in (QUALIFIED, REFERENCE)},
        "endpoint_metadata_sha256": digest(Path(DEFAULT_ADMET_PATH)),
        "program_sha256": digest(Path(__file__)), "endpoints": endpoints, "chunk_size": CHUNK,
        "network_batch_size": BATCH, "torch_threads": THREADS,
    }
    run_key = hashlib.sha256(json.dumps(signature, sort_keys=True).encode()).hexdigest()
    if MANIFEST.is_file() and OUTPUT.is_file():
        saved = json.loads(MANIFEST.read_text(encoding="utf-8"))
        if saved.get("run_key") == run_key and saved.get("output_sha256") == digest(OUTPUT):
            print(f"Verified existing full output ({len(rows):,} structures, {len(endpoints)} endpoints).")
            return
    # Only incomplete runs need batch checkpoints. Keep them outside the submitted experiment.
    cache = Path(tempfile.gettempdir()) / "EPP_GlyT1_admet_full" / run_key
    cache.mkdir(parents=True, exist_ok=True)
    blocks = []
    reused = 0
    for offset in range(0, len(rows), CHUNK):
        frame = rows.iloc[offset:offset + CHUNK]
        values, cached = chunk_result(model, frame, cache, offset, class_mask)
        blocks.append(values)
        reused += int(cached)
        print(f"{offset + len(frame):,}/{len(rows):,} molecules, {time.perf_counter()-started:.1f}s", flush=True)
    result = pd.concat([rows, pd.DataFrame(np.concatenate(blocks), columns=endpoints)], axis=1)
    prior = pd.read_csv(OLD_PROFILE)
    replay = prior.merge(result[["molecule_id", "smiles", old["endpoint"]]],
                         on=["molecule_id", "smiles"], how="left", validate="one_to_one", suffixes=("_prior", "_now"))
    error = (replay[old["endpoint"] + "_now"] - replay[old["endpoint"] + "_prior"]).abs()
    if len(replay) != 4 or error.isna().any() or error.max() > 1e-4:
        raise ValueError("Prior reference and representative Caco2 values disagree")
    with tempfile.NamedTemporaryFile(dir=HERE, suffix=".gz", delete=False) as handle:
        tmp = Path(handle.name)
    # Stable gzip filename and timestamp for byte-identical archived output.
    with tmp.open("wb") as stream, gzip.GzipFile(filename="", mode="wb", fileobj=stream, mtime=0) as gz:
        result.to_csv(gz, index=False, lineterminator="\n")
    os.replace(tmp, OUTPUT)
    summary = {**signature, "run_key": run_key, "output_sha256": digest(OUTPUT),
               "qualified": len(rows) - 1, "bitopertin": 1, "rows": len(rows),
               "classification_endpoints": int(class_mask.sum()), "regression_endpoints": int((~class_mask).sum()),
               "predicted_values": int(len(rows) * len(endpoints)),
               "ensemble_members": [len(members) for members in model.model_lists],
               "batch_checkpoints_reused": reused, "elapsed_s": round(time.perf_counter() - started, 3),
               "prior_Caco2_max_abs_difference": float(error.max()),
               "prior_Caco2_check_n": len(replay), "prior_Caco2_tolerance": 1e-4,
               "device": "cpu", "input_order": "qualified.csv.gz order followed by bitopertin",
               "method": "Native Chemprop graph loader; apply each of the 10 original eval-mode checkpoint predict_steps to the same graph batch, then the native five-member arithmetic mean separately for classification and regression. No DrugBank percentile or physchem output requested."}
    with tempfile.NamedTemporaryFile(mode="w", dir=HERE, encoding="utf-8", delete=False) as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
        tmp = Path(handle.name)
    os.replace(tmp, MANIFEST)
    print(f"Wrote {OUTPUT.name}; max Caco2 difference {error.max():.3g}.", flush=True)


if __name__ == "__main__":
    main()
