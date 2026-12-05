"""Extend the original ADMET-AI run to the parents unique to Chemprop's activity gate."""

from importlib.metadata import version
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd


def extension(added, archived, columns, destination, lead):
    experiment = Path(__file__).resolve().parents[2]
    sys.path.insert(0, str(experiment))
    from admet_full import predict as native

    frozen = json.loads(native.MANIFEST.read_text(encoding="utf-8"))
    weights = {
        path.relative_to(native.DEFAULT_MODELS_DIR).as_posix(): native.digest(path)
        for path in sorted(Path(native.DEFAULT_MODELS_DIR).rglob("*.pt"))
    }
    versions = {package: version(package) for package in frozen["versions"]}
    if (
        weights != frozen["weights_sha256"]
        or versions != frozen["versions"]
        or native.digest(Path(native.DEFAULT_ADMET_PATH)) != frozen["endpoint_metadata_sha256"]
    ):
        raise ValueError("The installed ADMET ensembles, package versions or endpoint definitions changed")
    native.torch.set_num_threads(frozen["torch_threads"])
    model = native.ADMETModel(include_physchem=False, drugbank_path=None, num_workers=0)
    for ensemble in model.model_lists:
        for member in ensemble:
            member.to("cpu").eval()
    endpoints = [task for tasks in model.task_lists for task in tasks]
    if (
        endpoints != frozen["endpoints"]
        or [len(group) for group in model.model_lists] != frozen["ensemble_members"]
        or native.BATCH != frozen["network_batch_size"]
        or native.CHUNK != frozen["chunk_size"]
    ):
        raise ValueError("Original endpoint order, ensemble size or batching differs")
    controls = pd.read_csv(experiment / "selection_audit/admet_finalists.csv").molecule_id.tolist()
    if lead not in controls or len(set(controls)) != 3:
        raise ValueError("Expected the three original fixed-ADMET finalists as replay controls")
    inputs = pd.concat([added[["smiles"]], archived.loc[controls, ["smiles"]]], verify_integrity=True)
    class_mask = (
        pd.read_csv(native.DEFAULT_ADMET_PATH)
        .set_index("id")
        .loc[endpoints, "task_type"]
        .eq("classification")
    )
    blocks = []
    for offset in range(0, len(inputs), native.CHUNK):
        block = inputs.iloc[offset : offset + native.CHUNK]
        values = native.predict_chunk(model, block.smiles.tolist())
        native.check_values(values, len(block), class_mask.to_numpy())
        blocks.append(values)
    estimates = pd.DataFrame(np.concatenate(blocks), index=inputs.index, columns=endpoints)[columns]
    discrepancy = (estimates.loc[controls] - archived.loc[controls, columns]).abs()
    max_difference = float(discrepancy.to_numpy().max())
    tolerance = 1e-4
    if not np.isfinite(max_difference) or max_difference > tolerance:
        raise ValueError(
            f"Replayed ADMET predictions differ from the three saved controls by {max_difference}"
        )
    inputs.loc[added.index].join(estimates.loc[added.index], validate="one_to_one").to_csv(
        destination, index_label="molecule_id", lineterminator="\n"
    )
    report = {
        "fresh_parents": len(added),
        "endpoints_exported": columns,
        "control_ids": controls,
        "control_values_compared": int(discrepancy.size),
        "max_abs_difference": max_difference,
        "max_abs_difference_by_endpoint": discrepancy.max().to_dict(),
        "absolute_tolerance": tolerance,
        "versions": versions,
        "device": "cpu",
        "weights_verified": list(weights),
        "model_manifest_sha256": native.digest(native.MANIFEST),
        "prediction_sha256": native.digest(destination),
    }
    (destination.parent / "added_admet_run.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
