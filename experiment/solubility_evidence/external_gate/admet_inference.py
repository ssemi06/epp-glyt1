"""Replay the archived ADMET-AI solubility model on the external parents and eight project structures."""
import json
import sys
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from admet_ai import ADMETModel
from admet_ai.constants import DEFAULT_MODELS_DIR
from rdkit import Chem

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path.insert(0, str(EXP))
from admet_full.predict import CHUNK, THREADS, digest, predict_chunk
from chemistry import standardize_smiles

ENDPOINT = "Solubility_AqSolDB"


def project_panel():
    evidence = pd.read_csv(HERE.parent / "evidence.csv")
    finalists = pd.read_csv(EXP / "selection_audit/finalist_decisions.csv").query("scenario == 'fixed'")
    controls = pd.read_csv(EXP / "retrospective_enrichment/heldout_replay.csv").query("source == 'external_patent'")
    structures = pd.concat([finalists, controls])[["molecule_id", "smiles"]]
    selected = evidence.merge(structures[structures.molecule_id.isin(evidence.molecule_id)],
                              on="molecule_id", validate="one_to_one")
    selected["model_smiles"] = selected.smiles.map(standardize_smiles)
    keys = selected.model_smiles.map(lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False))
    if len(selected) != 8 or not keys.eq(selected.parent_connectivity).all():
        raise ValueError("Project structures differ from the audited eight compounds")
    return selected


def main():
    manifest = json.loads((EXP / "admet_full/predict_manifest.json").read_text(encoding="utf-8"))
    versions = {name: version(name) for name in manifest["versions"]}
    weights = {path.relative_to(DEFAULT_MODELS_DIR).as_posix(): digest(path)
               for path in Path(DEFAULT_MODELS_DIR).rglob("*.pt")}
    if versions != manifest["versions"] or weights != manifest["weights_sha256"]:
        raise ValueError("Environment or weights differ from the archived full-library run")

    external = pd.read_csv(HERE / "parents.csv")
    if external.empty or not external.parent_connectivity.is_unique or external.model_smiles.isna().any():
        raise ValueError("External panel requires one complete input per parent")
    panel = project_panel()
    inputs = pd.concat([external.model_smiles, panel.model_smiles]).tolist()
    torch.set_num_threads(THREADS)
    model = ADMETModel(include_physchem=False, drugbank_path=None, num_workers=0)
    for ensemble in model.model_lists:
        for member in ensemble:
            member.to("cpu").eval()
    endpoints = [task for tasks in model.task_lists for task in tasks]
    pos = endpoints.index(ENDPOINT)
    blocks = [predict_chunk(model, inputs[start:start + CHUNK])[:, pos] for start in range(0, len(inputs), CHUNK)]
    values = np.concatenate(blocks)
    if len(inputs) != len(values) or not np.isfinite(values).all():
        raise ValueError("Solubility predictions are incomplete")
    external["admet_logS"] = values[:len(external)]
    panel["admet_logS"] = values[len(external):]
    replay = (panel.admet_logS - panel.predicted_ADMET_logS).dropna().abs()
    if len(replay) != 3 or replay.max() > 1e-4:
        raise ValueError("Predictions fail to reproduce the three original finalists")
    out_external = HERE / "admet_predictions.csv"
    out_panel = HERE / "project_model_comparison.csv"
    external[["parent_connectivity", "model_smiles", "admet_logS"]].to_csv(out_external, index=False)
    panel[["molecule_id", "group", "model_smiles", "reported_uptake_IC50_nM", "predicted_ESOL_logS",
           "admet_logS"]].to_csv(out_panel, index=False)
    record = {
        "endpoint": ENDPOINT, "unit": "log10 mol/L", "external_parents": len(external),
        "project_structures": len(panel), "previous_output_replayed": len(replay),
        "max_abs_replay_difference": float(replay.max()), "versions": versions,
        "weights_sha256": weights, "inputs_sha256": {
            f.name: digest(f) for f in (HERE / "parents.csv", HERE.parent / "evidence.csv",
                HERE / "comparison_protocol.json", EXP / "selection_audit/finalist_decisions.csv",
                EXP / "retrospective_enrichment/heldout_replay.csv")},
        "outputs_sha256": {f.name: digest(f) for f in (out_external, out_panel)},
        "inference_source_sha256": digest(EXP / "admet_full/predict.py"),
    }
    (HERE / "inference_manifest.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    print(f"Scored {len(external)} external parents and {len(panel)} project structures; replay error {replay.max():.3g}")


if __name__ == "__main__":
    main()
