"""Apply the archived selectivity models and ADMET-AI ensembles to generated parents."""
from importlib.metadata import version
import json
from pathlib import Path
import sys

import joblib
import numpy as np
import pandas as pd
import torch
from admet_ai import ADMETModel
from admet_ai.constants import DEFAULT_MODELS_DIR

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
import model
from admet_full import predict as admet
from glyt2_selectivity import multitask, single_task


def score_selectivity(rows):
    metadata = json.loads(single_task.SUMMARY.read_text(encoding="utf-8"))
    for p in [single_task.SPLITS, single_task.RF, single_task.NETWORK, model.PROTOCOL_PATH]:
        if model.sha256(p) != metadata["sha256"][p.name]:
            raise ValueError(f"Original GlyT2 source changed: {p}")
    joint = json.loads(multitask.SUMMARY.read_text(encoding="utf-8"))
    if model.sha256(multitask.WEIGHTS) != joint["checkpoint_sha256"]:
        raise ValueError("Original two-target checkpoint changed")
    forest = joblib.load(single_task.RF)
    bundle = torch.load(single_task.NETWORK, map_location="cpu", weights_only=True)
    one = model.graph_model()
    one.load_state_dict(bundle["state"])
    train = pd.read_csv(single_task.SPLITS).query("split == 'train'")
    scores = single_task.score_population(rows, forest, one, bundle, metadata["selected_model"], single_task.neighbor_reference(train))
    bundle2 = torch.load(multitask.WEIGHTS, map_location="cpu", weights_only=True)
    both = multitask.two_task_model()
    both.load_state_dict(bundle2["state"])
    values = []
    for start in range(0, len(rows), 128):
        graph = model.graphs(rows.smiles.iloc[start:start+128])
        values.append(multitask.predict_graphs(both, graph, bundle2["means"], bundle2["scales"]))
    scores[["glyt1_multitask_pIC50", "glyt2_multitask_pIC50"]] = np.concatenate(values)
    scores["delta_rf"] = scores.predicted_pIC50 - scores.glyt2_rf_pIC50
    scores["delta_chemprop"] = scores.chemprop_pIC50 - scores.glyt2_chemprop_pIC50
    scores["delta_multitask"] = scores.glyt1_multitask_pIC50 - scores.glyt2_multitask_pIC50
    return scores


def score_admet(smiles):
    baseline = json.loads(admet.MANIFEST.read_text(encoding="utf-8"))
    weights = {p.relative_to(DEFAULT_MODELS_DIR).as_posix(): admet.digest(p) for p in Path(DEFAULT_MODELS_DIR).rglob("*.pt")}
    if weights != baseline["weights_sha256"] or version("admet-ai") != baseline["versions"]["admet-ai"]:
        raise ValueError("ADMET-AI is different from the ChEMBL run")
    engine = ADMETModel(include_physchem=False, drugbank_path=None, num_workers=0)
    for ensemble in engine.model_lists:
        for member in ensemble:
            member.to("cpu").eval()
    endpoints = [task for group in engine.task_lists for task in group]
    if endpoints != baseline["endpoints"]:
        raise ValueError("Unexpected ADMET endpoint order")
    types = pd.read_csv(admet.HERE / "endpoints.csv").set_index("endpoint").loc[endpoints, "task_type"]
    chunks = []
    for start in range(0, len(smiles), admet.CHUNK):
        batch = smiles.iloc[start:start+admet.CHUNK]
        values = admet.predict_chunk(engine, batch.tolist())
        admet.check_values(values, len(batch), types.eq("classification").to_numpy())
        chunks.append(values)
    return pd.DataFrame(np.concatenate(chunks), columns=endpoints)


def main():
    torch.set_num_threads(4)
    torch.use_deterministic_algorithms(True)
    cols = ["molecule_id", "smiles", "predicted_pIC50", "chemprop_pIC50"]
    generated = pd.read_csv(HERE / "scores.csv", usecols=cols)
    controls = pd.read_csv(EXP / "full_library/selection/representatives_all_models.csv", usecols=cols)
    rows = pd.concat([generated, controls], ignore_index=True)
    if not rows.molecule_id.is_unique or len(controls) != 3:
        raise ValueError("Generated and original candidate IDs must be distinct")
    selectivity = score_selectivity(rows)
    properties = score_admet(rows.smiles)
    combined = pd.concat([selectivity.reset_index(drop=True), properties], axis=1).set_index("molecule_id")
    reference_t2 = pd.read_csv(single_task.OUT / "representatives.csv").set_index("molecule_id")
    reference_admet = pd.read_csv(admet.OUTPUT).set_index("molecule_id")
    t2_cols = ["glyt2_rf_pIC50", "glyt2_chemprop_pIC50", "glyt1_multitask_pIC50", "glyt2_multitask_pIC50",
               "nearest_glyt2_train_tanimoto", "delta_rf", "delta_chemprop", "delta_multitask"]
    deviations = {}
    for label, fields, expected in [("selectivity", t2_cols, reference_t2), ("admet", properties.columns, reference_admet)]:
        actual = combined.loc[controls.molecule_id, fields]
        original = expected.loc[controls.molecule_id, fields]
        np.testing.assert_allclose(actual, original, rtol=1e-6, atol=1e-4)
        deviations[label] = float(np.max(np.abs(actual.to_numpy()-original.to_numpy())))
    saved = combined.loc[generated.molecule_id].drop(columns="smiles")
    if not np.isfinite(saved.select_dtypes("number")).all().all():
        raise ValueError("A generated profile is incomplete")
    saved.to_csv(HERE / "profiles.csv.gz", compression={"method": "gzip", "mtime": 0})
    record = {"generated_parents": len(saved), "admet_endpoints": len(properties.columns),
              "archived_three_controls": controls.molecule_id.tolist(), "max_absolute_replay_difference": deviations,
              "selectivity": "Predicted human GlyT1 minus GlyT2 pIC50 within matching model family. Test estimates from original GlyT2 split apply to eight observations.",
              "admet": "ADMET-AI 2.0.1 native scale; 31 classification and 10 regression tasks. Profiles are evaluated after sampling and do not affect RF selection.",
              "input_sha256": {p.relative_to(EXP).as_posix(): model.sha256(p) for p in [HERE/"scores.csv", single_task.SUMMARY,
                             multitask.SUMMARY, admet.MANIFEST]}, "output_sha256": model.sha256(HERE/"profiles.csv.gz")}
    (HERE / "profile_audit.json").write_text(json.dumps(record, indent=2)+"\n", encoding="utf-8")
    print(f"Verified three archived controls; profiled {len(saved)} generated structures.")


if __name__ == "__main__":
    main()
