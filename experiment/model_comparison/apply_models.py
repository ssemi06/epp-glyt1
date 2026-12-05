"""Apply frozen checkpoints to the original qualified structures and the two reviewed patents."""

import argparse
import hashlib
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
EXP = HERE.parent
QUALIFIED = EXP / "full_library/selection/qualified.csv.gz"
PATENTS = EXP / "week2_validation/predictions.csv"
ARCHIVED_RANKS = EXP / "feedback/selection_rank_and_cluster_memberships.csv.gz"
MODELS = {"b2": ("ChemBERTa-2", "chemberta.py", "model.pt"),
          "b3": ("AttentiveFP", "attentivefp.py", "checkpoint.pt")}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load_inputs():
    plan = json.loads((HERE / "application_protocol.json").read_bytes())
    for name, expected in plan["sources_sha256"].items():
        if digest(EXP / name) != expected:
            raise ValueError(f"Archived cohort or selection changed: {name}")
    qualified = pd.read_csv(QUALIFIED, usecols=["molecule_id", "smiles", "scaffold", "qualified_rank",
                                         "predicted_pIC50", "representative"])
    patents = pd.read_csv(PATENTS)
    heldout = pd.read_csv(EXP / "model_results/splits.csv").query("split in ['validation','test']")
    structures = pd.concat([df[["molecule_id", "smiles"]] for df in (qualified, patents, heldout)],
                           ignore_index=True)
    if (len(qualified), len(patents), len(heldout)) != (24962, 49, 92) or not structures.molecule_id.is_unique:
        raise ValueError("Unexpected cohort sizes or overlapping identifiers")
    return qualified, patents, heldout, structures


def infer(key, python):
    _, _, _, structures = load_inputs()
    model, script, checkpoint = MODELS[key]
    folder = HERE / key
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        tmp = Path(tmp)
        in_file, out = tmp / "input.csv", tmp / "scores.csv"
        structures.to_csv(in_file, index=False)
        paths = [str(in_file), str(out)] if key == "b2" else ["--input", str(in_file), "--output", str(out)]
        script_hash, checkpoint_hash = digest(folder / script), digest(folder / checkpoint)
        start = time.perf_counter()
        subprocess.run([str(python), str(folder / script), "predict", *paths], check=True)
        elapsed = time.perf_counter() - start
        scores = pd.read_csv(out)
        if (not scores.molecule_id.is_unique or set(scores.molecule_id) != set(structures.molecule_id)
                or not np.isfinite(scores.predicted_pIC50).all()):
            raise ValueError(f"{model} returned incomplete or invalid scores")
        if "smiles" in scores:
            pd.testing.assert_series_equal(scores.set_index("molecule_id").smiles.sort_index(),
                                           structures.set_index("molecule_id").smiles.sort_index())
        heldout = pd.read_csv(folder / "predictions.csv").query("split in ['validation', 'test']")
        replay = scores.set_index("molecule_id").loc[heldout.molecule_id, "predicted_pIC50"].to_numpy()
        delta = float(np.max(np.abs(replay - heldout.predicted_pIC50.to_numpy())))
        if len(replay) != 92 or delta > 0.0001:
            raise ValueError(f"{model} checkpoint replay differed by {delta:g} pIC50")
        packed = tmp / "application_predictions.csv.gz"
        scores.to_csv(packed, index=False, compression={"method": "gzip", "mtime": 0})
        manifest = {"model": model, "rows": len(scores), "heldout_replay_count": len(replay),
                    "heldout_replay_max_abs_difference": delta, "elapsed_seconds": elapsed,
                    "input_csv_sha256": digest(in_file), "checkpoint": checkpoint,
                    "checkpoint_sha256": checkpoint_hash,
                    "predict_script_sha256": script_hash, "scores_sha256": digest(packed)}
        packed.replace(folder / packed.name)
        path = tmp / "application_run.json"
        path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        path.replace(folder / path.name)
    print(f"{model}: {len(scores)} scores, {elapsed:.1f} s; maximum replay error {delta:g}.")


def patent_metrics(frame):
    sys.path.insert(0, str(EXP / "week2_validation"))
    sys.path.insert(0, str(EXP))
    from week2_validation.analyze import performance

    cutoff = json.loads((EXP / "screening/protocol.json").read_bytes())["min_predicted_pIC50"]
    models = {"TrainMedian": "train_median_pic50", "RF": "rf_pic50", "Chemprop": "chemprop_pic50",
              "ChemBERTa-2": "ChemBERTa-2", "AttentiveFP": "AttentiveFP"}
    scored = frame.copy()
    for name, field in models.items():
        scored[name + "_call"] = scored[field].ge(cutoff)
    groups = [("pooled", "", "", scored)]
    groups.extend(("document_assay", doc, assay, rows)
                  for (doc, assay), rows in scored.groupby(["document_id", "assay_id"]))
    rows = [performance(group, name, name + "_call", scope, doc, assay)
            for scope, doc, assay, group in groups for name in models]
    metrics = pd.DataFrame(rows)
    original = pd.read_csv(EXP / "week2_validation/metrics.csv", keep_default_na=False,
                    na_values={"balanced_accuracy": [""], "specificity": [""]})
    keys = ["scope", "document_id", "assay_id", "model"]
    baseline = metrics[metrics.model.isin(original.model.unique())]
    pd.testing.assert_frame_equal(baseline.set_index(keys).sort_index(), original.set_index(keys).sort_index())
    return metrics


def token_coverage(qualified, patents):
    curated = pd.read_csv(HERE / "b2/token_audit.csv")
    raw = pd.read_csv(HERE / "b2/application_predictions.csv.gz").set_index("molecule_id")
    for frame in (curated, raw):
        if not {"roundtrip_exact_before_cap", "decoder_added_chars"}.issubset(frame):
            raise ValueError("Recompute ChemBERTa-2 predictions with the decoded-SMILES coverage audit")
    train_keys = set(curated.query("split == 'train'").token_ids_sha256)
    groups = [(name, group) for name, group in curated.groupby("split", sort=False)]
    groups.extend([("qualified", raw.loc[qualified.molecule_id]), ("patents", raw.loc[patents.molecule_id])])
    rows = []
    for name, group in groups:
        keys = group.token_ids_sha256
        rows.append({"cohort": name, "n": len(group), "uncovered_char_rows": group.uncovered_chars.gt(0).sum(),
                     "roundtrip_changed_rows": (~group.roundtrip_exact_before_cap).sum(),
                     "unknown_token_rows": group.unknown_tokens.gt(0).sum(),
                     "truncated_rows": group.truncated_tokens.gt(0).sum(), "distinct_token_sequences": keys.nunique(),
                     "rows_sharing_sequence_within_cohort": keys.duplicated(keep=False).sum(),
                     "rows_matching_any_train_sequence": keys.isin(train_keys).sum()})
    details = curated.loc[curated.token_ids_sha256.duplicated(keep=False),
                          ["molecule_id", "smiles", "split", "token_ids_sha256"]]
    assay = pd.read_csv(EXP / "data/curated.csv", usecols=["molecule_id", "assay_id", "pIC50"])
    details = details.merge(assay, on="molecule_id", validate="one_to_one", how="left")
    if details.pIC50.isna().any():
        raise ValueError("Missing measured value for a molecule sharing a token sequence")
    return pd.DataFrame(rows), details.sort_values(["token_ids_sha256", "assay_id", "molecule_id"])


def summarize():
    qualified, patents, _, structures = load_inputs()
    scores = structures.set_index("molecule_id")
    for key, (model, script, checkpoint) in MODELS.items():
        folder = HERE / key
        run = json.loads((folder / "application_run.json").read_bytes())
        source = folder / "application_predictions.csv.gz"
        if (digest(source) != run["scores_sha256"] or digest(folder / checkpoint) != run["checkpoint_sha256"]
                or digest(folder / script) != run["predict_script_sha256"]):
            raise ValueError(f"{model} prediction or model checksum differs")
        column = pd.read_csv(source, usecols=["molecule_id", "predicted_pIC50"]).set_index("molecule_id")
        if not column.index.is_unique or set(column.index) != set(scores.index):
            raise ValueError(f"{model} has missing or duplicated structures")
        scores[model] = column.predicted_pIC50
    if not np.isfinite(scores[["ChemBERTa-2", "AttentiveFP"]]).all().all():
        raise ValueError("Nonfinite model prediction")
    scores = scores.drop(columns="smiles")
    ranks = pd.read_csv(ARCHIVED_RANKS, usecols=["molecule_id", "chemprop_pIC50", "chemprop_rank"])
    q = qualified.merge(ranks, on="molecule_id", validate="one_to_one", how="left")
    q = q.join(scores, on="molecule_id", validate="one_to_one")
    q = q.rename(columns={"qualified_rank": "RF_rank", "predicted_pIC50": "RF",
                          "chemprop_pIC50": "Chemprop", "chemprop_rank": "Chemprop_rank"})
    q["scaffold"] = q.scaffold.fillna("")
    if not np.array_equal(q.Chemprop.rank(ascending=False, method="min"), q.Chemprop_rank):
        raise ValueError("Chemprop scores do not reproduce archived cohort ranks")
    for model in scores:
        q[model + "_rank"] = q[model].rank(ascending=False, method="min").astype(int)
    coverage = pd.read_csv(HERE / "b2/application_predictions.csv.gz",
                    usecols=["molecule_id", "uncovered_chars"]).set_index("molecule_id")
    q = q.join(coverage.rename(columns={"uncovered_chars": "ChemBERTa_uncovered_chars"}),
               on="molecule_id", validate="one_to_one")
    leads = q.loc[q.representative].sort_values("RF_rank")
    previous = pd.read_csv(EXP / "full_library/selection/representatives_all_models.csv")
    if leads.molecule_id.tolist() != previous.molecule_id.tolist():
        raise ValueError("The original lead list changed")
    p = patents.join(scores, on="molecule_id", validate="one_to_one")
    metrics = patent_metrics(p)
    token_summary, collisions = token_coverage(qualified, patents)
    with tempfile.TemporaryDirectory(dir=HERE) as staging:
        staging = Path(staging)
        q.to_csv(staging / "qualified_predictions.csv.gz", index=False, compression={"method":"gzip", "mtime":0})
        keep = ["molecule_id", "RF", "RF_rank", "Chemprop", "Chemprop_rank",
                "ChemBERTa-2", "ChemBERTa-2_rank", "ChemBERTa_uncovered_chars", "AttentiveFP", "AttentiveFP_rank"]
        leads[keep].to_csv(staging / "lead_predictions.csv", index=False)
        p[["molecule_id", "assay_id", "patent_id", "IC50_relation", "bound_nM", "observed_active",
           "rf_pic50", "chemprop_pic50", "ChemBERTa-2", "AttentiveFP"]].to_csv(staging / "patent_predictions.csv", index=False)
        metrics.to_csv(staging / "patent_metrics.csv", index=False)
        token_summary.to_csv(staging / "token_coverage.csv", index=False)
        collisions.to_csv(staging / "token_collisions.csv", index=False)
        for path in staging.iterdir():
            path.replace(HERE / path.name)
    print(leads[keep].to_string(index=False))
    print(metrics.query("scope == 'pooled'")[["model", "tp", "fn", "tn", "fp", "balanced_accuracy"]].to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=["b2", "b3", "summarize"])
    parser.add_argument("--python", type=Path, default=Path(sys.executable), help="Interpreter for the model CLI")
    args = parser.parse_args()
    if args.step == "summarize":
        summarize()
    else:
        infer(args.step, args.python)
