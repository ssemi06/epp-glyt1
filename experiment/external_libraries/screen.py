"""Apply the frozen human GlyT1 screen to structured external-library snapshots.

Run with the project's RDKit/Chemprop environment, e.g.
python experiment/external_libraries/screen.py --input drugbank=experiment/external_libraries/approved/drugbank_approved.csv.gz
Repeat --input for multiple cohorts in a single full-release novelty scan.
"""
import argparse
import gzip
import json
import re
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import torch
from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
FULL = EXP / "full_library"
sys.path.insert(0, str(EXP))
sys.path.insert(1, str(FULL))
import model
from chemistry import scaffold_smiles, standardize_smiles
from screen import connectivity, descriptors
from select_features import RULES, chemical_scope, make_reference_data, similarity_features
from select_full import read_json, sha
from generative.novelty import release_lookup
from generative.score import exclusion_keys
from retrospective_enrichment.replay import first_failure
from week2_validation.predict import archived_scores, RF_TOLERANCE, CHEMPROP_TOLERANCE

A5 = EXP / "data_expansion/uptake_audit.csv"
CONTROLS = FULL / "selection/representatives_all_models.csv"
FORM = ["smiles", "connectivity", "scaffold"]


def id_order(value):
    """Sort numeric runs by value and break equivalent spellings by full source ID."""
    return tuple((0, int(s)) if s.isdigit() else (1, s) for s in re.split(r"(\d+)", value) if s), value


def collect_parents(cohort, path):
    source = pd.read_csv(path, dtype=str, keep_default_na=False, usecols=["source_id", "name", "raw_smiles"])
    source.insert(0, "cohort", cohort)
    source["input_row"] = np.arange(1, len(source) + 1)
    if source.empty or source.source_id.str.strip().eq("").any() or not source.source_id.is_unique:
        raise ValueError(f"{cohort} requires one unambiguous nonempty source ID per input row")
    source["_id_order"] = source.source_id.map(id_order)
    source = source.sort_values("_id_order", ignore_index=True)
    with rdBase.BlockLogs():
        source["smiles"] = source.raw_smiles.map(standardize_smiles).fillna("")
        source["connectivity"] = source.smiles.map(lambda s: connectivity(Chem.MolFromSmiles(s)) if s else "")
        source["scaffold"] = source.smiles.map(lambda s: scaffold_smiles(s) if s else "")
    valid = source.loc[source.connectivity.ne("")].copy()
    if valid.empty:
        raise ValueError(f"No valid parent structures in {cohort}")
    leaders = valid.drop_duplicates("connectivity").copy()
    by_key = leaders.set_index("connectivity")
    source["parent_source_id"] = source.connectivity.map(by_key.source_id).fillna("")
    source["disposition"] = np.select(
        [source.connectivity.eq(""), source.source_id.eq(source.parent_source_id),
         source.smiles.eq(source.connectivity.map(by_key.smiles))],
        ["no_standardized_structure", "parent_representative", "duplicate_isomeric_parent"],
        default="other_isomer_same_connectivity")
    leaders["source_rows"] = leaders.connectivity.map(valid.connectivity.value_counts())
    leaders["source_isomeric_forms"] = leaders.connectivity.map(valid.groupby("connectivity").smiles.nunique())
    leaders["_id_sequence"] = np.arange(len(leaders))
    return source.drop(columns="_id_order"), leaders.drop(columns=["raw_smiles", "_id_order", "input_row"])


def scores(forms):
    selection = read_json(model.RESULTS / "selection.json")
    checkpoints = selection["artifact_sha256"]
    if (selection["selected_model"] != "RandomForest" or sha(model.PROTOCOL_PATH) != selection["protocol_sha256"]
            or sha(EXP / "screening/protocol.json") != read_json(FULL / "selection_protocol.json")["pilot_threshold_file_sha256"]
            or any(sha(model.RESULTS / n) != h for n, h in checkpoints.items())):
        raise ValueError("Frozen model or screening protocol checksum mismatch")
    exact = forms.release_isomeric_example_id.ne("")
    archive = archived_scores(set(forms.loc[exact, "release_isomeric_example_id"]), checkpoints)
    archive = archive.set_index("molecule_id")
    for i, col in [("predicted_pIC50", "rf_pic50"), ("chemprop_pIC50", "chemprop_pic50")]:
        forms[col] = pd.to_numeric(forms.release_isomeric_example_id.map(archive[i]))
    if not forms.loc[exact, "smiles"].eq(forms.loc[exact, "release_isomeric_example_id"].map(archive.archive_smiles)).all():
        raise ValueError("Archived representative does not have identical canonical isomeric parent")
    reuse = exact & np.isfinite(forms[["rf_pic50", "chemprop_pic50"]]).all(axis=1)
    forms["score_source"] = np.where(reuse, "exact_isomeric_release_scores", "frozen_checkpoint_inference")
    controls = pd.read_csv(CONTROLS, float_precision="round_trip")
    pending = [*controls.smiles, *forms.loc[~reuse, "smiles"]]
    forest = joblib.load(model.RESULTS / "random_forest.joblib")
    forest.n_jobs = 1
    torch.set_num_threads(selection["torch_threads"])
    network = model.graph_model()
    weights = torch.load(model.RESULTS / "chemprop.pt", weights_only=True, map_location="cpu")
    network.load_state_dict(weights["state"])
    rf, cp = [], []
    for i in range(0, len(pending), 128):
        batch = pending[i:i+128]
        rf.extend(forest.predict(model.fingerprint_matrix(batch)))
        cp.extend(model.graph_predict(network, model.graphs(batch), weights["mean"], weights["scale"]))
    n = len(controls)
    for values, saved, tolerance, col in [(rf, controls.predicted_pIC50, RF_TOLERANCE, "rf_pic50"),
                                          (cp, controls.chemprop_pIC50, CHEMPROP_TOLERANCE, "chemprop_pic50")]:
        np.testing.assert_allclose(values[:n], saved, rtol=0, atol=tolerance)
        forms.loc[~reuse, col] = values[n:]
    if not np.isfinite(forms[["rf_pic50", "chemprop_pic50"]]).all().all():
        raise ValueError("Missing or nonfinite parent prediction")
    return {"checkpoint_sha256": checkpoints, "model_protocol_sha256": selection["protocol_sha256"],
            "control_ids": controls.molecule_id.tolist(), "max_control_rf_error": float(np.max(abs(rf[:n] - controls.predicted_pIC50))),
            "max_control_chemprop_error": float(np.max(abs(cp[:n] - controls.chemprop_pIC50))),
            "rf_tolerance": RF_TOLERANCE, "chemprop_tolerance": CHEMPROP_TOLERANCE}


def annotate(forms):
    known, ref, ref_key = exclusion_keys()
    a5 = pd.read_csv(A5, usecols=["parent_connectivity"], keep_default_na=False)
    a5 = set(a5.loc[a5.parent_connectivity.ne(""), "parent_connectivity"])
    ref_fps = make_reference_data()
    rows = []
    for record in forms.itertuples(index=False):
        mol = Chem.MolFromSmiles(record.smiles)
        sim, near, near_id = similarity_features(mol, ref_fps)
        row = dict(chemical_scope=chemical_scope(mol), is_reference=record.connectivity == ref_key,
                   known_glyt1=record.connectivity in known, known_a5=record.connectivity in a5,
                   bitopertin_similarity=sim, nearest_train_similarity=near, nearest_train_id=near_id, **descriptors(mol))
        row["eligible"] = row["chemical_scope"] == "in_scope" and not row["known_glyt1"] and not row["is_reference"]
        if row["known_glyt1"] and not row["is_reference"]:
            row["first_failure"] = "known_human_GlyT1_record"
        else:
            row["first_failure"] = first_failure(dict(row, rf_pic50=record.rf_pic50, scaffold=record.scaffold), ref["scaffold"])
        rows.append(row)
    forms["novel_parent"] = forms.release_connectivity_id_count.eq(0)
    forms["novel_scaffold"] = forms.release_scaffold_id_count.eq(0)
    return pd.concat([forms, pd.DataFrame(rows, index=forms.index)], axis=1)


def rankings(frame):
    frame["qualified"] = frame.first_failure.eq("passed")
    pool = frame.loc[frame.qualified].sort_values(["rf_pic50", "nearest_train_similarity", "_id_sequence"],
                                                  ascending=[False, False, True])
    distinct = pool.drop_duplicates("scaffold")
    reps = distinct.head(RULES["max_representatives"])
    for name, ranked in [("qualified_rank", pool), ("representative_rank", reps)]:
        frame[name] = pd.Series(range(1, len(ranked)+1), index=ranked.index, dtype="Int64").reindex(frame.index)
    frame["representative"] = frame.index.isin(reps.index)
    frame["scaffold_leader"] = frame.index.isin(distinct.index)
    frame = frame.drop(columns="_id_sequence")
    if (not frame.connectivity.is_unique or (frame.qualified & ~frame.eligible).any()
            or (frame.novel_scaffold & ~frame.novel_parent).any()):
        raise ValueError("Inconsistent cohort eligibility, novelty or identity")
    return frame


def flow_rows(audit, parents):
    stages = [("source_records", len(audit), "source_id"),
              ("with_standardized_parent", int(audit.connectivity.ne("").sum()), "source_id"),
              ("unique_parents", len(parents), "unique_parent")]
    remains = parents.eligible.copy()
    stages.append(("eligible", int(remains.sum()), "unique_parent"))
    for decision, label in [("failed_predicted_activity", "passed_activity"),
                            ("failed_bitopertin_dissimilarity", "passed_reference"),
                            ("failed_nearest_train_support", "passed_training_support"),
                            ("failed_physicochemical", "qualified")]:
        remains &= parents.first_failure.ne(decision)
        stages.append((label, int(remains.sum()), "unique_parent"))
    if not remains.equals(parents.qualified):
        raise ValueError("Gate counts differ from row-level decisions")
    stages.extend([("qualifying_scaffolds", int(parents.scaffold_leader.sum()), "scaffold"),
                   ("representatives", int(parents.representative.sum()), "unique_parent")])
    return pd.DataFrame(stages, columns=["stage", "count", "unit"])


def write_table(data, path):
    tmp = path.with_name(path.name + ".tmp")
    if path.suffix == ".gz":
        with tmp.open("wb") as file, gzip.GzipFile(filename="", mode="wb", fileobj=file, mtime=0, compresslevel=6) as records:
            data.to_csv(records, index=False, lineterminator="\n")
    else:
        data.to_csv(tmp, index=False, lineterminator="\n")
    tmp.replace(path)


def verify(cohort):
    out = HERE / "scored" / cohort
    manifest = read_json(out / "manifest.json")
    if (manifest["cohort"] != cohort or sha(EXP.parent / manifest["input_path"]) != manifest["input_sha256"]
            or any(sha(EXP.parent / name) != value for name, value in manifest["support_files_sha256"].items())
            or any(sha(out / name) != value for name, value in manifest["output_sha256"].items())):
        raise ValueError(f"{cohort} changed since scoring")
    audit = pd.read_csv(out / "source_audit.csv.gz", dtype=str, keep_default_na=False)
    parents = pd.read_csv(out / "parents.csv.gz", dtype={"source_id": str}, float_precision="round_trip")
    reps = pd.read_csv(out / "representatives.csv", dtype={"source_id": str})
    actual = flow_rows(audit, parents)
    pd.testing.assert_frame_equal(actual, pd.read_csv(out / "flow.csv"))
    ranked = parents.loc[parents.qualified].copy()
    ranked["id_order"] = ranked.source_id.map(id_order)
    ranked.sort_values(["rf_pic50", "nearest_train_similarity", "id_order"], ascending=[False, False, True], inplace=True)
    top = ranked.drop_duplicates("scaffold").head(RULES["max_representatives"])
    if (dict(zip(actual.stage, actual["count"], strict=True)) != manifest["counts"]
            or audit.source_id.nunique() != len(audit) or parents.connectivity.nunique() != len(parents)
            or set(audit.loc[audit.parent_source_id.ne(""), "parent_source_id"]) != set(parents.source_id)
            or not np.isfinite(parents[["rf_pic50", "chemprop_pic50"]]).all().all()
            or not parents.novel_parent.equals(parents.release_connectivity_id_count.eq(0))
            or not parents.novel_scaffold.equals(parents.release_scaffold_id_count.eq(0))
            or ranked.qualified_rank.tolist() != list(range(1, len(ranked) + 1))
            or top.source_id.tolist() != reps.source_id.tolist()
            or top.source_id.tolist() != parents.loc[parents.representative].sort_values("representative_rank").source_id.tolist()):
        raise ValueError(f"{cohort} input/parent/selection reconciliation failed")
    print(f"Verified {cohort}: {len(audit):,} source records, {len(parents):,} unique parents.", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    action = p.add_mutually_exclusive_group(required=True)
    action.add_argument("--input", action="append", metavar="LABEL=CSV", help="Repeat for each source")
    action.add_argument("--verify", nargs="+", metavar="LABEL", help="Verify source and table hashes, row flows and ranks")
    args = p.parse_args()
    if args.verify:
        for cohort in args.verify:
            if not re.fullmatch(r"[a-z0-9][a-z0-9_-]*", cohort):
                raise ValueError("Invalid cohort name")
            verify(cohort)
        return
    inputs, audits, parents = {}, {}, {}
    for spec in args.input:
        label, path = spec.split("=", 1)
        if not re.fullmatch(r"[a-z0-9][a-z0-9_-]*", label) or label in inputs:
            raise ValueError("Cohort names must be safe and distinct")
        inputs[label] = Path(path).resolve()
        print(f"Standardizing {label} ...", flush=True)
        audits[label], parents[label] = collect_parents(label, inputs[label])
    forms = pd.concat([frame[FORM] for frame in parents.values()], ignore_index=True).drop_duplicates("smiles").reset_index(drop=True)
    print(f"Verifying 354 ChEMBL37 shards and looking up {len(forms):,} isomeric parents ...", flush=True)
    lookup = release_lookup(forms)
    print("Scoring frozen models ...", flush=True)
    model_audit = scores(forms)
    forms = annotate(forms)
    protocol_files = [HERE / "comparison_protocol.json", EXP / "screening/protocol.json", FULL / "selection_protocol.json",
                      A5, CONTROLS, EXP / "model_results/selection.json", Path(__file__), EXP / "chemistry.py",
                      EXP / "model.py", EXP / "screen.py", EXP / "generative/novelty.py", EXP / "generative/score.py",
                      EXP / "week2_validation/predict.py", EXP / "retrospective_enrichment/replay.py",
                      FULL / "select_features.py", FULL / "select_full.py", FULL / "results/score_manifest.json",
                      FULL / "chemprop_results/chemprop_manifest.json"]
    for cohort, frame in parents.items():
        frame = rankings(frame.merge(forms, on=FORM, validate="one_to_one"))
        out = HERE / "scored" / cohort
        out.mkdir(parents=True, exist_ok=True)
        reps = frame.loc[frame.representative].sort_values("representative_rank")
        flow = flow_rows(audits[cohort], frame)
        tables = {"parents.csv.gz": frame, "source_audit.csv.gz": audits[cohort].sort_values("input_row"),
                  "representatives.csv": reps, "flow.csv": flow}
        for filename, data in tables.items():
            write_table(data, out / filename)
        manifest = {"cohort": cohort, "input_path": inputs[cohort].relative_to(EXP.parent).as_posix(),
                    "input_sha256": sha(inputs[cohort]), "input_records": len(audits[cohort]),
                    "counts": dict(zip(flow.stage, flow["count"], strict=True)),
                    "score_sources": frame.score_source.value_counts().to_dict(),
                    "control_check": model_audit, "chembl37_novelty_reconciliation": lookup,
                    "first_failure_counts": frame.first_failure.value_counts().to_dict(),
                    "known_a5_note": "Any connectivity in the A5 uptake source-row audit, including records unsuitable for quantitative modeling. Annotation only; historical gate decisions are frozen.",
                    "source_parent_choice": "Lowest source identifier in natural numeric order irrespective of score; one canonical isomeric form scored per unique achiral connectivity.",
                    "qualifying_scaffold_ranking": "RF descending, nearest-train similarity descending, natural source ID ascending; first parent per scaffold, at most three.",
                    "support_files_sha256": {f.relative_to(EXP.parent).as_posix(): sha(f) for f in protocol_files},
                    "output_sha256": {name: sha(out / name) for name in tables}}
        tmp = out / "manifest.json.tmp"
        tmp.write_text(json.dumps(manifest, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf8")
        tmp.replace(out / "manifest.json")
        print(f"{cohort}: {len(frame):,} parents / {int(frame.eligible.sum()):,} eligible / {int(frame.qualified.sum()):,} qualified", flush=True)


if __name__ == "__main__":
    main()
