"""Verify the 8WFJ disagreement panel and evaluate the frozen mode-1 pocket criteria."""

import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
RUN = HERE / "run"
sys.path.insert(0, str(EXP))
from docking_8wfj_expanded.summarize import PROTOCOL_SHA256, RECEPTOR, digest, read_cohort, evidence, pose_scores
from docking_8wfj.inspect_site import CONTACT_A, receptor_heavy_atoms, pocket_contacts


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def check_hash(path, value):
    if digest(path) != value:
        raise ValueError(f"File does not match the frozen checksum: {path}")


def audit_selection(panel, selection):
    path = EXP / "selection_audit/whole_library_model_comparison/parents.csv.gz"
    parents = pd.read_csv(path)
    both = parents.loc[parents.RF_eligible & parents.Chemprop_eligible].copy()
    both["rank_rf"] = both.RF.rank(method="min", ascending=False)
    both["rank_cp"] = both.Chemprop.rank(method="min", ascending=False)
    both["rank_gap"] = (both.rank_rf - both.rank_cp).abs()
    both["pIC50_gap"] = (both.RF - both.Chemprop).abs()
    fixed = both.loc[both[["hERG", "AMES", "DILI", "CYP3A4_Veith"]].lt(.5).all(axis=1)
                     & both.Solubility_AqSolDB.ge(-5)]
    historical = pd.concat([pd.read_csv(EXP / folder, usecols=["molecule_id", "scaffold"], keep_default_na=False)
                            for folder in ("docking_8wfj_expanded/ranking.csv",
                                           "docking_8wfj_rank_sensitivity/candidate_scores.csv")], ignore_index=True)
    prior = set(historical.molecule_id)
    prior_scaffolds, panel_scaffolds = set(historical.scaffold), set(panel.scaffold)
    undocked = fixed.loc[~fixed.molecule_id.isin(prior)]
    replay = undocked.sort_values("rank_gap", ascending=False, kind="stable").drop_duplicates("scaffold")
    replay = replay.head(len(panel)).reset_index(drop=True)
    numbers = ["RF", "Chemprop", "rank_rf", "rank_cp", "rank_gap", "pIC50_gap", "nearest_train_similarity",
               "hERG", "AMES", "DILI", "CYP3A4_Veith", "Solubility_AqSolDB"]
    keys = ["molecule_id", "smiles", "scaffold"]
    if (len(prior) != 589 or len(set(panel.molecule_id) & prior)
            or (len(both), len(fixed), len(undocked), len(panel)) != tuple(
                selection[key] for key in ("pool", "admet_passed", "undocked", "selected"))
            or not replay[keys].equals(panel[keys])
            or not np.allclose(replay[numbers], panel[numbers], atol=1e-7, rtol=0)):
        raise ValueError("Selection replay differs from the supplied 40 rows or previously docked candidates.")
    return {"both_models_eligible": len(both), "fixed_admet_pass": len(fixed),
            "previously_docked_candidate_ids_checked": len(prior), "undocked": len(undocked),
            "previously_docked_scaffolds": len(prior_scaffolds), "selected_scaffolds": len(panel_scaffolds),
            "scaffolds_new_to_previous_candidates": len(panel_scaffolds - prior_scaffolds),
            "scaffolds_in_union": len(panel_scaffolds | prior_scaffolds),
            "candidate_overlap_with_prior_589": 0, "source_parent_table_sha256": digest(path)}


def read_first_coordinates(path):
    with path.open("rb") as handle:
        mol = next(Chem.ForwardSDMolSupplier(handle, sanitize=False, removeHs=False), None)
    if mol is None or mol.GetNumConformers() != 1:
        raise ValueError(f"Cannot read first pose from {path}")
    heavy = [atom.GetIdx() for atom in mol.GetAtoms() if atom.GetAtomicNum() > 1]
    positions = mol.GetConformer().GetPositions()[heavy]
    if not heavy or not np.isfinite(positions).all():
        raise ValueError(f"Missing or nonfinite heavy-atom coordinates in {path}")
    return positions


def verify_runs(inputs, protocol, geometry, manifest, errors):
    # Use the common archive reader for a complete cohort. On per-ID failure retain all
    # verifiable candidates and their evidence while explicitly identifying the affected ID.
    records = {r["id"]: r for r in manifest["jobs"]}
    ids = set(inputs.molecule_id)
    if (len(records) != len(manifest["jobs"]) or set(records) | set(errors) != ids
            or manifest["binary_sha256"] != protocol["binary_sha256"]
            or manifest["archive_protocol_sha256"] != PROTOCOL_SHA256
            or manifest["thread_env"] != protocol["thread_env"]):
        raise ValueError("Unexpected run identities, incomplete terminal accounting or incorrect GNINA settings.")
    for folder, suffix in (("logs", ".log"), ("poses", ".sdf")):
        found = {f.stem for f in (RUN / folder).glob(f"CHEMBL*{suffix}")}
        if found - ids:
            raise ValueError(f"Found outputs from outside the frozen candidate list in {folder}.")
    if not errors:
        try:
            return read_cohort(RUN, inputs, protocol, geometry), {}
        except (OSError, ValueError, KeyError, RuntimeError):
            pass
    rows, issues = [], dict(errors)
    for row in inputs.itertuples(index=False):
        mid = row.molecule_id
        if mid in issues:
            continue
        record = records[mid]
        ligand = RUN / row.sdf_file
        job = {"id": mid, "ligand": str(ligand), "receptor": str(RECEPTOR),
               "type": "search", "flags": protocol["flags"]}
        try:
            checked = evidence(job, RUN)
            if (record["exit_code"] != 0 or checked["ligand_sha256"] != row.sdf_sha256
                    or any(record[k] != value for k, value in checked.items())):
                raise ValueError("Input, settings, checksums or exit status differ from manifest.")
            modes = pose_scores(RUN, mid, ligand, geometry)
            if len(modes) != checked["sdf_records"]:
                raise ValueError("Inconsistent pose count.")
            rows.extend(modes)
        except (OSError, KeyError, RuntimeError, ValueError) as exc:
            issues[mid] = f"archive_quality_check: {exc}"
    return rows, issues


def contact_measurements(mid, top_pose, native, native_contacts, protein, residues, rules):
    xyz = read_first_coordinates(RUN / "poses" / f"{mid}.sdf")
    contacts, closest = pocket_contacts(xyz, protein, residues)
    shared = sorted(native_contacts & contacts)
    missed = []
    if len(shared) < rules["min_shared_native_residues"]:
        missed.append("shared_native_residues_below_minimum")
    if closest < rules["min_protein_ligand_heavy_distance_A"]:
        missed.append("closest_heavy_atom_distance_below_minimum")
    if top_pose["max_box_overrun_A"] > rules["max_box_overrun_A"]:
        missed.append("heavy_atom_box_overrun_above_maximum")
    return {"outcome": "misses" if missed else "meets", "reason": "|".join(missed),
            "shared_native_residues": len(shared), "native_residues_total": len(native_contacts),
            "shared_native_residue_ids": " ".join(f"{chain}/{aa}{n}{i}" for chain,n,i,aa in shared),
            "closest_protein_ligand_heavy_A": closest,
            "native_centroid_displacement_A": float(np.linalg.norm(xyz.mean(axis=0) - native.mean(axis=0)))}


def write_csv(frame, name):
    tmp = HERE / (name + ".tmp")
    frame.to_csv(tmp, index=False)
    tmp.replace(HERE / name)


def main():
    decision_path, source_path = HERE / "decision_protocol.json", HERE / "candidates.csv"
    plan, status = load(decision_path), load(RUN / "run_status.json")
    if status["stage"] not in {"complete", "failed"} or not status.get("finished_utc"):
        raise ValueError("Await a terminal run before adjudicating the complete frozen panel.")
    if datetime.fromisoformat(plan["recorded_utc"].replace("Z", "+00:00")) > datetime.fromisoformat(status["started_utc"]):
        raise ValueError("Decision plan was recorded after launch.")
    check_hash(decision_path, status["decision_protocol_sha256"])
    check_hash(source_path, plan["csv_sha256"])
    check_hash(source_path, status["source_candidates_sha256"])
    check_hash(HERE / "selection.json", status["source_selection_sha256"])
    check_hash(HERE / "selection.json", plan["selection_sha256"])
    panel = pd.read_csv(source_path)
    if (len(panel) != plan["planned_candidates"] or not panel.molecule_id.is_unique
            or not panel.scaffold.is_unique or panel.rank_rf.eq(panel.rank_cp).any()):
        raise ValueError("Invalid size, identifiers, scaffolds or tied model ranks in input.")
    selection_replay = audit_selection(panel, load(HERE / "selection.json"))
    protocol_path = EXP / "docking_8wfj/protocol.json"
    check_hash(protocol_path, PROTOCOL_SHA256)
    check_hash(protocol_path, plan["protocol_sha256"])
    protocol = load(protocol_path)
    check_hash(RECEPTOR, protocol["receptor_sha256"])
    native_path = EXP.parent / plan["native_sdf"]
    check_hash(native_path, plan["native_sha256"])
    rules, flags = plan["pocket_rule"], protocol["flags"]
    native = read_first_coordinates(native_path)
    protein, residues = receptor_heavy_atoms()
    native_contacts, _ = pocket_contacts(native, protein, residues)
    if len(native_contacts) != rules["native_contact_residues_expected"] or CONTACT_A != rules["heavy_atom_contact_max_A"]:
        raise ValueError("Reference pocket differs from the frozen operational definition.")
    geometry = {f"{key}_angstrom": [flags[flags.index(f"--{key}_{axis}") + 1] for axis in "xyz"]
                for key in ("center", "size")}
    geometry["num_modes"] = flags[flags.index("--num_modes") + 1]

    prep, manifest = load(RUN / "selection.json"), load(RUN / "gnina_runs.json")
    check_hash(RUN / "candidates.csv", status["prepared_candidates_sha256"])
    check_hash(RUN / "candidates.csv", prep["candidate_csv_sha256"])
    check_hash(RUN / "candidates.csv", manifest["candidate_csv_sha256"])
    for relative, expected in prep["source_sha256"].items():
        check_hash(EXP.parent / relative, expected)
    inputs = pd.read_csv(RUN / "candidates.csv")
    source_structures = panel.set_index("molecule_id").loc[inputs.molecule_id, "smiles"]
    if (not inputs.molecule_id.is_unique or inputs.smiles.tolist() != source_structures.tolist()
            or len(inputs) != prep["n_ready"]):
        raise ValueError("Prepared structures differ from the supplied ChEMBL inputs.")
    preparation_errors = {r["molecule_id"]: str(r) for r in prep["preparation_failures"]}
    if set(inputs.molecule_id) | set(preparation_errors) != set(panel.molecule_id):
        raise ValueError("At least one planned input is unaccounted for.")
    rows, errors = verify_runs(inputs, protocol, geometry, manifest, status.get("errors", {}))
    errors.update(preparation_errors)
    scores = pd.DataFrame(rows, columns=["molecule_id","mode","max_box_overrun_A","CNNscore","CNNaffinity","minimizedAffinity"])
    position = {mid: i for i, mid in enumerate(panel.molecule_id, 1)}
    scores["csv_position"] = scores.molecule_id.map(position)
    scores = scores.sort_values(["csv_position", "mode"])
    top = scores.loc[scores["mode"].eq(1)].set_index("molecule_id").drop(columns=["csv_position"])
    by_id = inputs.set_index("molecule_id")
    counts = scores.groupby("molecule_id").size()
    adjudicated = []
    for row in panel.itertuples(index=False):
        mid = row.molecule_id
        record = {"csv_position": position[mid], "molecule_id": mid,
                  "model_ranking_higher": "RF" if row.rank_rf < row.rank_cp else "Chemprop",
                  "n_verified_poses": int(counts.get(mid, 0))}
        if mid in by_id.index:
            record["unspecified_stereo_count"] = int(by_id.at[mid, "unspecified_stereo_count"])
        if mid not in errors:
            first = top.loc[mid].to_dict()
            record.update(first, mode=1)
            try:
                record.update(contact_measurements(mid, first, native, native_contacts, protein, residues, rules))
            except (OSError, ValueError, RuntimeError) as exc:
                errors[mid] = f"first_pose_quality_check: {exc}"
        if mid in errors:
            record.update(outcome="unassessable", reason=str(errors[mid]))
        adjudicated.append(record)
    results = pd.DataFrame(adjudicated).merge(panel, on="molecule_id", validate="one_to_one")
    groups = []
    for label, frame in (("all",results), *results.groupby("model_ranking_higher", sort=False)):
        totals = {outcome: int(frame.outcome.eq(outcome).sum()) for outcome in ("meets", "misses", "unassessable")}
        if sum(totals.values()) != len(frame):
            raise ValueError("Missing adjudication.")
        groups.append({"group": label, "planned": len(frame), **totals,
                       "meets_fraction_of_planned": totals["meets"] / len(frame)})
    write_csv(results, "candidate_scores.csv")
    write_csv(scores, "pose_scores.csv")
    write_csv(pd.DataFrame(groups), "group_results.csv")
    stats = {"status": "complete_with_unassessable" if errors else "complete", "selection_replay": selection_replay,
             "receptor": "8WFJ", "native_contact_count": len(native_contacts), "verified_poses": len(scores),
             "poses_outside_box_tolerance": int(scores.max_box_overrun_A.gt(rules["max_box_overrun_A"]).sum()),
             "groups": groups, "unassessable": errors,
             "geometric_misses": results.loc[results.outcome.eq("misses"), ["molecule_id", "reason"]].to_dict("records"),
             "decision_sha256": digest(decision_path), "source_csv_sha256": plan["csv_sha256"],
             "gnina_runs_sha256": digest(RUN / "gnina_runs.json"), "run_status_sha256": digest(RUN / "run_status.json"),
             "candidate_scores_sha256": digest(HERE / "candidate_scores.csv"),
             "pose_scores_sha256": digest(HERE / "pose_scores.csv"), "group_results_sha256": digest(HERE / "group_results.csv")}
    tmp = HERE / "summary.json.tmp"
    tmp.write_text(json.dumps(stats, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(HERE / "summary.json")
    print(pd.DataFrame(groups).to_string(index=False))


if __name__ == "__main__":
    main()
