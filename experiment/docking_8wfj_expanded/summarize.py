"""Validate both GNINA cohorts against the selected panel and rank their first poses together."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
ORIGINAL = EXP / "docking_8wfj_67"
PANEL = EXP / "docking_selection_design/recommended_panel.csv"
RECEPTOR = EXP / "docking_validation_followup/second_structure/receptor.pdb"
sys.path.insert(0, str(EXP))
from docking_8wfj.run_gnina import PROTOCOL_SHA256, evidence
from week3_docking.analyze import pose_scores


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_cohort(directory, expected, protocol, geometry):
    inputs = pd.read_csv(directory / "candidates.csv", keep_default_na=False)
    manifest = json.loads((directory / "gnina_runs.json").read_text(encoding="utf-8"))
    records = {record["id"]: record for record in manifest["jobs"]}
    expected_ids = set(expected.molecule_id)
    if not (inputs.molecule_id.is_unique and set(inputs.molecule_id) == set(records) == expected_ids
            and len(records) == len(manifest["jobs"])):
        raise ValueError(f"Incomplete or duplicate IDs in {directory.name}")
    if (manifest["binary_sha256"] != protocol["binary_sha256"]
            or manifest["archive_protocol_sha256"] != PROTOCOL_SHA256
            or manifest["thread_env"] != protocol["thread_env"]):
        raise ValueError(f"Engine or configuration mismatch in {directory.name}")
    for folder, suffix in (("poses", ".sdf"), ("logs", ".log")):
        actual = {p.stem for p in (directory / folder).glob("CHEMBL*" + suffix)}
        if expected_ids != actual:
            raise ValueError(f"Unexpected files in {directory.name}/{folder}")
    results = []
    for row in inputs.itertuples(index=False):
        mid = row.molecule_id
        ligand = directory / row.sdf_file
        job = {"id": mid, "ligand": str(ligand), "receptor": str(RECEPTOR),
               "type": "search", "flags": protocol["flags"]}
        checked = evidence(job, directory)
        record = records[mid]
        if (record["exit_code"] != 0 or any(record[k] != v for k, v in checked.items())
                or checked["ligand_sha256"] != row.sdf_sha256):
            raise ValueError(f"Evidence mismatch for {mid}")
        scores = pose_scores(directory, mid, ligand, geometry)
        if len(scores) != checked["sdf_records"]:
            raise ValueError(f"Different pose counts for {mid}")
        results.extend(scores)
    return results


def main(with_replacement=False):
    protocol_file = EXP / "docking_8wfj/protocol.json"
    protocol = json.loads(protocol_file.read_text(encoding="utf-8"))
    if digest(protocol_file) != PROTOCOL_SHA256 or digest(RECEPTOR) != protocol["receptor_sha256"]:
        raise ValueError("8WFJ receptor or protocol has changed.")
    selection = json.loads((HERE / "selection.json").read_text(encoding="utf-8"))
    if (digest(HERE / "candidates.csv") != selection["candidate_csv_sha256"]
            or digest(PANEL) != selection["recommended_panel_sha256"]
            or digest(ORIGINAL / "candidates.csv") != selection["previous_candidates_sha256"]):
        raise ValueError("Prepared or selected candidate file has changed.")
    panel = pd.read_csv(PANEL)
    archived = panel.docking_status.eq("already_docked")
    if (not panel.molecule_id.is_unique or set(panel.docking_status) != {"already_docked", "proposed_new"}
            or len(panel) != selection["n_total"] or (~archived).sum() != selection["n_new"]
            or (len(panel), int(archived.sum()), panel.scaffold.nunique()) != (579, 67, 536)):
        raise ValueError("Expected 579 candidates, including the original 67 and 536 scaffolds.")
    prepared_ids = set(pd.read_csv(HERE / "candidates.csv").molecule_id)
    requested_ids = set(panel.loc[~archived, "molecule_id"])
    missing = requested_ids - prepared_ids
    if prepared_ids - requested_ids or len(prepared_ids) != selection.get("n_ready", selection["n_new"]):
        raise ValueError("Input IDs disagree with the authorized expansion panel.")
    if missing:
        resolution = json.loads((HERE / "preparation_resolution.json").read_text(encoding="utf-8"))
        if resolution.get("final") is not True or set(resolution["unavailable_ids"]) != missing:
            raise ValueError("A planned input is still outstanding.")
    flags = protocol["flags"]
    geometry = {f"{key}_angstrom": [flags[flags.index(f"--{key}_{axis}") + 1] for axis in "xyz"]
                for key in ("center", "size")}
    geometry["num_modes"] = flags[flags.index("--num_modes") + 1]
    scores = (read_cohort(ORIGINAL, panel.loc[archived], protocol, geometry)
              + read_cohort(HERE, panel.loc[panel.molecule_id.isin(prepared_ids)], protocol, geometry))
    panel = panel.rename(columns={"docking_status": "source_cohort",
                                 "predicted_pIC50": "rf_pic50"})
    panel["source_cohort"] = panel.source_cohort.map({"already_docked": "original_67", "proposed_new": "expansion_512"})
    planned_size = len(panel)
    replacement_ids = []
    if with_replacement:
        repl = HERE / "replacement"
        proposal = json.loads((HERE / "backup_proposal.json").read_text(encoding="utf-8"))
        preparation = json.loads((repl / "selection.json").read_text(encoding="utf-8"))
        row, = pd.read_csv(repl / "candidates.csv").to_dict("records")
        mid = row["molecule_id"]
        if (missing != {proposal["unusable_id"]} or mid != proposal["backup_id"]
                or mid in set(panel.molecule_id) or row["smiles"] != proposal["smiles"]
                or digest(repl / "candidates.csv") != preparation["candidate_csv_sha256"]):
            raise ValueError("Replacement disagrees with the documented failed input or spare selection.")
        new_row = {"panel_position": int(panel.loc[panel.molecule_id.isin(missing), "panel_position"].iloc[0]),
                   "source_cohort": "replacement", "molecule_id": mid, "smiles": row["smiles"],
                   "scaffold": row["scaffold"], "rf_pic50": row["rf_pic50"], "qualified_rank": row["qualified_rank"],
                   "newly_represented_at_0_50": proposal["newly_covered_parents"]}
        replacement_panel = pd.DataFrame([new_row])
        scores.extend(read_cohort(repl, replacement_panel, protocol, geometry))
        panel = pd.concat([panel, replacement_panel], ignore_index=True)
        replacement_ids.append(mid)
    modes = pd.DataFrame(scores)
    representative = modes.loc[modes["mode"].eq(1)].drop(columns="mode")
    ranking = panel.merge(representative, on="molecule_id", validate="one_to_one")
    ranking["n_modes"] = ranking.molecule_id.map(modes.groupby("molecule_id").size())
    if len(ranking) != len(panel) - len(missing):
        raise ValueError("Some candidates lack a representative pose.")
    if with_replacement and (len(ranking), ranking.scaffold.nunique()) != (579, 536):
        raise ValueError("Replacement cohort failed the size or scaffold check")
    ranking = ranking.sort_values(["CNNaffinity", "qualified_rank"], ascending=[False, True])
    ranking.insert(0, "docking_rank", ranking.CNNaffinity.rank(method="min", ascending=False).astype(int))
    audit = panel.merge(ranking[["molecule_id", "docking_rank", "n_modes"]], how="left",
                        on="molecule_id", validate="one_to_one")
    audit["outcome"] = "verified"
    audit.loc[audit.molecule_id.isin(missing), "outcome"] = "input_geometry_failed"
    for name, frame in (("ranking", ranking), ("pose_scores", modes), ("docking_audit", audit)):
        temp = HERE / f"{name}.csv.tmp"
        frame.to_csv(temp, index=False)
        temp.replace(HERE / f"{name}.csv")
    controls = json.loads((EXP / "docking_8wfj/summary.json").read_text(encoding="utf-8"))
    summary = {
        "receptor": "8WFJ", "engine": protocol["release"], "ligands": len(ranking),
        "status": ("complete_with_replacement" if with_replacement else
                   "complete_with_input_failure" if missing else "complete"),
        "planned_ligands": planned_size, "audit_ligands": len(audit), "original_ligands": int(archived.sum()),
        "new_requested": len(requested_ids), "new_ligands": len(prepared_ids) + len(replacement_ids),
        "unavailable_ids": sorted(missing), "replacement_ids": replacement_ids,
        "scaffolds": int(ranking.scaffold.nunique()), "poses": len(modes),
        "rank_by": "Full-precision CNNaffinity of the first pose in GNINA CNNscore order, descending.",
        "poses_outside_box_by_more_than_0_01_A": int(modes.max_box_overrun_A.gt(.01).sum()),
        "top_poses_outside_box_by_more_than_0_01_A": int(ranking.max_box_overrun_A.gt(.01).sum()),
        "reference_control_AUROC": controls["auc"], "reference_matched_wins_out_of_2": controls["matched_wins"],
        "panel_sha256": digest(PANEL), "ranking_sha256": digest(HERE / "ranking.csv"),
    }
    temp = HERE / "summary.json.tmp"
    temp.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    temp.replace(HERE / "summary.json")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--with-replacement", action="store_true")
    main(parser.parse_args().with_replacement)
