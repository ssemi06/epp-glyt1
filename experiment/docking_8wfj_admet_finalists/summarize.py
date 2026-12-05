"""Verify the three fixed-ADMET finalists and collect their 8WFJ GNINA poses."""

import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parent
sys.path.insert(0, str(EXPERIMENT))
from docking_8wfj_expanded.summarize import PROTOCOL_SHA256, RECEPTOR, digest, read_cohort


def main():
    source = EXPERIMENT / "selection_audit/finalist_decisions.csv"
    selection = json.loads((HERE / "selection.json").read_text(encoding="utf-8"))
    if (digest(source) != selection["source_decisions_sha256"]
            or digest(HERE / "candidates.csv") != selection["candidate_csv_sha256"]):
        raise ValueError("Finalist nominations or their prepared input list changed after preparation.")
    finalists = pd.read_csv(source).query("scenario == 'fixed'").sort_values("panel_rank")
    if list(finalists.panel_rank) != [1, 2, 3] or not finalists.molecule_id.is_unique:
        raise ValueError("Expected three uniquely ranked fixed-ADMET finalists.")

    candidates = pd.read_csv(HERE / "candidates.csv")
    paired = finalists.merge(candidates[["molecule_id", "smiles"]], on="molecule_id",
                             suffixes=("_source", "_input"), validate="one_to_one")
    if len(paired) != 3 or not paired.smiles_source.equals(paired.smiles_input):
        raise ValueError("Input IDs or stereochemical SMILES differ from the nominated finalists.")

    protocol_file = EXPERIMENT / "docking_8wfj/protocol.json"
    protocol = json.loads(protocol_file.read_text(encoding="utf-8"))
    if digest(protocol_file) != PROTOCOL_SHA256 or digest(RECEPTOR) != protocol["receptor_sha256"]:
        raise ValueError("8WFJ receptor or protocol differs from the validated reference run.")
    flags = protocol["flags"]
    geometry = {f"{key}_angstrom": [flags[flags.index(f"--{key}_{axis}") + 1] for axis in "xyz"]
                for key in ("center", "size")}
    geometry["num_modes"] = flags[flags.index("--num_modes") + 1]
    modes = pd.DataFrame(read_cohort(HERE, finalists, protocol, geometry))
    modes = modes.merge(finalists[["molecule_id", "panel_rank"]], on="molecule_id", validate="many_to_one")
    modes = modes.sort_values(["panel_rank", "mode"]).drop(columns="panel_rank")
    representative = modes.loc[modes["mode"].eq(1)].drop(columns="mode")
    results = finalists[["panel_rank", "molecule_id", "qualified_rank", "predicted_pIC50"]].merge(
        representative, on="molecule_id", validate="one_to_one"
    ).rename(columns={"panel_rank": "fixed_ADMET_rank", "predicted_pIC50": "RF_pIC50"})
    results["n_modes"] = results.molecule_id.map(modes.groupby("molecule_id").size())

    for filename, frame in (("pose_scores.csv", modes), ("candidate_scores.csv", results)):
        tmp = HERE / (filename + ".tmp")
        frame.to_csv(tmp, index=False)
        tmp.replace(HERE / filename)

    controls = json.loads((EXPERIMENT / "docking_8wfj/summary.json").read_text(encoding="utf-8"))
    summary = {
        "status": "complete",
        "receptor": "8WFJ",
        "engine": protocol["release"],
        "ligands": len(results),
        "poses": len(modes),
        "poses_outside_box_by_more_than_0_01_A": int((modes.max_box_overrun_A > 0.01).sum()),
        "representative_pose": "First pose in GNINA CNNscore order; full-precision CNNaffinity for comparison.",
        "control_AUROC": controls["auc"],
        "native_redocking_RMSD_A": controls["archived_structural_top_rmsd_A"],
        "finalists_source_sha256": digest(source),
        "protocol_sha256": digest(protocol_file),
        "verified_run_manifest_sha256": digest(HERE / "gnina_runs.json"),
        "candidate_scores_sha256": digest(HERE / "candidate_scores.csv"),
        "pose_scores_sha256": digest(HERE / "pose_scores.csv"),
    }
    tmp = HERE / "summary.json.tmp"
    tmp.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp.replace(HERE / "summary.json")
    print(results.to_string(index=False))


if __name__ == "__main__":
    main()
