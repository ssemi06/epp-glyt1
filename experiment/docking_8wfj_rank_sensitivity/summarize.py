"""Compare the first GNINA pose for every finalist of the four archived ranking rules."""

import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from docking_8wfj_expanded.summarize import PROTOCOL_SHA256, RECEPTOR, digest, read_cohort

AUDIT = EXP / "selection_audit"
OLD = EXP / "docking_8wfj_admet_finalists"
METHODS = {
    "fixed_RF": "rank_RF_RF_fixed",
    "median_RF": "rank_RF_RF_RF_median",
    "fixed_Chemprop": "rank_RF_Chemprop_fixed",
    "median_Chemprop": "rank_RF_Chemprop_RF_median",
}


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def main():
    parents = pd.read_csv(AUDIT / "whole_library_model_comparison/parents.csv.gz").set_index(
        "molecule_id", verify_integrity=True)
    source = pd.read_csv(AUDIT / "priority_sensitivity.csv")
    methods = source.loc[source.min_nearest_train_similarity.eq(0.30)]
    if len(methods) != 4:
        raise ValueError("Expected four ranking rules for the baseline similarity gate.")
    columns = ["smiles", "RF", "Chemprop", *METHODS.values()]
    selected = set()
    for rule in methods.itertuples(index=False):
        rank_col = METHODS[f"{rule.admet_rule}_{rule.ranking_model}"]
        top = parents.loc[parents[rank_col].between(1, 3)].sort_values(rank_col)
        if list(top.index) != [rule.top1, rule.top2, rule.top3]:
            raise ValueError(f"The archived ranking tables disagree for {rank_col}.")
        selected.update(top.index)
    finalists = parents.loc[sorted(selected), columns].copy()
    finalists = finalists.rename(columns={v: k + "_rank" for k, v in METHODS.items()})
    preparation = load_json(HERE / "selection.json")
    for relative, expected_hash in preparation["source_sha256"].items():
        if digest(EXP.parent / relative) != expected_hash:
            raise ValueError(f"Frozen selection source has changed: {relative}.")
    if digest(HERE / "membership.csv") != preparation["membership_csv_sha256"]:
        raise ValueError("Ranking membership differs from the prepared input.")

    protocol_path = EXP / "docking_8wfj/protocol.json"
    protocol = load_json(protocol_path)
    if digest(protocol_path) != PROTOCOL_SHA256 or digest(RECEPTOR) != protocol["receptor_sha256"]:
        raise ValueError("Reference protocol or structural input has changed.")
    flags = protocol["flags"]
    geometry = {f"{key}_angstrom": [flags[flags.index(f"--{key}_{axis}") + 1] for axis in "xyz"]
                for key in ("center", "size")}
    geometry["num_modes"] = flags[flags.index("--num_modes") + 1]

    reference_ids = set(finalists.index[finalists.fixed_RF_rank.between(1, 3)])
    blocks = []
    input_features = []
    for folder, ids, context in ((HERE, selected - reference_ids, "new"),
                                 (OLD, reference_ids, "previous_fixed_RF")):
        selection = load_json(folder / "selection.json")
        inputs = pd.read_csv(folder / "candidates.csv").set_index("molecule_id", verify_integrity=True)
        if (selection["candidate_csv_sha256"] != digest(folder / "candidates.csv")
                or set(inputs.index) != ids or not inputs.smiles.sort_index().equals(
                    finalists.loc[sorted(ids), "smiles"])):
            raise ValueError(f"Input list or parent structures differ in {folder.name}.")
        manifest = load_json(folder / "gnina_runs.json")
        if manifest["candidate_csv_sha256"] != selection["candidate_csv_sha256"]:
            raise ValueError(f"GNINA manifest and frozen inputs differ in {folder.name}.")
        input_features.append(inputs[["scaffold", "unspecified_stereo_count"]])
        modes = pd.DataFrame(read_cohort(folder, inputs.reset_index(), protocol, geometry))
        modes["run_source"] = context
        blocks.append(modes)
    all_modes = pd.concat(blocks, ignore_index=True)
    top_pose = all_modes.loc[all_modes["mode"].eq(1)].drop(columns="mode").set_index("molecule_id")
    decisions = pd.read_csv(AUDIT / "admet_scenario_decisions.csv.gz", keep_default_na=False
                            ).set_index("molecule_id", verify_integrity=True)
    endpoints = decisions.loc[finalists.index, ["fixed_failed_endpoints", "median_failed_endpoints"]]
    scores = (finalists.join(pd.concat(input_features), validate="one_to_one")
              .join(endpoints, validate="one_to_one").join(top_pose, validate="one_to_one"))
    scores["n_modes"] = all_modes.groupby("molecule_id").size()
    if (len(selected) != 10 or len(top_pose) != len(selected) or scores.n_modes.isna().any()
            or scores[["CNNscore", "CNNaffinity", "minimizedAffinity"]].isna().any().any()):
        raise ValueError("Expected ten scored parents with one representative pose per parent.")
    scores = scores.sort_values(["CNNaffinity", "molecule_id"], ascending=[False, True])
    for name, frame in (("candidate_scores.csv", scores.reset_index()),
                        ("pose_scores.csv", all_modes.sort_values(["molecule_id", "mode"]))):
        tmp = HERE / (name + ".tmp")
        frame.to_csv(tmp, index=False)
        tmp.replace(HERE / name)
    summary = {
        "status": "complete", "receptor": "8WFJ", "release": protocol["release"],
        "new_ligands": len(selected - reference_ids), "reused_ligands": len(reference_ids),
        "new_poses": len(blocks[0]), "reused_poses": len(blocks[1]),
        "unique_scaffolds": int(scores.scaffold.nunique()),
        "ligands_with_unspecified_source_stereo": list(scores.index[scores.unspecified_stereo_count.gt(0)]),
        "poses_outside_box_by_more_than_0_01_A": int(all_modes.max_box_overrun_A.gt(0.01).sum()),
        "representative_pose": "First pose in original CNNscore order; compare its CNNaffinity.",
        "functional_reference_AUROC": load_json(EXP / "docking_8wfj/summary.json")["auc"],
        "protocol_sha256": PROTOCOL_SHA256,
        "ranking_rules_sha256": digest(AUDIT / "priority_sensitivity.csv"),
        "membership_sha256": preparation["membership_csv_sha256"],
        "admet_decisions_sha256": digest(AUDIT / "admet_scenario_decisions.csv.gz"),
        "new_run_manifest_sha256": digest(HERE / "gnina_runs.json"),
        "reused_run_manifest_sha256": digest(OLD / "gnina_runs.json"),
        "candidate_scores_sha256": digest(HERE / "candidate_scores.csv"),
        "pose_scores_sha256": digest(HERE / "pose_scores.csv"),
    }
    tmp = HERE / "summary.json.tmp"
    tmp.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    tmp.replace(HERE / "summary.json")
    print(scores[["run_source", "CNNaffinity", "CNNscore", "n_modes"]].to_string())


if __name__ == "__main__":
    main()
