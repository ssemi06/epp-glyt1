"""Verify the 67 global docking outputs, then rank pose 1 by full-precision CNNaffinity."""

import csv
import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from docking_8wfj.run_gnina import evidence
from week3_docking.analyze import pose_scores


def main():
    reference = json.loads((EXP / "docking_8wfj/protocol.json").read_text(encoding="utf-8"))
    flags = reference["flags"]
    receptor = EXP / "docking_validation_followup/second_structure/receptor.pdb"
    with (HERE / "candidates.csv").open(encoding="utf-8", newline="") as stream:
        candidates = list(csv.DictReader(stream))
    ids = {row["molecule_id"] for row in candidates}
    if len(candidates) != 67 or len(ids) != 67 or len({r["scaffold"] for r in candidates}) != 24:
        raise ValueError("The cohort must contain 67 unique candidates and 24 scaffolds.")
    for folder, suffix in (("poses", ".sdf"), ("logs", ".log")):
        present = {p.stem for p in (HERE / folder).glob("*" + suffix)}
        if present != ids:
            raise ValueError(f"{folder}: {len(ids - present)} missing and {len(present - ids)} unexpected.")
    geometry = {f"{key}_angstrom": [flags[flags.index(f"--{key}_{axis}") + 1] for axis in "xyz"]
                for key in ("center", "size")}
    geometry["num_modes"] = flags[flags.index("--num_modes") + 1]
    all_modes = []
    top = []
    for row in candidates:
        mid = row["molecule_id"]
        ligand = HERE / row["sdf_file"]
        job = {"id": mid, "ligand": str(ligand), "receptor": str(receptor), "type": "search", "flags": flags}
        verified = evidence(job, HERE)
        if (verified["ligand_sha256"] != row["sdf_sha256"]
                or verified["receptor_sha256"] != reference["receptor_sha256"]):
            raise ValueError(f"Inputs differ for {mid}")
        modes = pose_scores(HERE, mid, ligand, geometry)
        all_modes.extend(modes)
        top.append({"molecule_id": mid, "qualified_rank": int(row["qualified_rank"]),
                    "rf_pic50": float(row["rf_pic50"]), "scaffold": row["scaffold"],
                    "week1_positions": row["week1_positions"], "n_modes": len(modes),
                    **{k: modes[0][k] for k in ("CNNaffinity", "CNNscore", "minimizedAffinity", "max_box_overrun_A")}})

    ranked = pd.DataFrame(top).sort_values(["CNNaffinity", "qualified_rank"], ascending=[False, True])
    ranked.insert(0, "docking_rank", ranked["CNNaffinity"].rank(method="min", ascending=False).astype(int))
    modes = pd.DataFrame(all_modes)
    controls = json.loads((EXP / "docking_8wfj/summary.json").read_text(encoding="utf-8"))
    for name, frame in (("ranking", ranked), ("pose_scores", modes)):
        tmp = HERE / f"{name}.csv.tmp"
        frame.to_csv(tmp, index=False)
        tmp.replace(HERE / f"{name}.csv")
    summary = {
        "receptor": "8WFJ", "engine": "GNINA v1.1", "ligands": len(ranked),
        "scaffolds": ranked.scaffold.nunique(), "poses": len(modes),
        "rank_by": "Descending CNNaffinity of the first pose in GNINA's CNNscore-ranked output.",
        "poses_outside_box_by_more_than_0_01_A": int(modes.max_box_overrun_A.gt(.01).sum()),
        "top_poses_outside_box_by_more_than_0_01_A": int(ranked.max_box_overrun_A.gt(.01).sum()),
        "reference_control_AUROC": controls["auc"], "reference_matched_wins_out_of_2": controls["matched_wins"],
        "ranking_sha256": hashlib.sha256((HERE / "ranking.csv").read_bytes()).hexdigest(),
    }
    tmp = HERE / "summary.json.tmp"
    tmp.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    tmp.replace(HERE / "summary.json")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
