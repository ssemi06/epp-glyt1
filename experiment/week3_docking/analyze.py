"""Evaluate GNINA poses against the prespecified redocking and same-assay controls."""

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem

from assess_pose import pose_rmsds

HERE = Path(__file__).resolve().parent


def pose_scores(run_dir, identifier, input_sdf, protocol):
    pose_file = run_dir / "poses" / (identifier + ".sdf")
    with input_sdf.open("rb") as stream:
        original, = Chem.ForwardSDMolSupplier(stream, sanitize=False, removeHs=False)
        elements = Counter(a.GetAtomicNum() for a in original.GetAtoms() if a.GetAtomicNum() > 1)
    center = np.asarray(protocol["center_angstrom"])
    half_size = np.asarray(protocol["size_angstrom"]) / 2
    rows = []
    with pose_file.open("rb") as stream:
        poses = Chem.ForwardSDMolSupplier(stream, sanitize=False, removeHs=False)
        for rank, mol in enumerate(poses, start=1):
            if mol is None:
                raise ValueError(f"Invalid pose {rank} in {pose_file}")
            heavy = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
            if Counter(a.GetAtomicNum() for a in heavy) != elements:
                raise ValueError(f"Heavy atom composition changed in {pose_file}, mode {rank}")
            xyz = mol.GetConformer().GetPositions()[[a.GetIdx() for a in heavy]]
            if not np.isfinite(xyz).all():
                raise ValueError(f"Nonfinite coordinates at {identifier} pose {rank}")
            row = {"molecule_id": identifier, "mode": rank}
            row["max_box_overrun_A"] = max(0.0, float((np.abs(xyz - center) - half_size).max()))
            for key in ("CNNscore", "CNNaffinity", "minimizedAffinity"):
                row[key] = float(mol.GetProp(key))
                if not np.isfinite(row[key]):
                    raise ValueError(f"Nonfinite {key} at {identifier} pose {rank}")
            rows.append(row)
    if not 1 <= len(rows) <= protocol["num_modes"]:
        raise ValueError(f"Unexpected number of poses in {pose_file}: {len(rows)}")
    if any(b["CNNscore"] > a["CNNscore"] + 1e-5 for a, b in zip(rows, rows[1:])):
        raise ValueError(f"GNINA poses in {pose_file.name} are not ranked by CNNscore")
    return rows


def main(run_dir=HERE):
    protocol = json.loads((HERE / "protocol.json").read_text(encoding="utf-8"))
    panel = pd.read_csv(HERE / "panels/panel.csv")
    if not panel.molecule_id.is_unique:
        raise ValueError("The docking panel must contain unique molecule IDs")
    ligands = [("iclepertin", "structure/iclepertin_input.sdf"), *zip(panel.molecule_id, panel.sdf_file)]
    modes = pd.DataFrame([row for ligand, path in ligands for row in pose_scores(run_dir, ligand, HERE / path, protocol)])
    redock = modes.molecule_id.eq("iclepertin")
    rmsds = pose_rmsds(HERE / "structure/iclepertin_native.sdf", run_dir / "poses/iclepertin.sdf")
    modes.loc[redock, "native_rmsd_A"] = rmsds
    best_idx = modes.loc[redock, "native_rmsd_A"].idxmin()
    top_rmsd = float(modes.loc[redock, "native_rmsd_A"].iloc[0])

    top = panel.merge(modes.loc[modes["mode"].eq(1) & ~redock].drop(columns=["native_rmsd_A", "mode"]),
                      on="molecule_id", validate="one_to_one")
    if len(top) != len(panel):
        raise ValueError("A panel member has no top pose")
    strong = top.loc[top.role.eq("strong")].set_index("molecule_id")
    weak = top.loc[top.role.eq("weak")].set_index("molecule_id")
    if len(strong) != 3 or len(weak) != 3 or top.loc[top.role.ne("candidate"), "assay_id"].nunique() != 1:
        raise ValueError("Expected a three-by-three comparison within a single measured assay")
    pairs = []
    for sid, s in strong.iterrows():
        for wid, w in weak.iterrows():
            delta = float(s.CNNaffinity - w.CNNaffinity)
            pairs.append({"strong_id": sid, "weak_id": wid, "matched_pair": s.control_pair == w.control_pair,
                          "strong_CNNaffinity": s.CNNaffinity, "weak_CNNaffinity": w.CNNaffinity,
                          "concordance": 1.0 if delta > 0 else (0.0 if delta < 0 else 0.5)})
    comparisons = pd.DataFrame(pairs)
    auc = float(comparisons.concordance.mean())
    summary = {
        "molecules_docked": len(ligands), "poses_retained": len(modes),
        "poses_outside_box_by_more_than_0_01_A": int(modes.max_box_overrun_A.gt(0.01).sum()),
        "redocking_top_pose_rmsd_A": top_rmsd, "redocking_best_rmsd_A": float(modes.at[best_idx, "native_rmsd_A"]),
        "redocking_best_mode": int(modes.at[best_idx, "mode"]),
        "redocking_pass": top_rmsd <= protocol["max_top_pose_rmsd_angstrom"],
        "control_auc": auc, "control_pass": auc >= protocol["min_control_auc"],
        "control_pairs": len(comparisons), "strong_above_weak": int(comparisons.concordance.eq(1).sum()),
        "tied": int(comparisons.concordance.eq(.5).sum()), "strong_below_weak": int(comparisons.concordance.eq(0).sum()),
        "structurally_matched_pairs_correct": int(comparisons.loc[comparisons.matched_pair, "concordance"].eq(1).sum()),
    }
    summary["both_gates_pass"] = bool(summary["redocking_pass"] and summary["control_pass"])
    modes.to_csv(run_dir / "pose_scores.csv", index=False)
    top.to_csv(run_dir / "top_poses.csv", index=False)
    comparisons.to_csv(run_dir / "control_pairs.csv", index=False)
    (run_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=HERE, help="Directory with the GNINA poses/ subdirectory.")
    main(parser.parse_args().run_dir)
