"""Replay structural validation and decide which downstream GlyT1 jobs are justified."""

import argparse
import json
import math
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "week3_docking"
sys.path.insert(0, str(PREVIOUS))
from assess_pose import pose_rmsds
from second_structure.assess import alx_pose_rmsds


def scores(path):
    with path.open("rb") as stream:
        result = []
        for mode, mol in enumerate(Chem.ForwardSDMolSupplier(stream, sanitize=False, removeHs=False), start=1):
            if mol is None:
                raise ValueError(f"Unreadable pose {mode} in {path}")
            score, affinity = (float(mol.GetProp(k)) for k in ("CNNscore", "CNNaffinity"))
            if not all(map(math.isfinite, (score, affinity))):
                raise ValueError(f"Missing CNN result at {path}, mode {mode}")
            result.append({"mode": mode, "CNNscore": score, "CNNaffinity": affinity})
    if not result or any(b["CNNscore"] > a["CNNscore"] + 1e-6 for a, b in zip(result, result[1:])):
        raise ValueError(f"Empty or incorrectly ranked GNINA output in {path}")
    return result


def structural_validation(folder, threshold):
    cases = [
        ("9j8d_iclepertin", PREVIOUS / "structure/iclepertin_native.sdf", pose_rmsds),
        ("8wfj_alx5407", HERE / "second_structure/alx5407_native.sdf", alx_pose_rmsds),
    ]
    modes, summaries = [], []
    for job, native, rmsd_function in cases:
        poses = folder / "poses" / f"{job}.sdf"
        rmsds = rmsd_function(native, poses)
        for row, rmsd in zip(scores(poses), rmsds, strict=True):
            if not math.isfinite(rmsd):
                raise ValueError(f"Missing RMSD for {job}")
            modes.append({"job": job, **row, "rmsd_A": rmsd})
        best = min(rmsds)
        summaries.append({"job": job, "n_modes": len(rmsds), "top_rmsd_A": rmsds[0],
                          "best_rmsd_A": best, "best_mode": rmsds.index(best) + 1,
                          "modes_within_2A": sum(r <= threshold for r in rmsds), "top_pose_pass": rmsds[0] <= threshold})
    return pd.DataFrame(modes), pd.DataFrame(summaries)


def fixed_pose_check(folder):
    frame = pd.read_csv(folder / "diagnostics/engine_fixed_scores.csv")
    old = pd.read_csv(PREVIOUS / "pose_scores.csv").query("molecule_id == 'iclepertin'").copy()
    old["pose"] = old["mode"].map(lambda rank: f"archived_mode_{rank}")
    old = old.rename(columns={"CNNscore": "original_CNNscore", "CNNaffinity": "original_CNNaffinity"})
    if not frame.pose.is_unique or set(frame.pose) != {"native_9J8D", *old.pose}:
        raise ValueError("Fixed scores must cover one native and every original pose")
    if not frame[["CNNscore", "CNNaffinity"]].map(math.isfinite).all().all():
        raise ValueError("Nonfinite fixed-geometry score")
    if not (frame.heavy_atoms.eq(34) & frame.max_coordinate_delta_A.le(0.001)).all():
        raise ValueError("A fixed iclepertin conformer lost atoms or moved beyond SDF coordinate precision")
    result = frame.merge(old[["pose", "original_CNNscore", "original_CNNaffinity", "native_rmsd_A"]],
                         how="left", on="pose", validate="one_to_one")
    result.loc[result.pose.eq("native_9J8D"), "native_rmsd_A"] = 0.0
    result["fixed_score_rank"] = result.CNNscore.rank(ascending=False, method="min").astype(int)
    result["abs_replay_difference_CNNscore"] = (result.CNNscore - result.original_CNNscore).abs()
    result["abs_replay_difference_CNNaffinity"] = (result.CNNaffinity - result.original_CNNaffinity).abs()
    return result


def downstream(folder, structural_pass, protocol):
    panel = pd.read_csv(HERE / "controls/panel.csv")
    if (panel.molecule_id.nunique() != 4 or len(panel) != 4 or
            set(zip(panel.role, panel.control_pair)) != {(r, i) for r in ("strong", "weak") for i in (1, 2)}):
        raise ValueError("Expected two distinct measured strong/weak control pairs")
    candidates = protocol["candidate_budget"]
    control_cols = ["molecule_id", "role", "control_pair"]
    planned = pd.concat([panel[control_cols],
                         pd.DataFrame({"molecule_id": candidates, "role": "candidate"})], ignore_index=True)
    planned["job"] = ["control_" + i for i in panel.molecule_id] + ["candidate_" + i for i in candidates]
    planned["docked"] = [(folder / "poses" / f"{job}.sdf").is_file() for job in planned.job]
    planned["CNNscore"] = float("nan")
    planned["CNNaffinity"] = float("nan")
    for index, row in planned.loc[planned.docked].iterrows():
        top = scores(folder / "poses" / f"{row.job}.sdf")[0]
        planned.loc[index, ["CNNscore", "CNNaffinity"]] = [top["CNNscore"], top["CNNaffinity"]]
    controls = planned.role.ne("candidate")
    measured = planned.loc[controls & planned.docked]
    functional_auc, matched_wins = None, None
    if not structural_pass:
        functional_status = "not_run_structural_gate_failed"
        if planned.docked.any():
            raise ValueError("Downstream poses found despite failed structural gate")
    elif len(measured) != len(panel):
        functional_status = "awaiting_controls"
    else:
        pairs = measured.pivot(index="control_pair", columns="role", values="CNNaffinity")
        comparison = [float(s > w) + 0.5 * (s == w) for s in pairs.strong for w in pairs.weak]
        functional_auc = sum(comparison) / len(comparison)
        matched_wins = int((pairs.strong > pairs.weak).sum())
        passed = functional_auc >= protocol["minimum_control_auc"] and matched_wins == protocol["required_matched_wins"]
        functional_status = "pass" if passed else "fail"
    if functional_status != "pass" and planned.loc[~controls, "docked"].any():
        raise ValueError("Candidate poses found before both gates passed")
    planned["decision"] = "gate_not_met"
    if structural_pass:
        planned.loc[controls, "decision"] = "eligible_to_dock"
    if functional_status == "pass":
        planned.loc[~controls, "decision"] = "eligible_to_dock"
    elif functional_status == "awaiting_controls":
        planned.loc[~controls, "decision"] = "awaiting_control_results"
    planned.loc[planned.docked, "decision"] = "completed"
    return planned, {"structural_pass": structural_pass, "functional_status": functional_status,
                     "control_auc": functional_auc, "matched_pairs_correct": matched_wins,
                     "new_control_dockings": len(measured), "new_candidate_dockings": int(planned.loc[~controls, "docked"].sum())}


def main(folder=HERE):
    protocol = json.loads((HERE / "protocol.json").read_text(encoding="utf-8"))
    modes, structure = structural_validation(folder, protocol["top_pose_max_rmsd_A"])
    fixed = fixed_pose_check(folder)
    decisions, summary = downstream(folder, bool(structure.top_pose_pass.all()), protocol)
    summary.update({"structural_redockings": len(structure), "fixed_geometry_evaluations": len(fixed),
                    "new_global_dockings": len(structure) + summary["new_control_dockings"] + summary["new_candidate_dockings"],
                    "native_9J8D_fixed_score_rank": int(fixed.loc[fixed.pose.eq("native_9J8D"), "fixed_score_rank"].iloc[0]),
                    "max_abs_archived_CNNscore_difference": float(fixed.abs_replay_difference_CNNscore.max()),
                    "max_abs_archived_CNNaffinity_difference": float(fixed.abs_replay_difference_CNNaffinity.max())})
    for name, table in [("pose_validation", modes), ("structural_summary", structure),
                        ("fixed_scores", fixed), ("decisions", decisions)]:
        table.to_csv(folder / f"{name}.csv", index=False)
    (folder / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(structure.to_string(index=False))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=HERE)
    main(parser.parse_args().run_dir)
