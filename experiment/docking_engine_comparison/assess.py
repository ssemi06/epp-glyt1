"""Assess the fixed 8WFJ F-2 panel from raw Vina and archived GNINA outputs."""

import argparse
import hashlib
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolAlign

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
F1 = EXP / "docking_8wfj"
ARCHIVE = EXP / "docking_validation_followup"
STRUCTURE = ARCHIVE / "second_structure"
NATIVE = "ALX-5407"

sys.path.insert(0, str(EXP))
from docking_8wfj.run_gnina import verify as verify_gnina
from docking_engine_comparison.run_vina import verify as verify_vina
from docking_validation_followup.second_structure.assess import alx_pose_rmsds, ligand_identity
from figures import BLUE, INK, OCHRE, TEAL, finish, plt, style
from week3_docking.assess_pose import read_poses


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def atom_records(lines):
    atoms = {}
    for line in lines:
        if line.startswith(("ATOM  ", "HETATM")):
            serial = int(line[6:11])
            require(serial not in atoms, f"Duplicate PDBQT atom serial {serial}")
            atoms[serial] = (line[77:].strip(), [float(line[i:i+8]) for i in (30, 38, 46)])
    require(atoms, "PDBQT pose has no atoms")
    return atoms


def vina_search(folder, job):
    paths = {k: folder / job[k]["path"] for k in ("pose", "log")}
    paths["ligand"] = HERE / job["ligand"]["path"]
    lines = paths["pose"].read_text().splitlines()
    start = [i for i, line in enumerate(lines) if line.startswith("MODEL ")]
    end = [i for i, line in enumerate(lines) if line.startswith("ENDMDL")]
    require(len(start) == len(end) and len(start) > 0, f"Incomplete models: {paths['pose']}")
    log = paths["log"].read_text(encoding="utf-8-sig")
    table = re.findall(r"^\s*(\d+)\s+(-?[\d.]+)\s+([\d.]+)\s+([\d.]+)\s*$", log, re.M)
    require(len(table) == len(start), f"Vina log and model counts differ: {job['id']}")
    template = atom_records(paths["ligand"].read_text().splitlines())
    records = []
    for mode, (i, j, values) in enumerate(zip(start, end, table), 1):
        require(i < j and int(lines[i].split()[1]) == mode == int(values[0]),
                f"Vina mode index differs: {job['id']} mode {mode}")
        scores, = [line.split()[3:] for line in lines[i+1:j] if line.startswith("REMARK VINA RESULT:")]
        scores = list(map(float, scores))
        # Vina stdout may use fewer decimal places than its 3-decimal PDBQT records.
        for raw, printed in zip(scores, values[1:], strict=True):
            digits = len(printed.partition(".")[2])
            # The PDBQT and stdout are separately rounded from the same score.
            tolerance = (0.001 + 10**(-digits)) / 2 + 1e-9
            require(math.isclose(raw, float(printed), rel_tol=0, abs_tol=tolerance),
                    f"Vina PDBQT and log differ for {job['id']} mode {mode}: {raw}, {printed}")
        atoms = atom_records(lines[i+1:j])
        require({s: a[0] for s, a in atoms.items()} == {s: a[0] for s, a in template.items()},
                f"Pose serials or PDBQT atom types differ from input: {job['id']}, mode {mode}")
        records.append((mode, scores[0], atoms))
    require(records[0][1] == min(r[1] for r in records), f"First Vina mode is not lowest: {job['id']}")
    return records, template


def native_pose_rows(records, template, mapping):
    with (STRUCTURE / "alx5407_input.sdf").open("rb") as stream:
        input_mol, = Chem.ForwardSDMolSupplier(stream, removeHs=False)
    reference_sdf = STRUCTURE / "alx5407_native.sdf"
    reference, = read_poses(reference_sdf)
    mapping = mapping.loc[mapping.molecule_id.eq(NATIVE) & ~mapping.element.isin(["H", "D"])]
    heavy = [a.GetIdx() for a in input_mol.GetAtoms() if a.GetAtomicNum() != 1]
    require(set(mapping.sdf_index) == set(heavy) and not mapping.pdbqt_serial.duplicated().any()
            and len(mapping) == len(heavy) == reference.GetNumHeavyAtoms(),
            "The native ligand atom map does not cover every heavy atom exactly once")
    xyz = input_mol.GetConformer().GetPositions()
    for row in mapping.itertuples(index=False):
        require(input_mol.GetAtomWithIdx(row.sdf_index).GetSymbol() == row.element and
                np.allclose(template[row.pdbqt_serial][1], xyz[row.sdf_index], rtol=0, atol=0.00055),
                f"ALX input atom map differs in element or position at PDBQT serial {row.pdbqt_serial}")
    base = Chem.RemoveHs(input_mol)
    expected = ligand_identity(reference)
    require(ligand_identity(base) == expected, "Input ALX chemical identity differs from reference")
    rows = []
    for mode, energy, atoms in records:
        pose = Chem.Mol(base)
        conf = pose.GetConformer()
        for row in mapping.itertuples(index=False):
            conf.SetAtomPosition(heavy.index(row.sdf_index), atoms[row.pdbqt_serial][1])
        Chem.AssignStereochemistryFrom3D(pose, replaceExistingTags=True)
        require(ligand_identity(pose) == expected, f"ALX stereochemistry differs at Vina mode {mode}")
        rmsd = rdMolAlign.CalcRMS(pose, reference, maxMatches=1000000, symmetrizeConjugatedTerminalGroups=True)
        rows.append({"engine": "vina", "mode": mode, "affinity_kcal_mol": energy, "rmsd_A": rmsd})
    gnina_sdf = ARCHIVE / "poses/8wfj_alx5407.sdf"
    for mode, (rmsd, pose) in enumerate(zip(alx_pose_rmsds(reference_sdf, gnina_sdf),
                                             read_poses(gnina_sdf), strict=True), 1):
        rows.append({"engine": "gnina", "mode": mode, "affinity_kcal_mol": pose.GetDoubleProp("minimizedAffinity"),
                     "rmsd_A": rmsd})
    return pd.DataFrame(rows)


def panel_scores(folder, jobs, controls):
    # Replay the F-1 verifier: archived log table and SDF fields for every mode,
    # input/pose/log hashes, mode counts, timing and the frozen F-1 protocol.
    verify_gnina(F1)
    recorded = pd.read_csv(F1 / "control_top_poses.csv").set_index("molecule_id")
    panel_file = ARCHIVE / "controls/panel.csv"
    panel = pd.read_csv(panel_file).rename(columns={"control_pair": "pair"}).set_index("molecule_id")
    rows = []
    for control in controls:
        key = control["molecule_id"]
        expected = panel.loc[key]
        for field in ("pair", "role", "ic50_nM"):
            require(expected[field] == control[field] == recorded.loc[key, field], f"{key} assay {field} differs")
        poses = read_poses(F1 / "poses" / f"{key}.sdf")
        scores = [p.GetDoubleProp("CNNscore") for p in poses]
        require(scores[0] == max(scores), f"{key} GNINA mode 1 lacks highest CNNscore")
        affinity = poses[0].GetDoubleProp("CNNaffinity")
        require(math.isclose(affinity, recorded.loc[key, "CNNaffinity"], rel_tol=0, abs_tol=1e-9),
                f"{key} GNINA mode 1 differs from archived affinity")
        modes, _ = vina_search(folder, jobs[key])
        rows.append({"molecule_id": key, "pair": int(expected.pair), "role": expected.role,
                     "ic50_nM": float(expected.ic50_nM), "pIC50": 9 - math.log10(expected.ic50_nM),
                     "vina_modes": len(modes), "vina_affinity_kcal_mol": modes[0][1],
                     "gnina_modes": len(poses), "gnina_CNNscore": scores[0], "gnina_CNNaffinity": affinity})
    frame = pd.DataFrame(rows).sort_values(["pair", "role"]).reset_index(drop=True)
    frame["measured_rank"] = frame.ic50_nM.rank(ascending=True, method="average")
    frame["vina_rank"] = frame.vina_affinity_kcal_mol.rank(ascending=True, method="average")
    frame["gnina_rank"] = frame.gnina_CNNaffinity.rank(ascending=False, method="average")
    frame["consensus_mean_rank"] = (frame.vina_rank + frame.gnina_rank) / 2
    frame["consensus_rank"] = frame.consensus_mean_rank.rank(ascending=True, method="average")
    return frame


def evaluate_methods(frame, auc_cutoff, required_wins):
    columns = {"vina": ("vina_affinity_kcal_mol", -1), "gnina": ("gnina_CNNaffinity", 1),
               "consensus": ("consensus_mean_rank", -1)}
    rows, methods = [], {}
    for method, (column, direction) in columns.items():
        pairs = []
        for strong in frame[frame.role.eq("strong")].itertuples():
            for weak in frame[frame.role.eq("weak")].itertuples():
                delta = direction * (getattr(strong, column) - getattr(weak, column))
                pairs.append({"method": method, "strong_id": strong.molecule_id, "weak_id": weak.molecule_id,
                              "matched_pair": strong.pair == weak.pair, "oriented_strong_minus_weak": delta,
                              "auc_credit": 1. if delta > 0 else 0. if delta < 0 else 0.5})
        require(len(pairs) == 4 and sum(p["matched_pair"] for p in pairs) == 2, "Expected 2 × 2 control panel")
        auc = sum(p["auc_credit"] for p in pairs) / len(pairs)
        wins = sum(p["matched_pair"] and p["auc_credit"] == 1 for p in pairs)
        correlation = frame.pIC50.corr(direction * frame[column], method="spearman")
        methods[method] = {"auc": auc, "matched_wins": wins, "matched_pairs": 2,
                           "score_ties": sum(p["auc_credit"] == .5 for p in pairs),
                           "spearman_pIC50": float(correlation) if pd.notna(correlation) else None,
                           "functional_pass": auc >= auc_cutoff and wins == required_wins}
        rows.extend(pairs)
    return pd.DataFrame(rows), methods


def plot(frame, poses, folder, cutoff):
    style()
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.2, 3.65), layout="constrained",
                                      gridspec_kw={"width_ratios": [1, 1.23]})
    for engine, label, color, marker in (("gnina", "GNINA", BLUE, "s"), ("vina", "Vina", TEAL, "o")):
        modes = poses.loc[poses.engine.eq(engine)]
        left.plot(modes["mode"], modes.rmsd_A, marker=marker, markersize=4, color=color,
                  linewidth=1.1, label=label)
        left.scatter([1], [modes.iloc[0].rmsd_A], color=color, marker=marker, s=48, edgecolors=INK, zorder=5)
    left.axhline(cutoff, ls="--", lw=1.1, color=OCHRE, label=f"{cutoff:g} Å cutoff")
    left.set(xlabel="Engine-reported pose rank", ylabel="Fixed-frame RMSD (Å)", ylim=(0, None))
    left.set_xticks(sorted(poses["mode"].unique()))
    left.legend(loc="upper center", bbox_to_anchor=(.5, -.17), ncol=3, fontsize=8, handlelength=1.3)
    left.grid(axis="y", alpha=.22)
    left.set_title("ALX-5407 redocking", loc="left", fontsize=12, weight="bold")
    ordered = frame.sort_values("ic50_nM")
    matrix = ordered[["measured_rank", "gnina_rank", "vina_rank", "consensus_rank"]].to_numpy()
    right.imshow(matrix, cmap="Blues_r", vmin=-.2, vmax=4.8, aspect="auto")
    for (i, j), value in np.ndenumerate(matrix):
        right.text(j, i, f"{value:g}", ha="center", va="center",
                   color="white" if value < 2 else INK, fontsize=11, weight="bold")
    right.set_xticks(range(4), ["Measured", "GNINA", "Vina", "Consensus"], fontsize=9)
    right.set_yticks(range(4), [f"{row.molecule_id}\n{row.ic50_nM:g} nM" for row in ordered.itertuples()],
                     fontsize=8)
    right.tick_params(length=0)
    right.set_xlabel("Rank 1 = strongest   ·   Ties share the average rank", fontsize=9)
    right.set_title("Four functional controls", loc="left", fontsize=12, weight="bold")
    fig.suptitle("8WFJ   |   Pose recovery and control ranking", x=.01, ha="left", fontsize=15, weight="bold")
    finish(fig, "comparison.png", folder)


def evaluate(folder):
    verify_vina(folder)
    f2 = read_json(HERE / "protocol.json")
    for entry in f2["prior_inputs"]:
        path = EXP.parent / entry["path"]
        require(hashlib.sha256(path.read_bytes()).hexdigest() == entry["sha256"],
                f"Prior evidence changed: {entry['path']}")
    plan = read_json(F1 / "protocol.json")
    controls = plan["controls"]
    require(f2["controls"] == [c["molecule_id"] for c in controls] and
            not f2["unmeasured_candidates"] and f2["native"]["id"] == NATIVE, "F-2 panel differs")
    manifest = read_json(folder / "engine_manifest.json")
    jobs = {j["id"]: j for j in manifest["jobs"]}
    require(len(jobs) == len(manifest["jobs"]) == 5 and
            set(jobs) == {NATIVE, *(r["molecule_id"] for r in controls)}, "Expected one native plus four controls")
    frame = panel_scores(folder, jobs, controls)
    matches = frame.pivot(index="pair", columns="role", values="molecule_id")[["strong", "weak"]]
    require(matches.values.tolist() == f2["criteria"]["pairs"], "Pair membership differs from frozen F-2")
    records, template = vina_search(folder, jobs[NATIVE])
    preparation = read_json(HERE / "preparation_manifest.json")
    map_path = HERE / "inputs/atom_map.tsv"
    require(hashlib.sha256(map_path.read_bytes()).hexdigest() == preparation["outputs_sha256"]["inputs/atom_map.tsv"],
            "Atom map SHA256 differs from preparation manifest")
    poses = native_pose_rows(records, template, pd.read_csv(map_path, sep="\t"))
    vina_poses = poses[poses.engine.eq("vina")]
    vina_top = float(vina_poses.iloc[0].rmsd_A)
    gnina_top = float(poses.loc[poses.engine.eq("gnina")].iloc[0].rmsd_A)
    archived = read_json(F1 / "summary.json")
    require(math.isclose(gnina_top, archived["archived_structural_top_rmsd_A"], abs_tol=1e-8),
            "GNINA reference RMSD differs from F-1")
    cutoff = plan["top_pose_max_rmsd_A"]
    auc_cutoff = plan["minimum_control_auc"]
    required_wins = plan["required_matched_wins"]
    comparisons, methods = evaluate_methods(frame, auc_cutoff, required_wins)
    require(methods["gnina"]["auc"] == archived["auc"] and methods["gnina"]["matched_wins"] == archived["matched_wins"],
            "Raw GNINA ranking differs from the F-1 assessment")
    best = vina_poses.loc[vina_poses.rmsd_A.idxmin()]
    between = frame.vina_rank.corr(frame.gnina_rank, method="spearman")
    structural = {"cutoff_A": cutoff, "vina_top_rmsd_A": vina_top, "vina_best_rmsd_A": float(best.rmsd_A),
                  "vina_best_mode": int(best["mode"]), "vina_pass": vina_top <= cutoff,
                  "gnina_top_rmsd_A": gnina_top, "gnina_pass": gnina_top <= cutoff}
    summary = {"receptor": "8WFJ", "native_id": NATIVE, "control_count": len(frame), "candidate_docked": 0,
               "control_pose_count": int(frame.vina_modes.sum()), "native_pose_count": len(records),
               "minimum_control_auc": auc_cutoff, "required_matched_wins": required_wins,
               "structural": structural, "methods": methods,
               "between_engine_spearman": float(between) if pd.notna(between) else None,
               "vina_joint_pass": structural["vina_pass"] and methods["vina"]["functional_pass"],
               "consensus_joint_pass": (structural["vina_pass"] and structural["gnina_pass"] and
                                        methods["consensus"]["functional_pass"])}
    frame.to_csv(folder / "control_scores.csv", index=False)
    comparisons.to_csv(folder / "comparisons.csv", index=False)
    pd.DataFrame.from_dict(methods, orient="index").to_csv(folder / "metrics.csv", index_label="method")
    poses.to_csv(folder / "pose_validation.csv", index=False)
    plot(frame, poses, folder, cutoff)
    (folder / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=HERE)
    print(json.dumps(evaluate(parser.parse_args().run_dir), indent=2, allow_nan=False))
