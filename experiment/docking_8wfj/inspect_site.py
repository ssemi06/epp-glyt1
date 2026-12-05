"""Replay ALX-5407 pose recovery and compare 8WFJ top poses to the observed pocket."""

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from docking_validation_followup.second_structure.assess import alx_pose_rmsds
from week3_docking.assess_pose import read_poses

ARCHIVE = HERE.parent / "docking_validation_followup"
STRUCTURE = ARCHIVE / "second_structure"
CONTACT_A = 4.0


def receptor_heavy_atoms():
    coordinates, residues = [], []
    for line in (STRUCTURE / "receptor.pdb").read_text().splitlines():
        if line.startswith("ATOM  ") and line[76:78].strip() not in {"H", "D"}:
            coordinates.append([float(line[i:i + 8]) for i in (30, 38, 46)])
            residues.append((line[21], int(line[22:26]), line[26].strip(), line[17:20].strip()))
    return np.array(coordinates), residues


def pocket_contacts(ligand, protein, residues):
    distances = cdist(ligand, protein)
    close_atoms = np.flatnonzero(distances.min(axis=0) <= CONTACT_A)
    return {residues[i] for i in close_atoms}, float(distances.min())


def measure(run_dir):
    protocol = json.loads((HERE / "protocol.json").read_text())
    summary = json.loads((run_dir / "summary.json").read_text())
    if summary["control_docked"] != len(protocol["controls"]):
        raise ValueError("The complete control panel is required.")
    native_sdf = STRUCTURE / "alx5407_native.sdf"
    archived_sdf = ARCHIVE / "poses" / "8wfj_alx5407.sdf"
    rmsds = alx_pose_rmsds(native_sdf, archived_sdf)
    if not math.isclose(rmsds[0], summary["archived_structural_top_rmsd_A"], abs_tol=1e-8):
        raise ValueError("Archived RMSD differs from the receptor-frame SDF calculation.")

    native, = read_poses(native_sdf)
    native_xyz = native.GetConformer().GetPositions()
    protein, residues = receptor_heavy_atoms()
    reference, _ = pocket_contacts(native_xyz, protein, residues)
    rows = []

    def record(group, molecule_id, positions, pose_count=None, graph_matches=None):
        contacts, closest = pocket_contacts(positions, protein, residues)
        common = sorted(reference & contacts)
        rows.append({
            "group": group,
            "molecule_id": molecule_id,
            "ligand_heavy_atoms": len(positions),
            "pocket_residues_4A": len(contacts),
            "native_pocket_residues_4A": len(reference),
            "shared_residues_4A": len(common),
            "shared_residue_ids": " ".join(f"{c}/{aa}{n}{i}" for c, n, i, aa in common),
            "heavy_atom_centroid_distance_to_native_A": float(np.linalg.norm(
                positions.mean(axis=0) - native_xyz.mean(axis=0))),
            "closest_protein_heavy_atom_A": closest,
            "poses_checked_against_ligand_input": pose_count,
            "poses_matching_input_heavy_graph_without_stereo": graph_matches,
        })

    record("experimental_reference", "ALX-5407", native_xyz)
    record("archived_redocking", "ALX-5407", read_poses(archived_sdf)[0].GetConformer().GetPositions())
    ligands = [("control", row["molecule_id"]) for row in protocol["controls"]]
    ligands += [("candidate", molecule_id) for molecule_id in summary["candidate_ids_docked"]]
    for group, molecule_id in ligands:
        filename = f"{molecule_id}.sdf"
        input_dir = ARCHIVE / "controls" if group == "control" else HERE.parent / "week3_docking/panels"
        input_mol, = read_poses(input_dir / filename)
        poses = read_poses(run_dir / "poses" / filename)
        input_graph = Chem.MolToSmiles(input_mol, isomericSmiles=False)
        matches = sum(Chem.MolToSmiles(pose, isomericSmiles=False) == input_graph for pose in poses)
        record(group, molecule_id, poses[0].GetConformer().GetPositions(), len(poses), matches)
    with (run_dir / "site_contacts.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(f"Archived ALX-5407 top RMSD = {rmsds[0]:.6f} A. "
          f"Compared {len(ligands)} top poses to {len(reference)} native pocket residues.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=HERE, help="Assessed GNINA output directory")
    measure(parser.parse_args().run_dir)
