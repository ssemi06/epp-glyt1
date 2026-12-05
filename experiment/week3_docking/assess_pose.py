"""Measure symmetry-corrected ligand RMSD in the deposited receptor coordinates."""

import argparse
import gzip
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolAlign


def read_poses(path):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as handle:
        mols = list(Chem.ForwardSDMolSupplier(handle, removeHs=True))
    if not mols or any(mol is None or not mol.GetNumConformers() for mol in mols):
        raise ValueError(f"Empty or unreadable pose in {path}")
    return mols


def pose_rmsds(native_sdf, poses_sdf):
    """Return RMSDs (angstrom) in SDF order over heavy atoms, without a ligand fit."""
    reference, = read_poses(native_sdf)
    expected_smiles = Chem.MolToSmiles(reference)
    values = []
    for rank, pose in enumerate(read_poses(poses_sdf), start=1):
        if Chem.MolToSmiles(pose) != expected_smiles:
            raise ValueError(f"Pose {rank} heavy-atom chemistry or stereochemistry differs from the native ligand")
        values.append(rdMolAlign.CalcRMS(pose, reference, maxMatches=1000000,
                                         symmetrizeConjugatedTerminalGroups=True))
    return values


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native_sdf")
    parser.add_argument("poses_sdf")
    args = parser.parse_args()
    print("pose_rank,heavy_atom_rmsd_A")
    for rank, value in enumerate(pose_rmsds(args.native_sdf, args.poses_sdf), start=1):
        print(f"{rank},{value:.6f}")
