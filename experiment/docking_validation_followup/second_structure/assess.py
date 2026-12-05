"""Evaluate ALX-5407 poses in the receptor frame, retaining its specified carbon stereocentre."""

from pathlib import Path
import sys

from rdkit import Chem
from rdkit.Chem import rdMolAlign

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "week3_docking"))
from assess_pose import read_poses


def ligand_identity(mol):
    # The deposited neutral tertiary amine has no assigned N configuration. RDKit
    # infers one from any 3D SDF of the modeled NH+ form, including the reference.
    checked = Chem.Mol(mol)
    ((amine,),) = checked.GetSubstructMatches(Chem.MolFromSmarts("[N+;X4;H1]"))
    checked.GetAtomWithIdx(amine).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    identity = Chem.MolToSmiles(checked, isomericSmiles=True)
    carbon_centers = [label for index, label in Chem.FindMolChiralCenters(checked, includeUnassigned=True)
                      if checked.GetAtomWithIdx(index).GetAtomicNum() == 6]
    if carbon_centers != ["R"]:
        raise ValueError("ALX-5407 must have its CCD-specified R carbon stereocentre")
    return identity


def alx_pose_rmsds(native_sdf, poses_sdf):
    """Return all-heavy-atom RMSDs without rigid superposition, in output order."""
    reference, = read_poses(native_sdf)
    expected = ligand_identity(reference)
    result = []
    for i, pose in enumerate(read_poses(poses_sdf), 1):
        if ligand_identity(pose) != expected:
            raise ValueError(f"ALX mode {i} differs in connectivity, charge state, or specified stereochemistry")
        result.append(rdMolAlign.CalcRMS(pose, reference, maxMatches=1000000,
                                         symmetrizeConjugatedTerminalGroups=True))
    return result
