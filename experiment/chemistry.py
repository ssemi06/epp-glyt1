"""Use the same parent structure and scaffold rules for training and screening."""
from functools import lru_cache

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold


@lru_cache(maxsize=16000)
def standardize_smiles(smiles):
    """Get a canonical isomeric fragment parent, retaining specified stereochemistry."""
    if not isinstance(smiles, str) or not smiles.strip():
        return None
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or mol.GetNumAtoms() == 0:
            return None
        parent = rdMolStandardize.FragmentParent(mol)
        parent = rdMolStandardize.Uncharger().uncharge(parent)
        Chem.SanitizeMol(parent)
        return Chem.MolToSmiles(parent, canonical=True, isomericSmiles=True) or None
    except (ValueError, RuntimeError):
        return None


@lru_cache(maxsize=16000)
def scaffold_smiles(standardized_smiles):
    """Get the achiral Bemis–Murcko scaffold, pooling all acyclic molecules."""
    mol = Chem.MolFromSmiles(standardized_smiles)
    core = MurckoScaffold.GetScaffoldForMol(mol)
    return Chem.MolToSmiles(core, canonical=True, isomericSmiles=False) or "ACYCLIC"
