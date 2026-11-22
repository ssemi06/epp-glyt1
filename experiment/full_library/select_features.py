"""Structural comparisons for the frozen ChEMBL-wide GlyT1 screen."""

import csv
import json
from pathlib import Path

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator


EXPERIMENT = Path(__file__).resolve().parents[1]
RULES = json.loads((EXPERIMENT / "screening" / "protocol.json").read_text(encoding="utf-8"))
ELEMENT_NUMBERS = {Chem.GetPeriodicTable().GetAtomicNumber(symbol) for symbol in RULES["supported_elements"]}
MIN_ATOMS = RULES["min_heavy_atoms"]
MAX_ATOMS = RULES["max_heavy_atoms"]
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)


def make_reference_data():
    """Match the pilot's lexical ChEMBL ID order for tied training neighbors."""
    with (EXPERIMENT / "model_results" / "splits.csv").open(encoding="utf-8", newline="") as handle:
        train = sorted((row["molecule_id"], row["smiles"]) for row in csv.DictReader(handle)
                       if row["split"] == "train")
    with (EXPERIMENT / "screening" / "reference.csv").open(encoding="utf-8", newline="") as handle:
        ref = next(csv.DictReader(handle))
    smiles = [s for _, s in train] + [ref["smiles"]]
    return [i for i, _ in train], [MORGAN.GetFingerprint(Chem.MolFromSmiles(s)) for s in smiles]


def similarity_features(mol, reference_data):
    """Compute exact achiral Morgan/Tanimoto values on the standardized parent."""
    ids, fps = reference_data
    values = DataStructs.BulkTanimotoSimilarity(MORGAN.GetFingerprint(mol), fps)
    reference = values.pop()
    largest = max(values)
    return reference, largest, ids[values.index(largest)]


def chemical_scope(mol):
    """Annotate the predeclared chemistry scope for post-scoring selection only."""
    if not MIN_ATOMS <= mol.GetNumHeavyAtoms() <= MAX_ATOMS:
        return "outside_heavy_atom_range"
    atoms = {atom.GetAtomicNum() for atom in mol.GetAtoms()}
    if 6 not in atoms or not atoms.issubset(ELEMENT_NUMBERS):
        return "inorganic_or_unsupported_element"
    return "in_scope"
