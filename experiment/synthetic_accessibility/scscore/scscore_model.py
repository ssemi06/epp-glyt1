"""Batched inference with the authors' fixed 1024-bit Boolean SCScore checkpoint."""
import gzip
import hashlib
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator


HERE = Path(__file__).resolve().parent
WEIGHTS = HERE / "model.ckpt-10654.as_numpy.json.gz"
WEIGHTS_SHA256 = "fa90bd552307b2efd05eb1e53033bc9eadadfd5bdca682e541040982af99536b"
GENERATOR = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024, includeChirality=True)


@lru_cache(maxsize=1)
def weights():
    compressed = WEIGHTS.read_bytes()
    if hashlib.sha256(compressed).hexdigest() != WEIGHTS_SHA256:
        raise ValueError("SCScore weights do not match the pinned checkpoint")
    arrays = [np.asarray(layer, dtype=np.float64) for layer in json.loads(gzip.decompress(compressed))]
    return list(zip(arrays[::2], arrays[1::2], strict=True))


def score_smiles(smiles_list):
    """Return one SCScore per input, in order. A blank or unparseable molecule raises ValueError."""
    if isinstance(smiles_list, str):
        raise TypeError("Pass an iterable of SMILES rather than a single string")
    smiles = list(smiles_list)
    result = np.empty(len(smiles), dtype=np.float64)
    layers = weights()
    for start in range(0, len(smiles), 512):
        piece = smiles[start:start+512]
        x = np.empty((len(piece), 1024), dtype=np.float64)
        for offset, text in enumerate(piece):
            mol = Chem.MolFromSmiles(text) if isinstance(text, str) and text.strip() else None
            if mol is None or mol.GetNumAtoms() == 0:
                raise ValueError(f"Invalid or empty structure at input row {start + offset}")
            x[offset] = GENERATOR.GetFingerprintAsNumPy(mol)
        for matrix, bias in layers[:-1]:
            x = np.maximum(x @ matrix + bias, 0)
        matrix, bias = layers[-1]
        logits = (x @ matrix + bias).ravel()
        result[start:start+len(piece)] = 1 + 4 / (1 + np.exp(-logits))
    if not np.isfinite(result).all() or ((result < 1) | (result > 5)).any():
        raise ArithmeticError("SCScore output outside the finite [1, 5] model range")
    return result

