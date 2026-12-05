"""Batched CPU inference with the released ChEMBL feature-Morgan count RAscore DNN."""
import hashlib
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from scipy.special import expit
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
FP = rdFingerprintGenerator.GetMorganGenerator(
    radius=3, fpSize=2048,
    atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen(),
)


@lru_cache(maxsize=1)
def _network():
    path = HERE / "chembl_fcfp6.npz"
    expected = json.loads((HERE / "source_manifest.json").read_bytes())["checkpoint_sha256"]
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError("RAscore checkpoint checksum mismatch")
    with np.load(path, allow_pickle=False) as arrays:
        return [(arrays[f"kernel{i}"], arrays[f"bias{i}"], str(activation))
                for i, activation in enumerate(arrays["activations"])]


def fingerprint(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError(f"Invalid RAscore input SMILES: {smiles}")
    return FP.GetCountFingerprintAsNumPy(mol)


def score_smiles(smiles_list):
    """Score an ordered collection of SMILES using molecular graphs as supplied."""
    smiles = list(smiles_list)
    scores = np.empty(len(smiles), dtype=np.float32)
    with threadpool_limits(limits=2, user_api="blas"):
        for start in range(0, len(smiles), 256):
            batch = smiles[start:start+256]
            x = np.stack([fingerprint(s) for s in batch]).astype(np.float32)
            for kernel, bias, activation in _network():
                x = x @ kernel + bias
                if activation == "relu":
                    np.maximum(x, 0, out=x)
                elif activation in ("elu", "selu"):
                    negative = x < 0
                    x[negative] = np.expm1(x[negative])
                    if activation == "selu":
                        x[negative] *= 1.6732632423543772
                        x *= 1.0507009873554805
                elif activation == "sigmoid":
                    x = expit(x)
                elif activation != "linear":
                    raise ValueError(f"Unsupported RAscore activation {activation}")
            scores[start:start+len(batch)] = x[:, 0]
    if not (np.isfinite(scores).all() and np.all((scores >= 0) & (scores <= 1))):
        raise ValueError("RAscore produced an invalid classifier score")
    return scores
