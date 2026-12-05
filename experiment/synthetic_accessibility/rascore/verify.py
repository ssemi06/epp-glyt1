"""Reproduce the three author-published neural-network scores and legacy count vectors."""
import hashlib
import json
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

from rascore_model import HERE, fingerprint, score_smiles

# Release README's original structures, including the disconnected salt and defined stereochemistry.
PUBLISHED = [
    ("imatinib_mesylate", "CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5.CS(=O)(=O)O", 0.99522984),
    ("omeprazole", "CC1=CN=C(C(=C1OC)C)CS(=O)C2=NC3=C(N2)C=C(C=C3)OC", 0.99999106),
    ("morphine", "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5", 8.316945e-7),
]


def check():
    manifest = json.loads((HERE / "source_manifest.json").read_bytes())
    structures = [s for _, s, _ in PUBLISHED]
    expected = np.array([v for _, _, v in PUBLISHED], dtype=np.float64)
    observed = score_smiles(structures)
    np.testing.assert_allclose(observed, expected, rtol=3e-5, atol=1e-12)
    variants = ["CCO", "CCO.CCO", "N[C@H](C)C(=O)O", "N[C@@H](C)C(=O)O"]
    for smiles in structures + variants:
        mol = Chem.MolFromSmiles(smiles)
        with rdBase.BlockLogs():
            legacy = AllChem.GetMorganFingerprint(mol, 3, useCounts=True, useFeatures=True)
        folded = np.zeros(2048, dtype=np.int32)
        for feature, count in legacy.GetNonzeroElements().items():
            folded[feature % 2048] += count
        np.testing.assert_array_equal(folded, fingerprint(smiles))
    # Verify input alignment, including a final partial batch with the same structure.
    batch = structures * 86
    repeat = score_smiles(batch)
    np.testing.assert_allclose(repeat, np.tile(expected, 86), rtol=3e-5, atol=1e-12)
    assert score_smiles([]).shape == (0,)
    report = {
        "reference": manifest["reference_examples_url"],
        "checkpoint_sha256": manifest["checkpoint_sha256"],
        "rdkit": rdBase.rdkitVersion, "numpy": np.__version__,
        "scorer_sha256": hashlib.sha256((HERE / "rascore_model.py").read_bytes()).hexdigest(),
        "controls": [{"compound": name, "smiles": smiles, "published_nn_score": reference,
                      "local_nn_score": float(score)} for (name, smiles, reference), score in zip(PUBLISHED, observed)],
        "max_abs_delta_from_published": float(np.abs(expected - observed).max()),
        "max_relative_delta_from_published": float((np.abs(expected - observed)/expected).max()),
        "legacy_fingerprint_vectors_matched": len(structures) + len(variants),
        "cross_batch_replay_rows": len(repeat), "atol": 1e-12, "rtol": 3e-5,
    }
    (HERE / "verification.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"RAscore: {len(PUBLISHED)} published NN scores, {len(structures)+len(variants)} reference FCFP6 vectors and {len(batch)} batched predictions verified.")


if __name__ == "__main__":
    check()
