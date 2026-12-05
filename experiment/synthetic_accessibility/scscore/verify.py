"""Check the batched scorer against frozen outputs of the authors' original Python implementation.

The ordinary check is offline and runs in the project environment. To regenerate reference_scores.csv,
run this script with --record-reference using NumPy 2.3.5, RDKit 2026.3.6 and six.
NumPy 2.4 removed conversion of a length-one array to the scalar expected by the original math.exp.
To restore missing upstream artifacts at the recorded release, use --fetch.
"""
import argparse
import csv
import gzip
import hashlib
import json
import sys
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

from scscore_model import GENERATOR, WEIGHTS, score_smiles


HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
SOURCES = json.loads((HERE / "source_manifest.json").read_bytes())
REFERENCE = HERE / "reference_scores.csv"
TOLERANCE = 1e-10


def check_sources(fetch):
    for file in SOURCES["artifacts"]:
        path = HERE / file["file"]
        if not path.exists() and fetch:
            url = f"https://raw.githubusercontent.com/connorcoley/scscore/{SOURCES['commit']}/{file['upstream_path']}"
            with urlopen(url, timeout=120) as response:
                content = response.read()
            if hashlib.sha256(content).hexdigest() != file["sha256"]:
                raise ValueError(f"Downloaded SHA-256 mismatch: {path.name}")
            path.write_bytes(content)
        if hashlib.sha256(path.read_bytes()).hexdigest() != file["sha256"]:
            raise ValueError(f"Local SHA-256 mismatch: {path.name}")


def controls():
    rows = [
        {"control": "upstream_example_1", "smiles": "CCCOCCC"},
        {"control": "upstream_example_2", "smiles": "CCCNc1ccccc1"},
    ]
    for filename, ids in [
        (EXP / "screening/reference.csv", {"CHEMBL1171829"}),
        (EXP / "full_library/selection/representatives_all_models.csv", {"CHEMBL1314552", "CHEMBL1336897", "CHEMBL1317922"}),
        (EXP / "model_results/splits.csv", {"CHEMBL182162", "CHEMBL182916"}),
    ]:
        with filename.open(encoding="utf-8", newline="") as handle:
            selected = [r for r in csv.DictReader(handle) if r["molecule_id"] in ids]
        if {r["molecule_id"] for r in selected} != ids:
            raise ValueError(f"Missing control structures in {filename.name}")
        rows.extend({"control": r["molecule_id"], "smiles": r["smiles"]} for r in selected)
    indices = set(np.linspace(0, 24961, 50, dtype=int))
    with gzip.open(EXP / "full_library/selection/qualified.csv.gz", "rt", encoding="utf-8", newline="") as handle:
        for i, record in enumerate(csv.DictReader(handle)):
            if i in indices:
                rows.append({"control": record["molecule_id"], "smiles": record["smiles"]})
    return list({r["control"]: r for r in rows}.values())


def record_reference(rows):
    if np.__version__ != "2.3.5":
        raise RuntimeError("Reference regeneration uses NumPy 2.3.5. Use the default option for offline verification.")
    from standalone_model_numpy import SCScorer
    upstream = SCScorer().restore(str(WEIGHTS))
    with rdBase.BlockLogs(), REFERENCE.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, ["control", "smiles", "upstream_scscore"], lineterminator="\n")
        writer.writeheader()
        for row in rows:
            _, value = upstream.get_score_from_smi(row["smiles"])
            writer.writerow({**row, "upstream_scscore": value})


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--fetch", action="store_true")
    args.add_argument("--record-reference", action="store_true")
    options = args.parse_args()
    check_sources(options.fetch)
    rows = controls()
    if options.record_reference:
        record_reference(rows)
        return
    with REFERENCE.open(encoding="utf-8", newline="") as stream:
        oracle = list(csv.DictReader(stream))
    if [(r["control"], r["smiles"]) for r in rows] != [(r["control"], r["smiles"]) for r in oracle]:
        raise ValueError("Frozen control set disagrees with project structures")
    smiles = [r["smiles"] for r in rows]
    expected = np.array([float(r["upstream_scscore"]) for r in oracle])
    predicted = score_smiles(smiles)
    np.testing.assert_allclose(predicted, expected, atol=TOLERANCE, rtol=0)
    with rdBase.BlockLogs():
        for text in smiles:
            mol = Chem.MolFromSmiles(text)
            old = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=1024, useChirality=True)
            np.testing.assert_array_equal(np.array(old), GENERATOR.GetFingerprintAsNumPy(mol))
    # Cross the 512-row inference boundary, retaining order and duplicate SMILES.
    repeated = np.arange(513) % len(smiles)
    np.testing.assert_allclose(score_smiles([smiles[i] for i in repeated]), expected[repeated], atol=TOLERANCE, rtol=0)
    if score_smiles([]).size:
        raise ValueError("Empty controls produced a nonempty score array")
    for bad in ("", "not_a_smiles"):
        with rdBase.BlockLogs():
            try:
                score_smiles([bad])
            except ValueError:
                continue
            raise ValueError("Invalid SMILES received an in-range prediction")
    summary = {
        "reference_implementation": SOURCES["artifacts"][1]["upstream_path"],
        "upstream_commit": SOURCES["commit"],
        "reference_numpy": "2.3.5",
        "batched_numpy": np.__version__,
        "rdkit": rdBase.rdkitVersion,
        "python": sys.version.split()[0],
        "control_count": len(smiles),
        "legacy_vs_current_fingerprint_mismatches": 0,
        "absolute_tolerance": TOLERANCE,
        "max_abs_error": float(np.abs(predicted - expected).max()),
        "batch_boundary_controls": 513,
        "reference_scores_sha256": hashlib.sha256(REFERENCE.read_bytes()).hexdigest(),
        "batched_scorer_sha256": hashlib.sha256((HERE / "scscore_model.py").read_bytes()).hexdigest(),
        "weights_sha256": SOURCES["artifacts"][0]["sha256"],
    }
    print(json.dumps(summary, indent=2))
    (HERE / "verification.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

