"""Prepare only the 512 new members of the 579-molecule structural-coverage panel."""

import argparse
import csv
import hashlib
import io
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
WEEK3 = EXP / "week3_docking"
sys.path.insert(0, str(WEEK3))
from prepare_ligands import SEED, ligand_from_smiles, stereo_details

PANEL = EXP / "docking_selection_design/recommended_panel.csv"
OLD = EXP / "docking_8wfj_67/candidates.csv"
INPUTS = HERE / "inputs"


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_bytes(path, content):
    if path.exists() and path.read_bytes() == content:
        return
    temp = path.with_suffix(".tmp")
    temp.write_bytes(content)
    temp.replace(path)


def prepare(row, inputs_dir=INPUTS):
    mid = row["molecule_id"]
    parent = Chem.MolFromSmiles(row["smiles"])
    try:
        mol = ligand_from_smiles(row["smiles"], mid)
        geometry_method = "archived_protocol"
    except ValueError as original:
        if str(original) == f"ETKDGv3 embedding failed for {mid}":
            # A cartesian random start can recover distance-geometry embedding of rigid rings.
            mol = Chem.AddHs(parent)
            options = AllChem.ETKDGv3()
            options.randomSeed = SEED
            options.numThreads = 1
            options.useRandomCoords = True
            if AllChem.EmbedMolecule(mol, options) != 0:
                raise ValueError(f"Both ETKDGv3 starting methods failed for {mid}") from original
            geometry_method = "random_coordinate_etkdg_retry"
        elif str(original) == f"MMFF94s did not converge for {mid}":
            mol = Chem.AddHs(parent)
            options = AllChem.ETKDGv3()
            options.randomSeed = SEED
            options.numThreads = 1
            if AllChem.EmbedMolecule(mol, options) != 0:
                raise ValueError(f"Original ETKDGv3 geometry could not be reproduced for {mid}") from original
            geometry_method = "extended_mmff_retry"
        else:
            raise
        if (not AllChem.MMFFHasAllMoleculeParams(mol)
                or AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s", maxIters=5000) != 0):
            raise ValueError(f"MMFF94s retry failed for {mid}") from original
        mol.SetProp("_Name", mid)
    with io.StringIO() as handle:
        with Chem.SDWriter(handle) as writer:
            writer.write(mol)
        content = handle.getvalue().encode("ascii")
    actual, = Chem.ForwardSDMolSupplier(io.BytesIO(content), removeHs=True)
    if (actual is None or not actual.GetConformer().Is3D() or actual.GetProp("_Name") != mid
            or actual.GetNumAtoms() != parent.GetNumAtoms() or actual.GetNumBonds() != parent.GetNumBonds()
            or Chem.GetFormalCharge(actual) != Chem.GetFormalCharge(parent)
            or not actual.HasSubstructMatch(parent, useChirality=True)):
        raise ValueError(f"Prepared SDF differs from parent identity or specified stereochemistry: {mid}")
    path = inputs_dir / f"{mid}.sdf"
    write_bytes(path, content)
    return {
        "molecule_id": mid, "panel_position": row["panel_position"], "qualified_rank": row["qualified_rank"],
        "rf_pic50": row["predicted_pIC50"], "smiles": row["smiles"], "scaffold": row["scaffold"],
        "newly_represented_at_0_50": row["newly_represented_at_0_50"], "week1_positions": "",
        "input_source": "generated", "geometry_method": geometry_method, "formal_charge": Chem.GetFormalCharge(parent),
        "unspecified_stereo_count": len(stereo_details(parent)), "sdf_file": f"inputs/{mid}.sdf",
        "sdf_sha256": sha(path),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    archive = json.loads((WEEK3 / "panels/manifest.json").read_text(encoding="utf-8"))
    if rdBase.rdkitVersion != archive["rdkit_version"]:
        raise ValueError(f"Use archived RDKit {archive['rdkit_version']} for ligand preparation")
    panel = read_rows(PANEL)
    old = {row["molecule_id"]: row for row in read_rows(OLD)}
    if (len(panel) != 579 or len({r["molecule_id"] for r in panel}) != 579
            or [int(r["panel_position"]) for r in panel] != list(range(1, 580))
            or [r["docking_status"] for r in panel] != ["already_docked"] * 67 + ["proposed_new"] * 512
            or {r["molecule_id"] for r in panel[:67]} != set(old)):
        raise ValueError("Frozen cohort must have 67 archived IDs followed by 512 unique new ones.")
    for row in panel[:67]:
        prior = old[row["molecule_id"]]
        if any(prior[key] != row[key] for key in ("smiles", "qualified_rank", "scaffold")):
            raise ValueError(f"Archived parent differs: {row['molecule_id']}")
    new = panel[67:]
    if (len({r["scaffold"] for r in panel}) != 536 or len({r["scaffold"] for r in new}) != 512):
        raise ValueError("Selected panel must add 512 new scaffolds.")
    INPUTS.mkdir(exist_ok=True)
    records = []
    failures = []
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        work = [executor.submit(prepare, row) for row in new]
        for row, job in zip(new, work, strict=True):
            try:
                records.append(job.result())
            except ValueError as exc:
                failures.append({"molecule_id": row["molecule_id"], "panel_position": row["panel_position"],
                                 "qualified_rank": row["qualified_rank"], "smiles": row["smiles"], "error": str(exc)})
    if set(p.stem for p in INPUTS.glob("*.sdf")) != {r["molecule_id"] for r in records}:
        raise ValueError("Input directory differs from the successfully prepared molecules.")
    output = HERE / "candidates.csv"
    with io.StringIO(newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
        write_bytes(output, stream.getvalue().encode("utf-8"))
    selection = {
        "n_new": len(new), "n_ready": len(records), "n_total": len(panel), "n_previous": len(old),
        "preparation_failures": failures,
        "n_total_scaffolds": 536, "n_new_scaffolds": 512,
        "candidate_csv_sha256": sha(output), "recommended_panel_sha256": sha(PANEL),
        "previous_candidates_sha256": sha(OLD), "rdkit_version": rdBase.rdkitVersion,
        "geometry": archive["geometry"], "seed": SEED,
        "geometry_retry": "After an embedding failure, retry ETKDGv3 with Cartesian random coordinates and the same seed. After MMFF94s failure, reproduce the same embed. Retry MMFF94s with a 5000-iteration limit. All retries require convergence and stereochemical readback checking.",
        "geometry_methods": {method: sum(r["geometry_method"] == method for r in records)
                             for method in sorted({r["geometry_method"] for r in records})},
        "parents_with_unspecified_stereo": sum(r["unspecified_stereo_count"] > 0 for r in records),
    }
    write_bytes(HERE / "selection.json", (json.dumps(selection, indent=2) + "\n").encode("utf-8"))
    print(json.dumps(selection, indent=2), flush=True)


if __name__ == "__main__":
    main()
