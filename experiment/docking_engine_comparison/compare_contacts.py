"""Compare first-mode heavy-atom contact sets in the fixed 8WFJ coordinates."""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from docking_8wfj.inspect_site import ARCHIVE, STRUCTURE, pocket_contacts, receptor_heavy_atoms
from week3_docking.assess_pose import read_poses

F1 = HERE.parent / "docking_8wfj"


def vina_first_heavy_atoms(path):
    positions = []
    with path.open() as stream:
        if stream.readline().strip().split() != ["MODEL", "1"]:
            raise ValueError(f"Expected Vina MODEL 1 in {path}")
        for line in stream:
            if line.startswith("ENDMDL"):
                return np.asarray(positions)
            if line.startswith(("ATOM  ", "HETATM")) and line.split()[-1] not in {"H", "HD", "HS"}:
                positions.append([float(line[i:i + 8]) for i in (30, 38, 46)])
    raise ValueError(f"Incomplete Vina MODEL 1 in {path}")


def residue_ids(residues):
    return " ".join(f"{chain}/{aa}{n}{ins}" for chain, n, ins, aa in sorted(residues))


def compare(run_dir):
    with (F1 / "control_top_poses.csv").open() as stream:
        controls = {r["molecule_id"]: r for r in csv.DictReader(stream)}
    protocol = json.loads((HERE / "protocol.json").read_text())
    if set(controls) != set(protocol["controls"]):
        raise ValueError("F-1 and F-2 control IDs differ")
    protein, residues = receptor_heavy_atoms()
    native, = read_poses(STRUCTURE / "alx5407_native.sdf")
    native_contacts, _ = pocket_contacts(native.GetConformer().GetPositions(), protein, residues)
    rows = []
    for mol_id in ["ALX-5407", *protocol["controls"]]:
        archived = (ARCHIVE / "poses/8wfj_alx5407.sdf" if mol_id == "ALX-5407"
                    else F1 / "poses" / f"{mol_id}.sdf")
        gnina = read_poses(archived)[0]
        gxyz = gnina.GetConformer().GetPositions()
        vxyz = vina_first_heavy_atoms(run_dir / "poses" / f"{mol_id}.pdbqt")
        if gxyz.shape != vxyz.shape:
            raise ValueError(f"Heavy-atom count differs between methods for {mol_id}")
        gset, _ = pocket_contacts(gxyz, protein, residues)
        vset, _ = pocket_contacts(vxyz, protein, residues)
        grow = controls.get(mol_id)
        empirical = float(gnina.GetProp("minimizedAffinity"))
        if grow and not math.isclose(empirical, float(grow["minimizedAffinity"]), abs_tol=1e-6):
            raise ValueError(f"F-1 score table differs from raw SDF for {mol_id}")
        rows.append({
            "molecule_id": mol_id, "heavy_atoms": len(vxyz),
            "gnina_top_minimizedAffinity_kcal_mol": empirical,
            "gnina_top_contact_count": len(gset), "vina_top_contact_count": len(vset),
            "common_contact_count": len(vset & gset), "union_contact_count": len(vset | gset),
            "contact_jaccard": len(gset & vset) / len(gset | vset),
            "gnina_contacts_in_native_pocket": len(gset & native_contacts),
            "vina_contacts_in_native_pocket": len(vset & native_contacts),
            "native_contact_count": len(native_contacts),
            "common_residues": residue_ids(gset & vset), "gnina_only": residue_ids(gset - vset),
            "vina_only": residue_ids(vset - gset),
        })
    with (run_dir / "pose_comparison.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=HERE)
    compare(parser.parse_args().run_dir)

