"""Check 9J8D pose errors against deposited coordinates and describe local contacts."""
import argparse
import csv
import gzip
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
STRUCTURE = EXP / "week3_docking/structure"
sys.path.insert(0, str(EXP))
sys.path.insert(0, str(STRUCTURE.parent))
from docking_8wfj.inspect_site import pocket_contacts
from prepare_structure import cif_rows, xyz
from week3_docking.assess_pose import read_poses


def deposition():
    with gzip.open(STRUCTURE / "9j8d.cif.gz", "rt", encoding="utf-8") as stream:
        atoms = cif_rows(stream.read(), "atom_site")
    protein = [a for a in atoms if a["group_PDB"] == "ATOM" and a["type_symbol"] not in {"H", "D"}]
    ions = {f'{a["label_comp_id"]}_{a["auth_asym_id"]}{a["auth_seq_id"]}': np.array(xyz(a))
            for a in atoms if a["label_comp_id"] in {"NA", "CL"}}
    observed = {a["label_atom_id"]: xyz(a) for a in atoms if a["label_comp_id"] == "A1EBX"}
    ref, = read_poses(STRUCTURE / "iclepertin_native.sdf")
    names = ref.GetProp("PDB_atom_ids_in_SDF_order").split()
    native = np.array([observed[k] for k in names])
    if (len(protein) != 4224 or set(ions) != {"NA_A706", "NA_A707", "CL_A702"}
            or len(names) != 34 or not np.allclose(native, ref.GetConformer().GetPositions(), atol=1e-6, rtol=0)):
        raise ValueError("Archived receptor, ions, or iclepertin SDF differs from the deposition")
    residues = [(a["auth_asym_id"], int(a["auth_seq_id"]), a["auth_comp_id"]) for a in protein]
    return ref, native, np.array([xyz(a) for a in protein]), residues, ions


def vina_coordinates(pose_file, start):
    with (HERE / "inputs/atom_map.tsv").open() as stream:
        mapping = sorted((int(r["sdf_index"]), int(r["pdbqt_serial"]))
                         for r in csv.DictReader(stream, delimiter="\t")
                         if r["molecule_id"] == "iclepertin" and r["element"] != "H")
    heavy = [a.GetIdx() for a in start.GetAtoms() if a.GetAtomicNum() > 1]
    if [index for index, _ in mapping] != heavy:
        raise ValueError("PDBQT serial map differs from the original heavy-atom SDF indices")
    models = []
    with pose_file.open() as stream:
        for line in stream:
            if line.startswith("MODEL "):
                if int(line.split()[1]) != len(models) + 1:
                    raise ValueError("Vina modes out of order")
                positions = {}
            elif line.startswith(("ATOM  ", "HETATM")):
                positions[int(line[6:11])] = [float(line[i:i+8]) for i in (30, 38, 46)]
            elif line.startswith("ENDMDL"):
                models.append(np.array([positions[serial] for _, serial in mapping]))
    if not models:
        raise ValueError("No complete native search modes")
    return models


def write_geometry(folder):
    ref, native, protein, residues, ions = deposition()
    native_contacts, _ = pocket_contacts(native, protein, residues)
    rows = []
    atom_names = ref.GetProp("PDB_atom_ids_in_SDF_order").split()
    groups = {"phenyl_rmsd_A": "C8 C9 C10 C11 C12 C13",
              "isoxazole_rmsd_A": "C26 N27 O28 C29 C30",
              "isoxazole_CF3_rmsd_A": "C31 F32 F33 F34"}
    indices = {key: [atom_names.index(i) for i in names.split()] for key, names in groups.items()}

    def record(engine, mode, mol, positions):
        # Enumerate complete stereospecific graph matches. Each map stays in the deposited frame.
        maps = ref.GetSubstructMatches(mol, uniquify=False, useChirality=True, maxMatches=100000)
        if not maps or mol.GetNumAtoms() != len(native):
            raise ValueError(f"Iclepertin graph mismatch in {engine} mode {mode}")
        maps = np.asarray(maps)
        square_errors = np.sum((native[maps] - positions) ** 2, axis=2)
        best = np.argmin(square_errors.mean(axis=1))
        rmsd = np.sqrt(square_errors[best].mean())
        by_native_index = square_errors[best, np.argsort(maps[best])]
        group_errors = {key: np.sqrt(by_native_index[atoms].mean()) for key, atoms in indices.items()}
        contacts, _ = pocket_contacts(positions, protein, residues)
        shared = contacts & native_contacts
        label = lambda r: " ".join(f"{c}/{aa}{i}" for c, i, aa in sorted(r))
        rows.append({"engine": engine, "mode": mode, "fixed_frame_rmsd_A": rmsd,
                     "symmetry_maps": len(maps), **group_errors, "contact_residues_4A": len(contacts),
                     "native_contact_residues_4A": len(native_contacts), "shared_with_native_4A": len(shared),
                     "jaccard_vs_native": len(shared) / len(contacts | native_contacts),
                     **{key + "_min_A": np.linalg.norm(positions-point, axis=1).min()
                        for key, point in sorted(ions.items())},
                     "shared_residues": label(shared), "reference_only": label(native_contacts - contacts),
                     "pose_only": label(contacts - native_contacts)})

    record("observed", 0, ref, native)
    with (STRUCTURE / "iclepertin_input.sdf").open("rb") as stream:
        start, = Chem.ForwardSDMolSupplier(stream, removeHs=False)
    heavy = Chem.RemoveHs(start)
    for mode, positions in enumerate(vina_coordinates(folder / "poses/iclepertin.pdbqt", start), 1):
        record("vina", mode, heavy, positions)
    archived = EXP / "docking_validation_followup/poses/9j8d_iclepertin.sdf"
    for mode, mol in enumerate(read_poses(archived), 1):
        record("gnina", mode, mol, mol.GetConformer().GetPositions())
    with (folder / "pocket_geometry.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=HERE)
    write_geometry(parser.parse_args().run_dir)

