"""Rebuild the 9J8D receptor, experimental iclepertin coordinates and docking input."""

from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import shlex
from urllib.request import urlopen

import numpy as np
from rdkit import Chem

from prepare_ligands import ligand_from_smiles, SEED

HERE = Path(__file__).resolve().parent
OUT = HERE / "structure"
SOURCES = {
    "9j8d.cif.gz": ("https://files.rcsb.org/download/9J8D.cif",
                    "18702e96f137c01023c34303868005a60ceef7e84ba7a207d7a9c42ebdb5f6c9"),
    "A1EBX.cif": ("https://files.rcsb.org/ligands/download/A1EBX.cif",
                  "ffa177c691b63b8b7206956718e300ec41123093ed0ac8365e68ef0209f29f2f"),
}


def get_source(name):
    path = OUT / name
    url, expected = SOURCES[name]
    if path.is_file():
        data = gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()
    else:
        with urlopen(url, timeout=45) as response:
            data = response.read()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"Source revision differs from the archived input: {url}")
    if not path.is_file():
        path.write_bytes(gzip.compress(data, mtime=0) if path.suffix == ".gz" else data)
    return data.decode("utf-8")


def cif_rows(text, category):
    """Read the named single-line loop from these checksum-pinned mmCIF files."""
    prefix = "_" + category + "."
    block, = [part for part in text.split("\nloop_") if part.lstrip().startswith(prefix)]
    lines = block.split("\n#", 1)[0].strip().splitlines()
    fields = [line.strip()[len(prefix):] for line in lines if line.startswith(prefix)]
    return [dict(zip(fields, shlex.split(line), strict=True)) for line in lines[len(fields):]]


def xyz(record):
    return [float(record["Cartn_" + axis]) for axis in "xyz"]


def pdb_line(atom):
    element = atom["type_symbol"].upper()
    name = atom["auth_atom_id"]
    field = f" {name:<3}" if len(element) == 1 and len(name) < 4 else f"{name:<4}"
    x, y, z = xyz(atom)
    charge = {"NA": "1+", "CL": "1-"}.get(element, "  ")
    return (f"{atom['group_PDB']:<6}{int(atom['id']):5d} {field} {atom['auth_comp_id']:>3} "
            f"{atom['auth_asym_id']}{int(atom['auth_seq_id']):4d}    {x:8.3f}{y:8.3f}{z:8.3f}"
            f"{float(atom['occupancy']):6.2f}{float(atom['B_iso_or_equiv']):6.2f}          {element:>2}{charge}")


def native_ligand(bound, dictionary):
    """Join named mmCIF ligand atoms to CCD atoms and bonds; keep the receptor frame."""
    atom_table = {r["atom_id"]: r for r in cif_rows(dictionary, "chem_comp_atom") if r["type_symbol"] != "H"}
    names = [a["label_atom_id"] for a in bound]
    if set(names) != set(atom_table) or len(set(names)) != len(names):
        raise ValueError("The deposited ligand and CCD heavy-atom names differ")
    mol = Chem.RWMol()
    conf = Chem.Conformer(len(names))
    indexes = {}
    for atom in bound:
        name = atom["label_atom_id"]
        spec = atom_table[name]
        if atom["type_symbol"] != spec["type_symbol"]:
            raise ValueError(f"Element mismatch for {name}")
        item = Chem.Atom(spec["type_symbol"].capitalize())
        item.SetFormalCharge(int(spec["charge"]))
        indexes[name] = mol.AddAtom(item)
        conf.SetAtomPosition(indexes[name], xyz(atom))
    bond_types = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE}
    for bond in cif_rows(dictionary, "chem_comp_bond"):
        a, b = bond["atom_id_1"], bond["atom_id_2"]
        if a in indexes and b in indexes:
            mol.AddBond(indexes[a], indexes[b], bond_types[bond["value_order"]])
    native = mol.GetMol()
    native.AddConformer(conf)
    Chem.SanitizeMol(native)
    Chem.AssignStereochemistryFrom3D(native)
    native.SetProp("_Name", "9J8D A1EBX A 701 experimental pose")
    native.SetProp("PDB_atom_ids_in_SDF_order", " ".join(names))
    return native


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    structure = get_source("9j8d.cif.gz")
    dictionary = get_source("A1EBX.cif")
    atoms = cif_rows(structure, "atom_site")
    if any(a["label_alt_id"] != "." or a["pdbx_PDB_model_num"] != "1" or a["pdbx_PDB_ins_code"] != "?"
           or a["auth_asym_id"] != "A" for a in atoms):
        raise ValueError("A new model, alternate location or author-chain mapping needs review")
    protein = [a for a in atoms if a["group_PDB"] == "ATOM"]
    ions = [a for a in atoms if a["label_comp_id"] in {"NA", "CL"}]
    bound = [a for a in atoms if a["label_comp_id"] == "A1EBX" and a["auth_seq_id"] == "701"]
    if len(protein) != 4224 or len(ions) != 3 or len(bound) != 34:
        raise ValueError("Unexpected contents of the 9J8D deposition")
    lines = [pdb_line(a) for a in protein] + ["TER"] + [pdb_line(a) for a in ions] + ["END"]
    (OUT / "receptor.pdb").write_text("\n".join(lines) + "\n", encoding="ascii", newline="\n")
    native = native_ligand(bound, dictionary)
    descriptors = cif_rows(dictionary, "pdbx_chem_comp_descriptor")
    smiles, = [r["descriptor"] for r in descriptors if r["type"] == "SMILES_CANONICAL" and r["program"] == "OpenEye OEToolkits"]
    identity, = [r["descriptor"] for r in descriptors if r["type"] == "InChIKey"]
    template = Chem.MolFromSmiles(smiles)
    if Chem.MolToInchiKey(native) != identity or Chem.MolToSmiles(native) != Chem.MolToSmiles(template):
        raise ValueError("Coordinate-derived stereochemistry or deposited bond graph differs from the CCD")
    start = ligand_from_smiles(smiles, "Iclepertin")
    if Chem.MolToInchiKey(Chem.RemoveHs(start)) != identity:
        raise ValueError("The embedded input differs from the deposited chemical identity")
    for filename, mol in (("iclepertin_native.sdf", native), ("iclepertin_input.sdf", start)):
        with (OUT / filename).open("w", encoding="ascii", newline="\n") as handle, Chem.SDWriter(handle) as writer:
            writer.write(mol)
    positions = native.GetConformer().GetPositions()
    nearby = {}
    for atom in atoms:
        if atom["group_PDB"] == "HETATM" and atom["label_comp_id"] != "A1EBX":
            key = atom["label_comp_id"] + " A " + atom["auth_seq_id"]
            distance = float(np.linalg.norm(positions - xyz(atom), axis=1).min())
            nearby[key] = min(distance, nearby.get(key, float("inf")))
    outputs = ["receptor.pdb", "iclepertin_native.sdf", "iclepertin_input.sdf"]
    manifest = {
        "pdb": "9J8D", "structure_url": "https://www.rcsb.org/structure/9J8D",
        "primary_paper": "https://doi.org/10.1038/s41467-025-57613-z",
        "experiment": "Single-particle cryo-EM, human GlyT1 inward-facing iclepertin-bound state; 3.0 angstrom resolution.",
        "source_urls_and_uncompressed_sha256": SOURCES,
        "protein_atoms": len(protein), "modeled_residues": len({a["auth_seq_id"] for a in protein}),
        "kept_ions": dict(Counter(a["label_comp_id"] for a in ions)),
        "receptor": "Rigid deposited author chain A plus both sodium ions and chloride with their ionic charges. "
                    "The ligand, three non-pocket cholesterols and four waters are removed. No missing residues or side chains are rebuilt. "
                    "The deposited receptor PDB has no added H; GNINA handles receptor hydrogens on reading.",
        "hetero_component_min_native_ligand_distance_A": {k: round(v, 3) for k, v in nearby.items()},
        "ligand": "Iclepertin, A1EBX, label chain B, author chain A residue 701",
        "iclepertin_ccd_stereo_smiles": smiles, "inchi_key": identity,
        "native_heavy_atoms": native.GetNumHeavyAtoms(), "native_heavy_bonds": native.GetNumBonds(),
        "native_atom_mapping": "Use deposited atom order and coordinates. Join CCD elements, charges and bond orders by atom names. "
                               "The coordinate-derived isomeric molecular graph and stereo agree with CCD SMILES and InChIKey.",
        "starting_pose": f"Independent CCD stereochemical SMILES input to ETKDGv3, seed {SEED}, one MMFF94s-minimized conformer.",
        "native_heavy_atom_spans_A": np.ptp(positions, axis=0).round(4).tolist(),
        "native_box_midpoint_A": ((positions.max(axis=0) + positions.min(axis=0)) / 2).round(4).tolist(),
        "outputs_sha256": {name: hashlib.sha256((OUT / name).read_bytes()).hexdigest() for name in outputs},
    }
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
