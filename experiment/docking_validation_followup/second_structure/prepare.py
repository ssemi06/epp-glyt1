"""Rebuild the 8WFJ cognate redocking inputs from the archived PDB and CCD records."""

from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import sys
from urllib.request import urlopen

import numpy as np
from rdkit import Chem

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "week3_docking"))
from prepare_ligands import ligand_from_smiles, SEED
from prepare_structure import cif_rows, native_ligand, pdb_line

SOURCES = {
    "8wfj.cif.gz": ("https://files.rcsb.org/download/8WFJ.cif",
                    "773b0edf1ea3cc80e1e15ab8e777dc60612d79681390e637f22fc45209fc33b4"),
    "W5F.cif": ("https://files.rcsb.org/ligands/download/W5F.cif",
                "097b16aa29be6ce11f7b5ab5b135199c7cc6c4ca4a85f22b2eafff3d3eba1a3d"),
}


def source(name):
    path = HERE / name
    url, expected = SOURCES[name]
    if path.exists():
        data = gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()
    else:
        with urlopen(url, timeout=45) as response:
            data = response.read()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"Unexpected revision for {url}")
    if not path.exists():
        path.write_bytes(gzip.compress(data, mtime=0) if path.suffix == ".gz" else data)
    return data.decode("utf-8")


def zwitterion(mol):
    """Change the CCD tertiary amine/acid to one ammonium/carboxylate form."""
    zwit = Chem.RWMol(mol)
    ((nitrogen,),) = zwit.GetSubstructMatches(Chem.MolFromSmarts("[N;X3;H0;+0]"))
    ((_, _, oxygen),) = zwit.GetSubstructMatches(Chem.MolFromSmarts("[C;X3](=[O;X1;+0])[O;X2;H1;+0]"))
    n, o = zwit.GetAtomWithIdx(nitrogen), zwit.GetAtomWithIdx(oxygen)
    n.SetFormalCharge(1)
    n.SetNumExplicitHs(1)
    n.SetNoImplicit(True)
    o.SetFormalCharge(-1)
    o.SetNumExplicitHs(0)
    o.SetNoImplicit(True)
    result = zwit.GetMol()
    Chem.SanitizeMol(result)
    Chem.AssignStereochemistry(result, cleanIt=True, force=True)
    return result


def main():
    atoms = cif_rows(source("8wfj.cif.gz"), "atom_site")
    if any(a["auth_asym_id"] != "A" or a["pdbx_PDB_model_num"] != "1" or
           a["label_alt_id"] != "." or a["pdbx_PDB_ins_code"] != "?" for a in atoms):
        raise ValueError("Review model number, author chain, insertions or alternate locations")
    protein = [a for a in atoms if a["group_PDB"] == "ATOM"]
    bound = [a for a in atoms if a["group_PDB"] == "HETATM"]
    if len(protein) != 4119 or len(bound) != 29 or any(
            a["label_comp_id"] != "W5F" or a["auth_seq_id"] != "701" or a["label_asym_id"] != "B"
            or float(a["occupancy"]) != 1 for a in bound):
        raise ValueError("Unexpected protein or heteroatom inventory")
    lines = [pdb_line(a) for a in protein] + ["TER", "END"]
    (HERE / "receptor.pdb").write_text("\n".join(lines) + "\n", encoding="ascii", newline="\n")

    dictionary = source("W5F.cif")
    native = native_ligand(bound, dictionary)
    native.SetProp("_Name", "8WFJ ALX-5407 W5F A 701 experimental pose")
    descriptors = cif_rows(dictionary, "pdbx_chem_comp_descriptor")
    smiles, = [row["descriptor"] for row in descriptors if row["type"] == "SMILES_CANONICAL"
               and row["program"] == "OpenEye OEToolkits"]
    key, = [row["descriptor"] for row in descriptors if row["type"] == "InChIKey"]
    if Chem.MolToInchiKey(native) != key or Chem.MolToSmiles(native) != Chem.MolToSmiles(Chem.MolFromSmiles(smiles)):
        raise ValueError("Experimental coordinates and CCD descriptors disagree on chemistry or stereochemistry")
    native_zwit = zwitterion(native)
    native_zwit.SetProp("_Name", "8WFJ ALX-5407 experimental heavy-atom positions; zwitterionic model")
    selected_smiles = Chem.MolToSmiles(zwitterion(Chem.MolFromSmiles(smiles)))
    start = ligand_from_smiles(selected_smiles, "ALX-5407 zwitterion")
    if (not np.array_equal(native.GetConformer().GetPositions(), native_zwit.GetConformer().GetPositions())
            or Chem.MolToSmiles(native_zwit) != selected_smiles
            or Chem.MolToSmiles(Chem.RemoveHs(start)) != selected_smiles
            or sorted(a.GetFormalCharge() for a in native_zwit.GetAtoms() if a.GetFormalCharge()) != [-1, 1]
            or Chem.FindMolChiralCenters(native) != Chem.FindMolChiralCenters(native_zwit)):
        raise ValueError("The selected ionization state changed native coordinates, connectivity or carbon stereochemistry")
    for name, mol in (("alx5407_ccd_native.sdf", native), ("alx5407_native.sdf", native_zwit),
                      ("alx5407_input.sdf", start)):
        with (HERE / name).open("w", encoding="ascii", newline="\n") as handle, Chem.SDWriter(handle) as writer:
            writer.write(mol)

    xyz = native.GetConformer().GetPositions()
    output_names = ("receptor.pdb", "alx5407_ccd_native.sdf", "alx5407_native.sdf", "alx5407_input.sdf")
    manifest = {
        "pdb": "8WFJ", "structure_url": "https://www.rcsb.org/structure/8WFJ",
        "primary_paper": "https://doi.org/10.1016/j.cell.2024.02.026",
        "experiment": "Single-particle cryo-EM of inward-facing human GlyT1 with ALX-5407, resolution 3.35 angstrom.",
        "selection_basis": "A separate cognate inhibitor and deposited structure, preserving the inward-facing state; the same transporter with an N-substituted sarcosine ligand is relevant to the earlier functional control series. In contrast, 6ZBV and 6ZPL use an engineered transporter fusion and a crystallization sybody.",
        "construct": "Deposited 652-residue human GlyT1 sequence (UniProt P48067), zero annotated mutations; only experimentally modeled residues are used.",
        "protein_atoms": len(protein), "modeled_residues": len({a["auth_seq_id"] for a in protein}),
        "deposited_hetero_atoms": dict(Counter(a["label_comp_id"] for a in bound)),
        "receptor": "Use deposited author chain A with all protein atoms; remove the 29 W5F ligand atoms. No Na, Cl, water or lipids are modeled, and no atoms or coordinates from other entries are added. No alternative rotamers or protonation states are generated.",
        "inhibitor": "ALX-5407, chemical component W5F; label chain B, author chain A residue 701",
        "ccd_smiles": smiles, "inchi_key": key, "native_heavy_atoms": native.GetNumHeavyAtoms(),
        "native_heavy_bonds": native.GetNumBonds(), "native_stereocenters": Chem.FindMolChiralCenters(native),
        "native_atom_mapping": "Deposited atom order and coordinates, with element and atom-name join to CCD charges and bonds; stereochemistry from coordinates matches the CCD isomeric SMILES.",
        "native_instance_url": "https://models.rcsb.org/v1/8wfj/ligand?auth_asym_id=A&auth_seq_id=701&encoding=sdf",
        "selected_zwitterion_smiles": selected_smiles,
        "charge_model": "Modeling choice before docking: transfer one acid proton to the tertiary amine, retaining net charge zero. The native ligand SDF uses the deposited coordinates with this graph. The neutral CCD form is archived separately. Cryo-EM heavy-atom positions do not determine this microstate.",
        "stereo_check": "SDF readers can infer a configuration at the modeled protonated tertiary amine from its 3D arrangement. The deposited CCD assigns one R carbon only. Require that R carbon, molecular connectivity and formal charges to match; disregard only the induced N tag in the graph check. All 29 heavy atoms including N are scored, with conjugated terminal oxygens treated symmetrically, in the receptor coordinate frame.",
        "starting_pose": f"One independent ETKDGv3 embedding of the selected zwitterionic isomeric SMILES, seed {SEED}, followed by MMFF94s minimization.",
        "native_heavy_atom_spans_A": np.ptp(xyz, axis=0).round(4).tolist(),
        "center_angstrom": ((xyz.max(axis=0) + xyz.min(axis=0)) / 2).round(4).tolist(),
        "size_angstrom": [24, 24, 24], "source_urls_and_uncompressed_sha256": SOURCES,
        "outputs_sha256": {name: hashlib.sha256((HERE / name).read_bytes()).hexdigest() for name in output_names},
    }
    (HERE / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
