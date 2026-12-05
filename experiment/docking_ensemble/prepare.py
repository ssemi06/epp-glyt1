"""Prepare the archived 9J8D receptor and independent iclepertin conformer for F-3."""

import argparse
from collections import Counter
from importlib.metadata import version
import json
from pathlib import Path
import sys

import meeko
import numpy as np
from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
STRUCTURE = EXP / "week3_docking/structure"
F2 = EXP / "docking_engine_comparison"
sys.path.insert(0, str(EXP))
from docking_engine_comparison.prepare import AD_ELEMENT, atom_lines, digest, file_info, molecule, prepare_ligand, xyz

ELEMENT = {**AD_ELEMENT, "Na": "Na"}
ION_CHARGES = {"Na": (1, "1+"), "Cl": (-1, "1-")}
ION_RESIDUES = {"702": "Cl", "706": "Na", "707": "Na"}


def prepare_receptor(preparation, path, reference):
    source = atom_lines(path.read_text(encoding="ascii"))
    protein = [line for line in source if line.startswith("ATOM  ")]
    ions = [line for line in source if line.startswith("HETATM")]
    if len(protein) != 4224 or len(ions) != 3 or any(line[21] != "A" for line in source):
        raise ValueError("The archived 9J8D protein/ion inventory differs.")
    polymer = meeko.Polymer.from_pdb_string(
        "\n".join(protein) + "\nEND\n", meeko.ResidueChemTemplates.create_from_defaults(),
        preparation, allow_bad_res=False)
    monomers = polymer.get_valid_monomers()
    pdbqt, flexible = meeko.PDBQTWriterLegacy.write_from_polymer(polymer)
    if flexible or polymer.get_ignored_monomers() or len(monomers) != 530:
        raise ValueError("All 530 archived residues must be present and rigid.")
    records = atom_lines(pdbqt)
    ion_info = []
    for line in ions:
        key = line[22:26].strip()
        element = line[76:78].strip().capitalize()
        charge, pdb_charge = ION_CHARGES[element]
        if element != ION_RESIDUES[key] or line[78:80] != pdb_charge:
            raise ValueError(f"Unexpected deposited ion identity or charge at {key}.")
        serial = len(records) + 1
        records.append(f"{line[:6]}{serial:5d}{line[11:66]}    {charge:6.3f} {element}")
        positions = reference.GetConformer().GetPositions()
        distance = float(np.linalg.norm(positions - np.array(xyz(line)), axis=1).min())
        ion_info.append({"chain": "A", "residue": int(key), "pdbqt_type": element, "charge": charge,
                         "xyz_A": xyz(line), "nearest_native_ligand_heavy_atom_A": round(distance, 3)})
    original = Counter((l[17:26], l[76:78].strip().capitalize(), xyz(l)) for l in source)
    retained = Counter((l[17:26], ELEMENT[l.split()[-1]], xyz(l))
                       for l in records if ELEMENT[l.split()[-1]] != "H")
    if retained != original or len({int(l[6:11]) for l in records}) != len(records):
        raise ValueError("Receptor atom inventory or coordinates differ from the frozen PDB.")
    summary = {
        "rigid": True, "protein_heavy_atoms": len(protein), "heavy_atoms_including_ions": len(source),
        "modeled_residues": len(monomers), "polar_hydrogens": len(records) - len(source), "ions": ion_info,
        "method": "Meeko default protein templates, hydrogen positions, Gasteiger partial charges and AD4 atom types. All 530 modeled residues matched without overrides. Reused each PDB position without heavy-atom relaxation.",
        "heteroatoms": "Archived preparation kept 2 Na+ and 1 Cl- and removed A1EBX, 3 cholesterols and 4 waters. PDBQT uses case-sensitive elemental Na and Cl types and deposited integer ionic charges.",
        "ion_scoring": "Vina v1.2.7 recognizes Na as a non-AD metal and Cl as the chlorine atom type. The vina scoring function uses atom types and has no explicit point-charge Coulomb term or chloride-specific aqueous-ion model.",
        "vina_types_source": "https://github.com/forlilab/AutoDock-Vina/blob/v1.2.7/src/lib/atom_constants.h",
        "template_counts": dict(sorted(Counter(r.residue_template_key for r in monomers.values()).items())),
        "atom_type_counts": dict(sorted(Counter(l.split()[-1] for l in records).items())),
    }
    return "\n".join(records) + "\n", summary


def reference_mapping(start, native, archive):
    query, target = Chem.RemoveHs(start), Chem.RemoveHs(native)
    for mol in (query, target):
        if (mol.GetNumHeavyAtoms() != 34 or mol.GetNumBonds() != 37 or Chem.GetFormalCharge(mol) != 0
                or Chem.MolToInchiKey(mol) != archive["inchi_key"]
                or Chem.MolToSmiles(mol) != Chem.MolToSmiles(Chem.MolFromSmiles(archive["iclepertin_ccd_stereo_smiles"]))):
            raise ValueError("Iclepertin composition, graph or stereo differs from the CCD ligand.")
    matches = target.GetSubstructMatches(query, uniquify=False, useChirality=True, maxMatches=100000)
    if not matches or len(matches) >= 100000:
        raise ValueError("Iclepertin mapping missing or truncated.")
    return {"input_to_reference_index": list(matches[0]), "stereo_preserving_graph_matches": len(matches),
            "index_definition": "Indices are zero-based heavy-atom SDF positions. This is one valid correspondence among symmetric graph matches. Measure pose RMSD over all equivalent atom assignments in the fixed receptor frame.",
            "inchi_key": archive["inchi_key"],
            "start_carbon_stereocenters_sdf_index": dict(Chem.FindMolChiralCenters(query)),
            "native_carbon_stereocenters_sdf_index": dict(Chem.FindMolChiralCenters(target))}


def main(check):
    archive = json.loads((STRUCTURE / "manifest.json").read_text(encoding="utf-8"))
    source = {name: file_info(STRUCTURE / name, sha) for name, sha in archive["outputs_sha256"].items()}
    preparation = meeko.MoleculePreparation(charge_model="gasteiger")
    native = molecule(STRUCTURE / "iclepertin_native.sdf")
    start = molecule(STRUCTURE / "iclepertin_input.sdf")
    pdbqt, receptor = prepare_receptor(preparation, STRUCTURE / "receptor.pdb", native)
    ligand_pdbqt, rows, ligand = prepare_ligand(preparation, "iclepertin", start)
    outputs = {"inputs/receptor.pdbqt": pdbqt, "inputs/iclepertin.pdbqt": ligand_pdbqt,
               "inputs/atom_map.tsv": "molecule_id\tpdbqt_serial\tsdf_index\telement\n" + "".join(rows)}
    f2 = json.loads((F2 / "preparation_manifest.json").read_text(encoding="utf-8"))
    controls = {row["molecule_id"]: file_info(F2 / row["pdbqt"], f2["outputs_sha256"][row["pdbqt"]])
                for row in f2["ligands"] if row["molecule_id"].startswith("CHEMBL")}
    if len(controls) != 4:
        raise ValueError("Expected the four frozen F-2 controls.")
    manifest = {
        "source_root": "experiment/", "versions": {"meeko": version("meeko"), "rdkit": rdBase.rdkitVersion,
                                                 "gemmi": version("gemmi")},
        "receptor": {"source": source["receptor.pdb"], "pdbqt": "inputs/receptor.pdbqt", **receptor},
        "ligand": {"source": source["iclepertin_input.sdf"], "pdbqt": "inputs/iclepertin.pdbqt", **ligand,
                   "method": archive["starting_pose"] + " Use the same F-2 Meeko ligand settings and map checks."},
        "native_reference": {**source["iclepertin_native.sdf"], **reference_mapping(start, native, archive),
                             "method": archive["native_atom_mapping"]},
        "atom_map": "inputs/atom_map.tsv maps PDBQT serial to original zero-based, explicit-H ligand SDF index.",
        "control_inputs_if_gate_passes": controls,
        "outputs_sha256": {key: digest(value.encode("ascii")) for key, value in outputs.items()}}
    outputs["preparation_manifest.json"] = json.dumps(manifest, indent=2) + "\n"
    for key, value in outputs.items():
        file = HERE / key
        data = value.encode("ascii")
        if check:
            if data != file.read_bytes():
                raise ValueError(f"Regeneration mismatch for {key}.")
        else:
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_bytes(data)
    print("Verified 9J8D receptor, three deposited ions, iclepertin and four shared F-2 input hashes.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Regenerate into memory and verify byte equality.")
    main(parser.parse_args().check)

