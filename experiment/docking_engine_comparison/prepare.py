"""Convert the frozen F-1 receptor/ligands to Vina PDBQT. Use --check to reproduce in memory."""

import argparse
from collections import Counter
import hashlib
from importlib.metadata import version
import json
from pathlib import Path

import meeko
import numpy as np
from rdkit import Chem, rdBase


HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parent
F1 = EXPERIMENT / "docking_8wfj/protocol.json"
OLD = EXPERIMENT / "docking_validation_followup"
STRUCTURE = OLD / "second_structure"
PARTIAL = {"A:99": "LEU", "A:243": "SER", "A:314": "ILE", "A:579": "CYS"}
AD_ELEMENT = {"A": "C", "C": "C", "N": "N", "NA": "N", "OA": "O", "SA": "S",
              "S": "S", "F": "F", "Cl": "Cl", "HD": "H"}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def file_info(path, expected):
    actual = digest(path.read_bytes())
    if actual != expected:
        raise ValueError(f"Source hash mismatch for {path.name}")
    return {"path": path.relative_to(EXPERIMENT).as_posix(), "sha256": actual}


def xyz(line):
    return tuple(float(line[i:i + 8]) for i in (30, 38, 46))


def atom_lines(pdbqt):
    return [line for line in pdbqt.splitlines() if line.startswith(("ATOM  ", "HETATM"))]


def molecule(path):
    with path.open("rb") as stream:
        mol, = Chem.ForwardSDMolSupplier(stream, removeHs=False)
    if mol is None or mol.GetNumConformers() != 1 or not mol.GetConformer().Is3D():
        raise ValueError(f"Expected a single 3-D molecule: {path}")
    return mol


def prepare_receptor(prep, source, ref):
    pdb = source.read_text(encoding="ascii")
    rec = atom_lines(pdb)
    if len(rec) != 4119 or any(line.startswith("HETATM") or line[21] != "A" for line in rec):
        raise ValueError("Frozen receptor inventory differs.")
    partial_info = {}
    for key, residue in PARTIAL.items():
        atoms = [line for line in rec if line[21] + ":" + line[22:26].strip() == key]
        if {a[12:16].strip() for a in atoms} != {"N", "CA", "C", "O", "CB"} or any(
                a[17:20] != residue for a in atoms):
            raise ValueError(f"Review truncated side chain {key}")
        distances = np.linalg.norm(np.array([xyz(a) for a in atoms])[:, None, :]
                                   - ref.GetConformer().GetPositions(), axis=2)
        partial_info[key] = {"deposited_residue": residue, "template": "ALA",
                             "closest_deposited_ligand_heavy_atom_A": round(float(distances.min()), 3)}
    polymer = meeko.Polymer.from_pdb_string(
        pdb, meeko.ResidueChemTemplates.create_from_defaults(), prep,
        set_template=dict.fromkeys(PARTIAL, "ALA"), allow_bad_res=False)
    pdbqt, flexible = meeko.PDBQTWriterLegacy.write_from_polymer(polymer)
    monomers = polymer.get_valid_monomers()
    if flexible or polymer.get_ignored_monomers() or len(monomers) != 518:
        raise ValueError("Rigid receptor must contain all 518 modeled residues.")
    result = atom_lines(pdbqt)
    original = Counter((line[17:26], xyz(line), line[76:78].strip()) for line in rec)
    retained = Counter((line[17:26], xyz(line), AD_ELEMENT[line.split()[-1]])
                       for line in result if AD_ELEMENT[line.split()[-1]] != "H")
    if original != retained:
        raise ValueError("Receptor heavy atom coordinates, elements, or residue assignments changed.")
    metadata = {
        "heavy_atoms": len(rec), "modeled_residues": len(monomers), "rigid": True,
        "polar_hydrogens": len(result) - len(rec),
        "heteroatoms": "Archived 8WFJ chain A contains only modeled protein. The 29 deposited W5F atoms were removed for F-1. No deposited ions, waters, or lipids are present.",
        "method": "Meeko 0.7.1 residue templates and H positions, Gasteiger partial charges and AD4 atom types. No heavy-atom relaxation. Verified equality of the full multiset of (chain/residue, element, XYZ) with archived F-1 PDB. F-1 GNINA and Vina can differ in typing, polar H and partial charges.",
        "partial_sidechains": partial_info,
        "partial_sidechain_treatment": "All four have exactly N, CA, C, O and CB observed. ALA templates parameterize those atoms and cap the truncated CB; original residue names/coordinates are retained, without adding missing heavy atoms or deleting residues.",
        "template_counts": dict(sorted(Counter(r.residue_template_key for r in monomers.values()).items())),
        "atom_type_counts": dict(sorted(Counter(l.split()[-1] for l in result).items()))}
    return pdbqt, metadata


def prepare_ligand(prep, key, mol):
    setup, = prep.prepare(mol)
    pdbqt, ok, error = meeko.PDBQTWriterLegacy.write_string(setup, add_index_map=True)
    if not ok:
        raise ValueError(error)
    atoms = {int(line[6:11]): line for line in atom_lines(pdbqt)}
    index_map = {}
    for line in pdbqt.splitlines():
        if line.startswith("REMARK INDEX MAP "):
            numbers = [int(i) for i in line.split()[3:]]
            for source_id, serial in zip(numbers[::2], numbers[1::2], strict=True):
                if serial in index_map or source_id - 1 in index_map.values():
                    raise ValueError(f"Duplicate Meeko index for {key}")
                index_map[serial] = source_id - 1
    if set(index_map) != set(atoms) or not {a.GetIdx() for a in mol.GetAtoms()
                                           if a.GetAtomicNum() != 1}.issubset(index_map.values()):
        raise ValueError(f"Incomplete atom map for {key}")
    records = []
    positions = mol.GetConformer().GetPositions()
    for serial, line in sorted(atoms.items()):
        idx = index_map[serial]
        element = mol.GetAtomWithIdx(idx).GetSymbol()
        if AD_ELEMENT[line.split()[-1]] != element or max(abs(positions[idx] - xyz(line))) > 0.000501:
            raise ValueError(f"Atom map, typing or coordinates differ for {key} atom {idx}")
        records.append(f"{key}\t{serial}\t{idx}\t{element}\n")
    heavy = Chem.RemoveHs(mol)
    smiles = Chem.MolToSmiles(heavy)
    rebuilt, = meeko.RDKitMolCreate.from_pdbqt_mol(meeko.PDBQTMolecule(pdbqt, skip_typing=True))
    if Chem.MolToSmiles(Chem.RemoveHs(rebuilt)) != smiles:
        raise ValueError(f"Meeko PDBQT roundtrip failed for {key}")
    formal = Chem.GetFormalCharge(heavy)
    partial = sum(float(l[70:76]) for l in atoms.values())
    if abs(partial - formal) > len(atoms) * .000501:
        raise ValueError(f"Rounded partial charges disagree with net formal charge for {key}")
    metadata = {"molecule_id": key, "source_heavy_atoms": heavy.GetNumAtoms(), "source_atoms": mol.GetNumAtoms(),
                "source_isomeric_smiles": smiles, "formal_charge": formal,
                "charged_atoms_sdf_index": {str(a.GetIdx()): a.GetFormalCharge() for a in mol.GetAtoms() if a.GetFormalCharge()},
                "pdbqt_atoms": len(atoms), "rounded_partial_charge_sum": round(partial, 3),
                "torsdof": int(next(l.split()[1] for l in pdbqt.splitlines() if l.startswith("TORSDOF ")))}
    return pdbqt, records, metadata


def native_map(start, reference):
    # SDF 3D readers assign an N tag to the protonated tertiary amine; CCD specifies only R at carbon.
    ligands = []
    for mol in (start, reference):
        heavy = Chem.RemoveHs(mol)
        ((nitrogen,),) = heavy.GetSubstructMatches(Chem.MolFromSmarts("[N+;X4;H1]"))
        heavy.GetAtomWithIdx(nitrogen).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        Chem.AssignStereochemistry(heavy, cleanIt=True, force=True)
        carbons = [label for i, label in Chem.FindMolChiralCenters(heavy, includeUnassigned=True)
                   if heavy.GetAtomWithIdx(i).GetAtomicNum() == 6]
        if carbons != ["R"] or heavy.GetNumHeavyAtoms() != 29:
            raise ValueError("Native carbon stereochemistry or heavy-atom count differs.")
        ligands.append(heavy)
    query, target = ligands
    if Chem.MolToSmiles(query) != Chem.MolToSmiles(target):
        raise ValueError("ALX-5407 input and reference charge state/stereochemistry differ.")
    mapping = target.GetSubstructMatch(query, useChirality=True)
    if len(mapping) != 29:
        raise ValueError("Missing native graph mapping.")
    return list(mapping)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Regenerate into memory and compare all archived files")
    args = parser.parse_args()
    frozen = json.loads(F1.read_text(encoding="utf-8"))
    structure = json.loads((STRUCTURE / "manifest.json").read_text(encoding="utf-8"))
    hashes = structure["outputs_sha256"]
    receptor = STRUCTURE / "receptor.pdb"
    native = STRUCTURE / "alx5407_input.sdf"
    reference = STRUCTURE / "alx5407_native.sdf"
    reference_info = file_info(reference, hashes[reference.name])
    rec_info = file_info(receptor, frozen["receptor_sha256"])
    jobs = [("ALX-5407", native, hashes[native.name], "ALX5407")]
    for row in frozen["controls"]:
        key = row["molecule_id"]
        jobs.append((key, OLD / "controls" / f"{key}.sdf", row["sdf_sha256"], key))
    prep = meeko.MoleculePreparation(charge_model="gasteiger")
    pdbqt, stats = prepare_receptor(prep, receptor, molecule(reference))
    outputs = {"inputs/receptor.pdbqt": pdbqt}
    atom_map = ["molecule_id\tpdbqt_serial\tsdf_index\telement\n"]
    ligands = []
    for key, path, frozen_hash, stem in jobs:
        source = file_info(path, frozen_hash)
        mol = molecule(path)
        pdbqt, records, stat = prepare_ligand(prep, key, mol)
        filename = f"inputs/{stem}.pdbqt"
        outputs[filename] = pdbqt
        ligands.append({**stat, "source": source, "pdbqt": filename})
        atom_map.extend(records)
    outputs["inputs/atom_map.tsv"] = "".join(atom_map)
    reference_info.update({
        "method": "8WFJ cryo-EM W5F heavy-atom coordinates with archived zwitterionic graph. Independent F-1 redock start from seeded ETKDGv3/MMFF94s. All 29 heavy atoms are in the receptor frame.",
        "input_to_reference_index": native_map(molecule(native), molecule(reference)),
        "index_definition": "At each zero-based start heavy-atom SDF index, value gives one matching zero-based reference index. The seed and reference SDFs list all heavy atoms first. Equivalent groups (including carboxylate O atoms) require symmetry-aware RMSD across mappings; do not fit or align poses."})
    manifest = {"source_root": "experiment/", "versions": {"meeko": version("meeko"), "rdkit": rdBase.rdkitVersion,
                                                          "gemmi": version("gemmi")},
                "receptor": {"source": rec_info, "pdbqt": "inputs/receptor.pdbqt", **stats},
                "ligand_method": "Frozen explicit-H input SDF conformers and ionization states. Meeko default ligand flexibility, Gasteiger charges, AD4 atom types, nonpolar H merged. Verified source SDF coordinates for every written atom (0.000501 A/axis), atom coverage, net charge and isomeric SMILES by PDBQT roundtrip.",
                "ligands": ligands, "native_reference": reference_info,
                "atom_map": "inputs/atom_map.tsv maps each output serial to the original zero-based, explicit-H source SDF atom index. Includes retained donor hydrogens; filter element != H for heavy RMSD.",
                "outputs_sha256": {n: digest(s.encode("ascii")) for n, s in outputs.items()}}
    outputs["preparation_manifest.json"] = json.dumps(manifest, indent=2) + "\n"
    for name, data in outputs.items():
        path = HERE / name
        content = data.encode("ascii")
        if args.check:
            if content != path.read_bytes():
                raise ValueError(f"Reproduction mismatch: {name}")
        else:
            path.parent.mkdir(exist_ok=True, parents=True)
            path.write_bytes(content)
    print(f"Verified {len(ligands)} ligands, {stats['heavy_atoms']} receptor heavy atoms and native reference mapping.")


if __name__ == "__main__":
    main()
