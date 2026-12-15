"""Section 5 support: RDKit descriptors for the three fixed-ADMET finalists and bitopertin,
plus the 8WFJ pocket residues their already-computed poses touch.

Nothing is docked or refit here. Descriptors come from RDKit on the stored SMILES; pocket
contacts are read off the archived GNINA top poses with the same 4 A heavy-atom contact
definition and the same frozen shared-residue rule used in sections 7 and 10. Pocket
contact lists are geometric observations only - the 8WFJ control AUROC is 0.50, so they
carry no claim about binding or potency.
"""
import json
from pathlib import Path
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
RDLogger.DisableLog("rdApp.*")

from docking_8wfj.inspect_site import CONTACT_A, receptor_heavy_atoms, pocket_contacts
from week3_docking.assess_pose import read_poses

MOLECULES = [
    ("CHEMBL4931612", "fixed_ADMET_rank1", EXP / "docking_8wfj_admet_finalists" / "poses" / "CHEMBL4931612.sdf"),
    ("CHEMBL4575765", "fixed_ADMET_rank2", EXP / "docking_8wfj_admet_finalists" / "poses" / "CHEMBL4575765.sdf"),
    ("CHEMBL3717903", "fixed_ADMET_rank3", EXP / "docking_8wfj_admet_finalists" / "poses" / "CHEMBL3717903.sdf"),
    ("CHEMBL1171829", "reference_bitopertin", None),
]
MIN_SHARED = 9


def smiles_lookup():
    import csv
    found = {}
    for path, id_col, smi_col in (
        (EXP / "selection_audit" / "admet_finalists.csv", "molecule_id", "smiles"),
        (EXP / "screening" / "reference.csv", "molecule_id", "smiles"),
    ):
        with path.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                found.setdefault(row[id_col], row[smi_col])
    return found


def describe(smiles):
    mol = Chem.MolFromSmiles(smiles)
    scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
    generic = Chem.MolToSmiles(MurckoScaffold.MakeScaffoldGeneric(
        MurckoScaffold.GetScaffoldForMol(mol)))
    basic_n = sum(
        1 for a in mol.GetAtoms()
        if a.GetSymbol() == "N" and a.GetTotalNumHs() + a.GetDegree() == 3
        and not a.GetIsAromatic()
        and not any(nb.GetSymbol() == "C" and any(
            b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(nb).GetSymbol() == "O"
            for b in nb.GetBonds()) for nb in a.GetNeighbors())
    )
    return {
        "smiles": smiles,
        "mw_da": round(Descriptors.MolWt(mol), 2),
        "clogp": round(Descriptors.MolLogP(mol), 2),
        "tpsa_A2": round(rdMolDescriptors.CalcTPSA(mol), 2),
        "hbd": rdMolDescriptors.CalcNumHBD(mol),
        "hba": rdMolDescriptors.CalcNumHBA(mol),
        "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "rings": rdMolDescriptors.CalcNumRings(mol),
        "aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "fraction_csp3": round(rdMolDescriptors.CalcFractionCSP3(mol), 3),
        "stereocentres": len(Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)),
        "tertiary_aliphatic_amines": basic_n,
        "murcko_scaffold": scaffold,
        "murcko_generic_framework": generic,
    }


def main():
    smiles = smiles_lookup()
    native, = read_poses(EXP / "docking_validation_followup" / "second_structure" / "alx5407_native.sdf")
    protein, residues = receptor_heavy_atoms()
    reference, _ = pocket_contacts(native.GetConformer().GetPositions(), protein, residues)

    def label(res):
        chain, number, insertion, name = res
        return f"{name}{number}{insertion}"

    out = {
        "contact_definition_A": CONTACT_A,
        "frozen_rule": f"shared native residues >= {MIN_SHARED} (identical to sections 7 and 10)",
        "reference_ligand": "ALX-5407 in 8WFJ",
        "reference_contact_residues": sorted(label(r) for r in reference),
        "reference_contact_count": len(reference),
        "reading": (
            "Pocket contacts are geometry only. The 8WFJ strong/weak control AUROC is 0.50 for "
            "both Vina and GNINA, so a shared-residue count is not evidence of affinity or of "
            "selectivity, and it did not enter candidate ranking."
        ),
        "molecules": {},
    }

    for mid, role, pose_path in MOLECULES:
        if mid not in smiles:
            raise ValueError(f"No SMILES on file for {mid}")
        rec = {"role": role}
        rec.update(describe(smiles[mid]))
        if pose_path is None:
            rec["pocket"] = {
                "status": "not docked",
                "note": "Bitopertin has no 8WFJ pose in this project; the control panel of four did not include it.",
            }
        else:
            with pose_path.open("rb") as handle:
                mol = next(Chem.ForwardSDMolSupplier(handle, sanitize=False, removeHs=False))
            heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
            xyz = mol.GetConformer().GetPositions()[heavy]
            contacts, closest = pocket_contacts(xyz, protein, residues)
            shared = reference & contacts
            rec["pocket"] = {
                "status": "GNINA top pose, archived",
                "source": str(pose_path.relative_to(EXP)).replace("\\", "/"),
                "contact_residues": sorted(label(r) for r in contacts),
                "contact_count": len(contacts),
                "shared_with_reference": sorted(label(r) for r in shared),
                "shared_native_residues": len(shared),
                "meets_frozen_shared_rule": bool(len(shared) >= MIN_SHARED),
                "closest_protein_ligand_heavy_A": round(float(closest), 4),
            }
        out["molecules"][mid] = rec

    (HERE / "structure_pocket_profile.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    for mid, rec in out["molecules"].items():
        p = rec["pocket"]
        shared = p.get("shared_native_residues", "-")
        print(f"{mid:15s} TPSA {rec['tpsa_A2']:6.2f}  HBD {rec['hbd']}  HBA {rec['hba']}  "
              f"RotB {rec['rotatable_bonds']}  Fsp3 {rec['fraction_csp3']:.3f}  "
              f"basicN {rec['tertiary_aliphatic_amines']}  shared {shared}")
        print(f"{'':15s} Murcko {rec['murcko_scaffold']}")
        if "shared_with_reference" in p:
            print(f"{'':15s} shared residues: {', '.join(p['shared_with_reference'])}")
    print(f"\nreference ({out['reference_contact_count']}): {', '.join(out['reference_contact_residues'])}")


if __name__ == "__main__":
    main()
