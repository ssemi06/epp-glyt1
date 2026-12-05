"""Prepare same-assay controls and week-1 candidates before running GNINA."""

import hashlib
import json
from pathlib import Path

import pandas as pd
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import AllChem, Descriptors, rdFingerprintGenerator


HERE = Path(__file__).resolve().parent
EXP = HERE.parent
PANELS = HERE / "panels"
SEED = 20261122
PER_CLASS = 3
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)


def ligand_from_smiles(smiles, name):
    """Return one explicit-H 3D molecule embedded independently of any reference pose."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    options = AllChem.ETKDGv3()
    options.randomSeed = SEED
    options.numThreads = 1
    if AllChem.EmbedMolecule(mol, options) != 0:
        raise ValueError(f"ETKDGv3 embedding failed for {name}")
    if not AllChem.MMFFHasAllMoleculeParams(mol):
        raise ValueError(f"Missing MMFF94s parameters for {name}")
    if AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s", maxIters=1000) != 0:
        raise ValueError(f"MMFF94s did not converge for {name}")
    mol.SetProp("_Name", name)
    return mol


def stereo_details(mol):
    info = Chem.FindPotentialStereo(mol)
    return [(str(x.type), x.centeredOn) for x in info if x.specified != Chem.StereoSpecified.Specified]


def choose_controls():
    curated = pd.read_csv(EXP / "data/curated.csv")
    splits = pd.read_csv(EXP / "model_results/splits.csv", usecols=["molecule_id", "split"])
    audit = pd.read_csv(EXP / "data/measurement_audit.csv")
    source = curated.merge(splits, on="molecule_id", validate="one_to_one")
    source = source.loc[source.n_measurements.eq(1) & source.split.isin(["validation", "test"])].copy()
    source["activity_id"] = source.activity_ids.astype(int)
    source = source.merge(audit[["activity_id", "assay_id", "document_id", "smiles", "standard_value",
                                "standard_relation", "standard_type", "standard_units", "first_exclusion"]],
                          on=["activity_id", "assay_id", "document_id", "smiles"], validate="one_to_one")
    if not (source.standard_relation.eq("=") & source.standard_type.eq("IC50") &
            source.standard_units.eq("nM") & source.first_exclusion.eq("included")).all():
        raise ValueError("Holdout control source includes an ineligible measurement")
    source = source.loc[source.smiles.map(lambda s: not stereo_details(Chem.MolFromSmiles(s)))].copy()
    source["role"] = "intermediate"
    source.loc[source.standard_value.le(100), "role"] = "strong"
    source.loc[source.standard_value.ge(500), "role"] = "weak"
    counts = source.groupby(["assay_id", "document_id", "role"]).size().unstack(fill_value=0).reset_index()
    counts["smaller_class"] = counts[["strong", "weak"]].min(axis=1)
    viable = counts.loc[counts.smaller_class.ge(PER_CLASS)].sort_values(
        ["smaller_class", "assay_id"], ascending=[False, True])
    if viable.empty:
        raise ValueError("No assay has three eligible exact controls of each class")
    selected_assay = viable.iloc[0]
    if (selected_assay.assay_id, selected_assay.document_id) != ("CHEMBL924334", "CHEMBL1139759"):
        raise ValueError("Review human uptake assay provenance for the new control series")
    eligible = source.loc[source.assay_id.eq(selected_assay.assay_id) & source.role.ne("intermediate")].copy()
    eligible = eligible.set_index("molecule_id")
    mols = {i: Chem.MolFromSmiles(s) for i, s in eligible.smiles.items()}
    fps = {i: MORGAN.GetFingerprint(mol) for i, mol in mols.items()}
    weights = {i: Descriptors.MolWt(mol) for i, mol in mols.items()}
    options = []
    for strong in eligible.index[eligible.role.eq("strong")]:
        for weak in eligible.index[eligible.role.eq("weak")]:
            sim = DataStructs.TanimotoSimilarity(fps[strong], fps[weak])
            delta = abs(weights[strong] - weights[weak])
            options.append((-sim, delta, int(strong[6:]), int(weak[6:]), strong, weak))
    selected, seen = [], set()
    for neg_sim, delta, _, _, strong, weak in sorted(options):
        if strong in seen or weak in seen:
            continue
        pair_number = len(selected) // 2 + 1
        for member in [strong, weak]:
            row = eligible.loc[member]
            selected.append({"molecule_id": member, "role": row.role, "control_pair": pair_number,
                             "pair_tanimoto": -neg_sim, "pair_mw_difference_da": delta,
                             "observed_ic50_nM": row.standard_value, "observed_pic50": row.pIC50,
                             "split": row.split, "activity_id": row.activity_id, "assay_id": row.assay_id,
                             "document_id": row.document_id, "smiles": row.smiles,
                             "source_url": f"https://www.ebi.ac.uk/chembl/api/data/activity/{row.activity_id}.json"})
            seen.add(member)
        if pair_number == PER_CLASS:
            break
    return selected, counts


def week1_candidates():
    week1 = pd.read_csv(EXP / "week1_diversity/comparison.csv")
    result = []
    for mid, rows in week1.groupby("molecule_id", sort=False):
        if rows[["smiles", "rf_pic50", "chemprop_pic50"]].drop_duplicates().shape[0] != 1:
            raise ValueError(f"Week-1 ID maps to inconsistent structure or model outputs: {mid}")
        row = rows.iloc[0]
        result.append({"molecule_id": mid, "role": "candidate", "smiles": row.smiles,
                       "week1_positions": "|".join(f"{r.group}:{r.position}" for r in rows.itertuples()),
                       "rf_pic50": row.rf_pic50, "chemprop_pic50": row.chemprop_pic50,
                       "source_url": f"https://www.ebi.ac.uk/chembl/api/data/molecule/{mid}.json"})
    return result


def main():
    PANELS.mkdir(parents=True, exist_ok=True)
    controls, counts = choose_controls()
    panel = controls + week1_candidates()
    if len({r["molecule_id"] for r in panel}) != len(panel):
        raise ValueError("Control and candidate IDs must be distinct")
    for row in panel:
        mid = row["molecule_id"]
        parent = Chem.MolFromSmiles(row["smiles"])
        unresolved = stereo_details(parent)
        mol = ligand_from_smiles(row["smiles"], mid)
        row["formal_charge"] = Chem.GetFormalCharge(parent)
        row["unspecified_stereo_count"] = len(unresolved)
        row["unspecified_stereo_zero_indexed"] = "|".join(f"{kind}:{idx}" for kind, idx in unresolved)
        row["sdf_file"] = f"panels/{mid}.sdf"
        path = HERE / row["sdf_file"]
        with path.open("w", encoding="ascii", newline="\n") as handle, Chem.SDWriter(handle) as writer:
            writer.write(mol)
        with path.open("rb") as handle:
            parsed = next(Chem.ForwardSDMolSupplier(handle, removeHs=False))
        fixed_stereo = Chem.RemoveHs(parsed)
        if not fixed_stereo.HasSubstructMatch(parent, useChirality=True) or parent.GetNumAtoms() != fixed_stereo.GetNumAtoms():
            raise ValueError(f"Structure or specified stereochemistry changed on disk for {mid}")
        row["sdf_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()

    table = pd.DataFrame(panel)
    table["activity_id"] = table.activity_id.astype("Int64")
    table["control_pair"] = table.control_pair.astype("Int64")
    table.to_csv(PANELS / "panel.csv", index=False)
    counts.to_csv(PANELS / "assay_counts.csv", index=False)
    manifest = {
        "control_source": "All curated ChEMBL 37 human GlyT1 uptake structures, retaining original validation/test split, one exact nM IC50 measurement and fully specified RDKit potential stereochemistry.",
        "thresholds_nM": {"strong_at_or_below": 100, "weak_at_or_above": 500},
        "assay_selection": "Select one assay with the greatest smaller-class count, ties by assay ID. Require at least three parents per class.",
        "control_pairing": "Greedy matching of three disjoint strong/weak pairs by highest whole-parent achiral Morgan r2/2048 Tanimoto, then smallest absolute RDKit MolWt difference, then ascending numerical strong and weak ChEMBL ID.",
        "assay_id": "CHEMBL924334", "document_id": "CHEMBL1139759",
        "published_assay": "Walter et al., same human BE(2)-C cell [14C]glycine reuptake protocol; the weak group is relatively weaker in that functional assay.",
        "source_article": "https://doi.org/10.1016/j.bmcl.2007.06.074",
        "source_assay": "https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL924334.json",
        "separation": "The frozen 2D models did not train on these control structures; their validation/test split labels are preserved. Derivation of GNINA training data was not audited for overlaps.",
        "candidate_source": "Union of all positions in both primary Week-1 panels, with shared IDs prepared and scored once.",
        "geometry": "One ETKDGv3 conformer per source isomeric SMILES, explicit H, seed 20261122, one thread, MMFF94s optimization to convergence (maxIters=1000). The same function generates iclepertin's starting conformer. Source formal charges retained without pH-dependent protomer enumeration; an unspecified stereogenic element has one seeded spatial realization.",
        "rdkit_version": rdBase.rdkitVersion, "control_parents": len(controls), "candidate_parents": len(panel) - len(controls),
    }
    (PANELS / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf8")
    print(table[["molecule_id", "role", "control_pair", "observed_ic50_nM", "unspecified_stereo_count"]].to_string(index=False))


if __name__ == "__main__":
    main()
