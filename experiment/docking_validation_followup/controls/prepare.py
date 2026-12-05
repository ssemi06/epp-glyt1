"""Prepare the four measured JAR-cell controls for the conditional docking challenge."""

import hashlib
import json
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import Descriptors

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path.insert(0, str(EXP / "week3_docking"))
from prepare_ligands import MORGAN, ligand_from_smiles, stereo_details

ASSAY = "CHEMBL2328380"
DOCUMENT = "CHEMBL2321762"
PRIMARY = "https://doi.org/10.1016/j.bmcl.2013.01.006"
PIPERAZINE = Chem.MolFromSmarts("CCCS(=O)(=O)N1CCN([#6])CC1")
TERTIARY_AMINE = Chem.MolFromSmarts("[N;X3;H0;+0]([C;X4])([C;X4])[C;X4]")
# Chemotype drawings and printed uptake IC50 values independently read from Cioffi et al.
PRINTED = {
    "CHEMBL2324158": ("7", "Table 1 and Figure 3", 15.1),
    "CHEMBL2324167": ("23", "Table 1", 22.7),
    "CHEMBL2324481": ("30", "Figure 3", 2445.0),
    "CHEMBL2324484": ("33", "Figure 4", 661.0),
}


def identity(smiles):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles), isomericSmiles=False)


def inspect_row(row, train_parents, old_parents):
    if not (row.assay_review == "accepted_direct_human_uptake" and row.standard_type == "IC50"
            and row.standard_relation == "=" and row.standard_units == "nM"):
        return "endpoint_or_relation", None
    valid = row.first_exclusion == "included" or row.all_exclusions == "same_structure_multiple_assay_contexts"
    if not valid:
        return "other_quality_flag", None
    key = identity(row.smiles)
    if key in train_parents or key in old_parents:
        return "prior_train_or_docked_parent", None
    if 100 < row.standard_value < 500:
        return "intermediate_IC50", None
    mol = Chem.MolFromSmiles(row.smiles)
    if stereo_details(mol):
        return "unspecified_stereochemistry", None
    sites = {atoms[0] for atoms in mol.GetSubstructMatches(TERTIARY_AMINE)}
    if (len(sites) != 1 or not mol.HasSubstructMatch(PIPERAZINE)
            or any(a.GetFormalCharge() for a in mol.GetAtoms())):
        return "outside_shared_single_aliphatic_tertiary_amine_model", None
    return "eligible", sites.pop()


def main():
    samples = pd.read_csv(EXP / "data/measurement_audit.csv", keep_default_na=False)
    samples = samples.loc[samples.assay_id.eq(ASSAY) & samples.document_id.eq(DOCUMENT)].copy()
    samples["standard_value"] = pd.to_numeric(samples.standard_value, errors="raise")
    split = pd.read_csv(EXP / "model_results/splits.csv")
    train = split.loc[split.split.eq("train")]
    train_parents = set(train.smiles.map(identity))
    if len(train) != 213:
        raise ValueError("The archived 2D training population changed")
    previous = pd.read_csv(EXP / "week3_docking/panels/panel.csv")
    old_parents = set(previous.smiles.map(identity))
    split_by_parent = dict(zip(split.smiles.map(identity), split.split))
    decisions, eligible = [], {}
    for row in samples.itertuples():
        decision, site = inspect_row(row, train_parents, old_parents)
        decisions.append({"molecule_id": row.molecule_id, "activity_id": row.activity_id,
                          "standard_value": row.standard_value, "standard_relation": row.standard_relation,
                          "standard_units": row.standard_units, "curation_status": row.first_exclusion,
                          "eligibility": decision})
        if decision != "eligible":
            continue
        parent = Chem.MolFromSmiles(row.smiles)
        mol = Chem.Mol(parent)
        nitrogen = mol.GetAtomWithIdx(site)
        nitrogen.SetNumExplicitHs(1)
        nitrogen.SetFormalCharge(1)
        Chem.SanitizeMol(mol)
        number, locator, ic50 = PRINTED[row.molecule_id]
        if ic50 != row.standard_value or row.molecule_id in eligible:
            raise ValueError(f"Ambiguous record or disagreement with primary paper for {row.molecule_id}")
        eligible[row.molecule_id] = {
            "molecule_id": row.molecule_id, "role": "strong" if ic50 <= 100 else "weak", "ic50_nM": ic50,
            "paper_compound": number, "paper_locator": locator, "activity_id": row.activity_id,
            "assay_id": ASSAY, "document_id": DOCUMENT, "curation_status": row.first_exclusion,
            "prior_2d_split": split_by_parent.get(identity(row.smiles), "excluded_from_2d_corpus"),
            "smiles": row.smiles, "docking_smiles": Chem.MolToSmiles(mol), "input_charge": 1,
            "protonated_source_atom_index_0based": site, "parent_mw_Da": Descriptors.MolWt(parent),
            "activity_url": f"https://www.ebi.ac.uk/chembl/api/data/activity/{row.activity_id}.json",
        }
    if set(eligible) != set(PRINTED) or len({identity(x["smiles"]) for x in eligible.values()}) != 4:
        raise ValueError("Review four independent primary-source controls")
    scores = []
    fps = {mid: MORGAN.GetFingerprint(Chem.MolFromSmiles(r["smiles"])) for mid, r in eligible.items()}
    for strong in (r for r in eligible.values() if r["role"] == "strong"):
        for weak in (r for r in eligible.values() if r["role"] == "weak"):
            a, b = strong["molecule_id"], weak["molecule_id"]
            t = DataStructs.TanimotoSimilarity(fps[a], fps[b])
            mw = abs(strong["parent_mw_Da"] - weak["parent_mw_Da"])
            scores.append((-t, mw, int(a[6:]), int(b[6:]), a, b))
    selected, used = [], set()
    for neg_t, mw, _, _, a, b in sorted(scores):
        if a in used or b in used:
            continue
        pair = 1 + len(selected) // 2
        for mid in (a, b):
            record = eligible[mid]
            sdf = HERE / (mid + ".sdf")
            output = ligand_from_smiles(record["docking_smiles"], mid)
            with sdf.open("w", encoding="ascii", newline="\n") as f, Chem.SDWriter(f) as writer:
                writer.write(output)
            with sdf.open("rb") as f:
                reread = next(Chem.ForwardSDMolSupplier(f, removeHs=True))
            if Chem.MolToSmiles(reread) != record["docking_smiles"] or not reread.GetConformer().Is3D():
                raise ValueError(f"Charged stereochemical graph changed on SDF serialization: {mid}")
            selected.append({**record, "control_pair": pair, "pair_tanimoto": -neg_t, "pair_mw_difference_Da": mw,
                             "sdf_file": sdf.name, "sdf_sha256": hashlib.sha256(sdf.read_bytes()).hexdigest()})
        used.update([a, b])
    pd.DataFrame(decisions).sort_values("activity_id").to_csv(HERE / "eligibility.csv", index=False)
    pd.DataFrame(selected).to_csv(HERE / "panel.csv", index=False)
    metadata = {
        "training_rows_checked": len(train), "distinct_training_stereo_blind_parents": len(train_parents),
        "scope": "Four previously undocked parents from one N-propylsulfonylpiperazine-benzamide series. One exact human GlyT1a/JAR-cell uptake assay in Cioffi et al. (2013). This series and publication differ from the week-3 Walter et al. controls. Labels select measured controls; no GNINA predictions enter selection.",
        "assay": f"https://www.ebi.ac.uk/chembl/api/data/assay/{ASSAY}.json", "paper": PRIMARY,
        "pubmed": "https://pubmed.ncbi.nlm.nih.gov/23380375/",
        "provenance_discrepancy": "Primary article reports [14C]glycine; the ChEMBL assay description says [3H]glycine. The human JAR uptake endpoint and all four concentrations were cross-checked against the publication.",
        "exclusion": "Drop stereo-blind connectivity matches to all 213 parameter-training structures and all 11 prior candidate/control parents, unresolved stereo, other ChEMBL quality flags, non-exact values, intermediate values, and parents without the specified single aliphatic tertiary-amine site. All four chemical structures have records in the same assay.",
        "curation_exception": "Two strong compounds were excluded from the original 2D corpus solely because their structures occurred in multiple assay contexts. For this single-assay ranking, only the named assay's exact measurement is used once, not an across-context aggregation or corroboration. The two weak parents previously belonged to the 2D validation split; their labels were used in 2D model selection. Related analogs from this paper are present in the 2D corpus. GNINA training overlaps have not been fully audited.",
        "microstate_model": "Common +1 hypothesis on the nonsulfonylated piperazine nitrogen, once per input. Remaining aniline, amide and sulfonamide groups retain the deposited state. No experimental microscopic pKa or bound-state protonation is assigned. A second saturated tertiary amine (e.g., compound 38) fails the one-site comparability rule.",
        "pairing": "Choose disjoint pairs by descending achiral whole-parent Morgan(radius=2,2048 bits) Tanimoto, then ascending absolute molecular-weight difference and numeric strong/weak ChEMBL IDs. Uses source parents for similarity; all docking inputs use the +1 hypothesis.",
        "challenge": "Top CNNscore pose per ligand, compare its CNNaffinity. At least 3/4 cross-class concordance with half credit for ties and both prespecified matched pairs strictly strong > weak. Only run if parent validation gates permit. Two matched pairs are a small chemical-series challenge, not a population estimate.",
        "geometry": "Same archived ligand_from_smiles helper. Generate one ETKDGv3 conformer from the charged SMILES at a common fixed seed and minimize with MMFF94s.", "seed": 20261122, "rdkit": rdBase.rdkitVersion,
    }
    (HERE / "manifest.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf8")
    print(pd.DataFrame(selected)[["control_pair", "molecule_id", "role", "ic50_nM", "pair_tanimoto", "input_charge"]].to_string(index=False))


if __name__ == "__main__":
    main()
