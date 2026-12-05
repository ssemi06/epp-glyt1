"""Find project structures listed in the RAscore authors' ChEMBL splits."""
import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZipFile

import pandas as pd
from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
sys.path.insert(0, str(PARENT))
from screen import inputs


def canonical(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or not mol.GetNumAtoms():
        return None
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


def main():
    archive_path = HERE / "author_data.zip"
    if hashlib.sha256(archive_path.read_bytes()).hexdigest() != "f73b3028592ff95feeeb2f4e0285005d956976c810a3818fc399c20480979ef3":
        raise ValueError("Published RAscore archive differs")
    panel, _ = inputs()
    project = panel[["cohort", "molecule_id", "smiles", "representative", "new_scaffold_leader"]].copy()
    keys = {s: canonical(s) for s in project.smiles.unique()}
    project["structure_key"] = project.smiles.map(keys)
    if project.structure_key.isna().any():
        raise ValueError("Qualified candidate could not be read")
    matches, summary, observations, sets = [], [], {}, {}
    with ZipFile(archive_path) as archive, rdBase.BlockLogs():
        for split in ("train", "test"):
            data = pd.read_csv(archive.open(f"data/uspto_chembl_classification_{split}.csv"))
            data.columns = ["source_row", "source_smiles", "solved", "source_panel"]
            data["structure_key"] = data.source_smiles.map(canonical)
            good = data.dropna(subset=["structure_key"])
            sets[split] = set(good.structure_key)
            observations[split] = dict(rows=len(data), unparseable=int(data.structure_key.isna().sum()), distinct_canonical_graphs=len(sets[split]))
            joined = project.merge(good, on="structure_key", how="inner", validate="many_to_many")
            joined["author_split"] = split
            joined["exact_string"] = joined.source_smiles.eq(joined.smiles)
            matches.append(joined)
            for cohort, members in project.groupby("cohort", sort=False):
                part = joined.loc[joined.cohort.eq(cohort)]
                record = part.groupby("molecule_id", sort=False).solved.agg(["min", "max"])
                summary.append(dict(cohort=cohort, author_split=split, project_members=len(members), matched=len(record),
                                    matched_representatives=part.loc[part.representative, "molecule_id"].nunique(),
                                    exact_strings=part.loc[part.exact_string, "molecule_id"].nunique(),
                                    solved_only=int((record["min"] == 1).sum()), unsolved_only=int((record["max"] == 0).sum()),
                                    conflicting=int((record["min"] != record["max"]).sum())))
    rows = pd.concat(matches, ignore_index=True).drop(columns="source_panel")
    rows.to_csv(HERE / "project_label_matches.csv", index=False, lineterminator="\n")
    pd.DataFrame(summary).to_csv(HERE / "project_overlap.csv", index=False, lineterminator="\n")
    note = dict(graph_matching="Canonical isomeric RDKit SMILES of the full supplied graphs, preserving disconnected components, charge, isotope and encoded stereochemistry. No neutralization, tautomer or salt normalization. A structure with a different representation of these attributes may remain unmatched. Match is per cohort member; a matched training label means prior computational evidence.",
                rdkit_version=rdBase.rdkitVersion, author_chEMBL_splits=observations,
                distinct_canonical_graphs_in_both_author_splits=len(sets["train"] & sets["test"]),
                matched_rows=len(rows), project_scores_protocol_sha256=hashlib.sha256((PARENT / "protocol.json").read_bytes()).hexdigest(),
                output_sha256={f:hashlib.sha256((HERE / f).read_bytes()).hexdigest() for f in ("project_label_matches.csv", "project_overlap.csv")})
    (HERE / "overlap_manifest.json").write_text(json.dumps(note, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

