"""Compute a single coverage-maximizing fallback for CHEMBL195 without changing the locked panel."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs

HERE = Path(__file__).resolve().parent
DESIGN = HERE.parent / "docking_selection_design"
sys.path.insert(0, str(DESIGN))
sys.path.insert(0, str(HERE.parent / "week3_docking"))
from coverage import load_inputs, neighborhoods
from prepare_ligands import SEED, ligand_from_smiles


def counts(covered, selected, frame):
    unselected = ~selected
    count = int(np.count_nonzero(covered & unselected))
    remaining = int(unselected.sum())
    return {"panel": int(selected.sum()), "scaffolds": int(frame.loc[selected, "scaffold"].nunique()),
            "covered_all": int(covered.sum()), "covered_unselected": count, "unselected": remaining,
            "percent_covered_unselected": 100 * count / remaining, "half_target_met": 2 * count >= remaining}


def main():
    version, frame, initial, fps = load_inputs()
    panel = pd.read_csv(DESIGN / "recommended_panel.csv")
    locked = frame.molecule_id.isin(panel.molecule_id).to_numpy()
    excluded = frame.molecule_id.eq("CHEMBL195").to_numpy()
    if not (locked.sum() == 579 and excluded.sum() == 1 and (locked & excluded).any()
            and not (initial & excluded).any() and np.all(locked[initial])):
        raise ValueError("Frozen original or expanded cohort differs.")
    kept = locked & ~excluded
    graph = neighborhoods(fps)
    base = np.asarray(graph[kept].sum(axis=0)).ravel() > 0
    gains = graph @ (~base).astype(np.int32)
    eligible = np.flatnonzero(~kept & ~excluded & ~frame.scaffold.isin(frame.loc[kept, "scaffold"]).to_numpy())
    max_gain = int(gains[eligible].max())
    tied = eligible[gains[eligible] == max_gain]
    pick = int(tied[0])
    row = frame.iloc[pick]
    replacement = kept.copy()
    replacement[pick] = True
    fallback_neighbors = np.asarray(DataStructs.BulkTanimotoSimilarity(fps[pick], fps)) >= 0.50
    original_neighbors = np.asarray(DataStructs.BulkTanimotoSimilarity(fps[np.flatnonzero(excluded)[0]], fps)) >= 0.50
    prep = ligand_from_smiles(row.smiles, row.molecule_id)
    source = Chem.MolFromSmiles(row.smiles)
    recovered = Chem.RemoveHs(Chem.MolFromMolBlock(Chem.MolToMolBlock(prep), removeHs=False))
    if (recovered is None or not prep.GetConformer().Is3D() or recovered.GetNumHeavyAtoms() != source.GetNumHeavyAtoms()
            or Chem.GetFormalCharge(recovered) != Chem.GetFormalCharge(source)
            or not recovered.HasSubstructMatch(source, useChirality=True)):
        raise ValueError("Prepared replacement does not preserve the input structure.")
    original_stats = counts(base | original_neighbors, locked, frame)
    replacement_stats = counts(base | fallback_neighbors, replacement, frame)
    if original_stats["covered_unselected"] != 12197 or (base | fallback_neighbors).sum() - base.sum() != max_gain:
        raise ValueError("Independent and frozen coverage counts differ.")
    record = {"status": "proposed only", "unusable_id": "CHEMBL195", "rdkit": version, "threshold": 0.5,
              "source_panel_size": 579, "existing_docked": int(initial.sum()), "backup_id": row.molecule_id,
              "qualified_rank": int(row.qualified_rank), "rf_pic50": float(row.predicted_pIC50),
              "smiles": row.smiles, "scaffold": row.scaffold, "newly_covered_parents": max_gain,
              "eligible_ties_at_max_gain": len(tied), "etkdg_seed": SEED, "original_3d_protocol_passed": True,
              "retained_only": counts(base, kept, frame), "original_panel": original_stats,
              "proposed_panel": replacement_stats}
    text = json.dumps(record, indent=2) + "\n"
    (HERE / "backup_proposal.json").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
