"""Compare the archive's three GlyT1 candidates with an activity-bounded, diverse panel."""

import json
import math
import sys
from functools import cache
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, rdBase

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
sys.path.insert(0, str(EXP / "feedback"))
from selection_diagnostics import MORGAN, load_candidates


def select_diverse(candidates, size, fold, similarities):
    # Indices follow qualified_rank, so argmin resolves exact ties in archive order.
    threshold = candidates.at[0, "predicted_pIC50"] - math.log10(fold)
    in_band = candidates.predicted_pIC50 >= threshold
    picks = [0]
    nearest = similarities(0).copy()
    while len(picks) < size:
        used_scaffolds = candidates.loc[picks, "scaffold"]
        available = np.flatnonzero(in_band & ~candidates.scaffold.isin(used_scaffolds))
        if not len(available):
            raise ValueError(f"Fewer than {size} distinct scaffolds in the {fold}-fold band")
        pick = int(available[np.argmin(nearest[available])])
        picks.append(pick)
        nearest = np.maximum(nearest, similarities(pick))
    band = {
        "max_predicted_ic50_fold": fold,
        "rf_pic50_floor": float(threshold),
        "eligible_parents": int(in_band.sum()),
        "eligible_scaffolds": int(candidates.loc[in_band, "scaffold"].nunique()),
        "eligible_with_local_motif": int(candidates.loc[in_band, "shared_local_motif"].sum()),
        "eligible_with_original_18_atom_motif": int(candidates.loc[in_band, "original_18_atom_motif"].sum()),
    }
    return picks, band


def summarize_panel(candidates, picks, similarities, cutoff):
    rows = candidates.iloc[picks]
    pairs = []
    for (a, i), (b, j) in combinations(enumerate(picks, start=1), 2):
        pairs.append({"position_a": a, "position_b": b, "molecule_a": candidates.at[i, "molecule_id"],
                      "molecule_b": candidates.at[j, "molecule_id"], "tanimoto": float(similarities(i)[j])})
    within_panel = [pair["tanimoto"] for pair in pairs]
    covered = np.maximum.reduce([similarities(i) for i in picks]) >= cutoff
    summary = {
        "molecule_ids": rows.molecule_id.tolist(),
        "distinct_scaffolds": int(rows.scaffold.nunique()),
        "selected_with_local_motif": int(rows.shared_local_motif.sum()),
        "selected_with_original_18_atom_motif": int(rows.original_18_atom_motif.sum()),
        "mean_pair_tanimoto": float(np.mean(within_panel)),
        "max_pair_tanimoto": max(within_panel),
        "mean_rf_pic50": float(rows.predicted_pIC50.mean()),
        "min_rf_pic50": float(rows.predicted_pIC50.min()),
        "mean_chemprop_pic50": float(rows.chemprop_pIC50.mean()),
        "min_chemprop_pic50": float(rows.chemprop_pIC50.min()),
        "covered_qualified_parents": int(covered.sum()),
        "covered_qualified_fraction": float(covered.mean()),
    }
    return summary, pairs


def main():
    protocol = json.loads((OUT / "protocol.json").read_text(encoding="utf-8"))
    candidates, original_ids = load_candidates()
    candidates = candidates.sort_values("qualified_rank").reset_index(drop=True)
    original = candidates.index[candidates.representative].tolist()
    if original[0] != 0 or candidates.iloc[original].molecule_id.tolist() != original_ids:
        raise ValueError("The fixed anchor or original panel differs from the archive")
    case = json.loads((EXP / "followup/case_study.json").read_text(encoding="utf-8"))
    motif_name = "N-methylimidazole sulfonamide"
    local_smarts = case["motifs"][motif_name]["smarts"]
    local_motif = Chem.MolFromSmarts(local_smarts)
    archived_features = pd.read_csv(EXP / "full_library/figures/structure_features.csv")
    original_smiles, = archived_features.candidate_motif_smiles.dropna().unique()
    original_motif = Chem.MolFromSmiles(original_smiles)
    fps, motif_matches = [], []
    for smiles in candidates.smiles:
        mol = Chem.MolFromSmiles(smiles)
        fps.append(MORGAN.GetFingerprint(mol))
        motif_matches.append((mol.HasSubstructMatch(local_motif), mol.HasSubstructMatch(original_motif)))
    candidates[["shared_local_motif", "original_18_atom_motif"]] = pd.DataFrame(motif_matches)

    @cache
    def similarities(index):
        return np.asarray(DataStructs.BulkTanimotoSimilarity(fps[index], fps))

    primary_fold = protocol["primary_max_predicted_ic50_fold"]
    cutoff = protocol["coverage_min_tanimoto"]
    primary, band = select_diverse(candidates, len(original), primary_fold, similarities)
    summary = {
        "qualified_parents": len(candidates), "qualified_scaffolds": int(candidates.scaffold.nunique()),
        "rdkit_version": rdBase.rdkitVersion, "coverage_min_tanimoto": cutoff, "primary_band": band,
        "motif_diagnostics": {
            "role": "Descriptive readout after selection; neither motif is used to rank or filter candidates.",
            "local_name": motif_name, "local_smarts": local_smarts,
            "local_heavy_atoms": local_motif.GetNumHeavyAtoms(),
            "original_motif_smiles": original_smiles, "original_motif_heavy_atoms": original_motif.GetNumHeavyAtoms(),
            "qualified_with_local_motif": int(candidates.shared_local_motif.sum()),
            "qualified_with_original_18_atom_motif": int(candidates.original_18_atom_motif.sum()),
        },
    }
    tables, all_pairs = [], []
    for group, picks in (("original", original), ("diverse", primary)):
        table = candidates.loc[picks, [
            "molecule_id", "smiles", "scaffold", "qualified_rank", "predicted_pIC50",
            "chemprop_pIC50", "chemprop_rank", "nearest_train_id", "nearest_train_similarity",
            "shared_local_motif", "original_18_atom_motif",
        ]].rename(columns={"predicted_pIC50": "rf_pic50", "chemprop_pIC50": "chemprop_pic50"})
        table.insert(0, "position", range(1, len(picks) + 1))
        table.insert(0, "group", group)
        tables.append(table)
        summary[group], pairs = summarize_panel(candidates, picks, similarities, cutoff)
        all_pairs.extend({"group": group, **pair} for pair in pairs)

    sensitivity = []
    for fold in sorted([primary_fold, *protocol["sensitivity_max_predicted_ic50_folds"]]):
        if fold == primary_fold:
            limits, panel = band, summary["diverse"]
        else:
            picks, limits = select_diverse(candidates, len(original), fold, similarities)
            panel, _ = summarize_panel(candidates, picks, similarities, cutoff)
        sensitivity.append({**limits, **panel, "molecule_ids": "|".join(panel["molecule_ids"])})

    pd.concat(tables).to_csv(OUT / "comparison.csv", index=False)
    pd.DataFrame(all_pairs).to_csv(OUT / "pairwise.csv", index=False)
    pd.DataFrame(sensitivity).to_csv(OUT / "sensitivity.csv", index=False)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Compared three-slot panels across {len(candidates):,} qualified parents.")


if __name__ == "__main__":
    main()
