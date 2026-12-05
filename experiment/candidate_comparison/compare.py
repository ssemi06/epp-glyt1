"""Rebuild the three-candidate comparison from the archived screening and follow-up results."""
import argparse
import json
import os
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
SELECTION = EXP / "full_library/selection"
OUTPUT = HERE / "candidates.csv"

# Labels describe the substituents attached to the candidates' common carboxamide motif.
STRUCTURE = {
    "CHEMBL1314552": "트리플루오로메틸페닐·피페라진",
    "CHEMBL1336897": "N-메틸·p-톨릴 아마이드",
    "CHEMBL1317922": "p-클로로벤질 아마이드",
}
REASON = {
    "CHEMBL1314552": "세 후보 중 GlyT1 RF·Chemprop 예측이 모두 가장 높아 흡수 억제력을 먼저 측정",
    "CHEMBL1336897": "예측 수용해도가 가장 높고 hERG 차단·CYP3A4 억제 점수가 가장 낮아 첫 후보와 병행 비교",
    "CHEMBL1317922": "예측 선택성 차이가 RF에서는 가장 크고 단일작업 Chemprop에서는 가장 작아 두 표적의 억제력을 비교",
}

ENDPOINTS = {"Solubility_AqSolDB": "admet_aqsol_logS",
             "hERG": "herg_block_score", "CYP3A4_Veith": "cyp3a4_inhibition_score"}
TARGET_COLUMNS = ("glyt1_rf_pIC50", "glyt1_chemprop_pIC50", "glyt2_rf_pIC50",
                  "delta_rf", "delta_chemprop", "delta_multitask")
# Preserve the archived significant digits when replaying close values and RF ties.
CONVERTERS = dict.fromkeys((*TARGET_COLUMNS, "predicted_pIC50", "chemprop_pIC50",
                            "nearest_train_similarity", "esol_logS", *ENDPOINTS), float)


def load_ids(path):
    data = pd.read_csv(path, index_col="molecule_id", converters=CONVERTERS)
    if not data.index.is_unique:
        raise ValueError(f"Duplicate molecule IDs in {path}")
    return data


def original_leaders():
    pool = load_ids(SELECTION / "qualified.csv.gz")
    audit = json.loads((SELECTION / "selection_audit.json").read_text(encoding="utf-8"))
    if len(pool) != audit["passed_all_filters"] or pool.scaffold.nunique() != audit["distinct_qualifying_scaffolds"]:
        raise ValueError("Qualified parent or scaffold count differs from the original selection")

    # Reapply the pre-specified tie-breaks, then take a single representative per scaffold.
    ordered = pool.assign(numeric_id=pool.index.str.removeprefix("CHEMBL").astype(int)).sort_values(
        ["predicted_pIC50", "nearest_train_similarity", "numeric_id"], ascending=[False, False, True])
    np.testing.assert_array_equal(ordered.qualified_rank, np.arange(1, len(pool) + 1))
    limit = json.loads((EXP / "screening/protocol.json").read_text(encoding="utf-8"))["max_representatives"]
    leaders = ordered.drop_duplicates("scaffold").head(limit)
    if (leaders.index.tolist() != audit["selected_ids"] or set(leaders.index) != set(STRUCTURE)
            or not leaders.index.equals(ordered.index[ordered.representative])):
        raise ValueError("Replayed ranking differs from the original representative IDs")
    reps = load_ids(SELECTION / "representatives_all_models.csv").sort_values("rank")
    if not reps.index.equals(leaders.index):
        raise ValueError("Original representative table differs from the replayed ranking")
    for field in ("smiles", "scaffold", "predicted_pIC50", "esol_logS", "nearest_train_similarity"):
        pd.testing.assert_series_equal(reps[field], leaders[field])
    return pool, reps


def build():
    pool, reps = original_leaders()
    scores = load_ids(EXP / "glyt2_selectivity/selectivity_scores.csv.gz")
    if not scores.index.sort_values().equals(pool.index.sort_values()):
        raise ValueError("Paired target predictions do not cover the qualified pool")
    selected = scores.loc[reps.index]
    np.testing.assert_allclose(reps.predicted_pIC50, selected.glyt1_rf_pIC50, rtol=0, atol=1e-10)
    np.testing.assert_allclose(reps.chemprop_pIC50, selected.glyt1_chemprop_pIC50, rtol=0, atol=1e-10)
    for model in ("rf", "chemprop", "multitask"):
        delta = selected[f"glyt1_{model}_pIC50"] - selected[f"glyt2_{model}_pIC50"]
        np.testing.assert_allclose(selected[f"delta_{model}"], delta, rtol=0, atol=1e-10)

    all_admet = load_ids(EXP / "admet_full/predictions.csv.gz")
    admet = all_admet.loc[reps.index]
    pd.testing.assert_series_equal(reps.smiles, admet.smiles)
    if not admet.role.eq("qualified").all():
        raise ValueError("ADMET rows do not come from the qualified screening cohort")
    profile = pd.read_csv(EXP / "admet_full/profile_candidates.csv", converters={"prediction": float})
    profile = profile.loc[profile.role.eq("representative") & profile.endpoint.isin(ENDPOINTS)]
    if profile.duplicated(["molecule_id", "endpoint"]).any():
        raise ValueError("Duplicate entries in the candidate ADMET profile")
    for endpoint, group in profile.groupby("endpoint"):
        field = group.set_index("molecule_id").loc[reps.index]
        expected_unit = "log(mol/L)" if endpoint == "Solubility_AqSolDB" else "positive-class score (0–1)"
        if not field.unit.eq(expected_unit).all():
            raise ValueError(f"Unexpected unit for {endpoint}")
        np.testing.assert_allclose(field.prediction, admet[endpoint], rtol=0, atol=1e-10)
    if set(profile.endpoint) != set(ENDPOINTS):
        raise ValueError("ADMET endpoint missing")

    features = load_ids(EXP / "full_library/figures/structure_features.csv").loc[reps.index]
    pd.testing.assert_series_equal(features.scaffold, reps.scaffold)
    if features.candidate_motif_smiles.nunique() != 1 or not features.candidate_motif_present.all():
        raise ValueError("The three candidates do not share the archived motif")

    table = reps[["rank", "smiles", "scaffold"]].copy()
    table["common_motif_smiles"] = features.candidate_motif_smiles
    table["structure_feature_ko"] = table.index.map(STRUCTURE)
    for key in TARGET_COLUMNS:
        table[key] = selected[key]
    table["chemprop_rank_qualified"] = scores.glyt1_chemprop_pIC50.rank(method="min", ascending=False).loc[reps.index].astype(int)
    reported_ranks = load_ids(EXP / "feedback/selection_original_ranks.csv").loc[reps.index, "chemprop_rank"]
    np.testing.assert_array_equal(table.chemprop_rank_qualified, reported_ranks)
    table["nearest_train_similarity"] = reps.nearest_train_similarity
    table["esol_logS"] = reps.esol_logS
    table = table.join(admet[list(ENDPOINTS)].rename(columns=ENDPOINTS), validate="one_to_one")
    table["measurement_reason_ko"] = table.index.map(REASON)
    first, second, third = table.index
    if not (first == table.glyt1_rf_pIC50.idxmax() == table.glyt1_chemprop_pIC50.idxmax()
            and second == table.admet_aqsol_logS.idxmax() == table.herg_block_score.idxmin()
            == table.cyp3a4_inhibition_score.idxmin()
            and third == table.delta_rf.idxmax() == table.delta_chemprop.idxmin()):
        raise ValueError("Candidate-specific measurement rationale no longer matches the source values")
    table.insert(1, "molecule_id", table.index)
    return table.reset_index(drop=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="Recompute the table and check the saved CSV")
    args = parser.parse_args()
    data = build().to_csv(index=False, lineterminator="\n").encode("utf-8")
    if args.verify:
        if data != OUTPUT.read_bytes():
            raise ValueError("The saved candidate table differs from the recomputed table")
    else:
        with tempfile.NamedTemporaryFile(dir=HERE, delete=False) as handle:
            handle.write(data)
            tmp = Path(handle.name)
        try:
            os.replace(tmp, OUTPUT)
        finally:
            tmp.unlink(missing_ok=True)
    print("Verified original scaffold ranking, paired target predictions and ADMET endpoints for 3 candidates.")


if __name__ == "__main__":
    main()
