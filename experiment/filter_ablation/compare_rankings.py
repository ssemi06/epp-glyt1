"""Hold all molecular filters fixed and change only the ordering used to choose scaffold leaders."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
SELECTION = EXP / "full_library/selection"
C1 = EXP / "retrospective_enrichment"
QUALIFIED = SELECTION / "qualified.csv.gz"
SCORES = EXP / "model_comparison/qualified_predictions.csv.gz"
REPLAY = C1 / "replay_scores.csv.gz"
RANKERS = {"RF": "rf_pic50", "Chemprop": "chemprop_pic50", "nearest_training": "nearest_train_similarity"}


def read(path, **kwargs):
    return pd.read_csv(path, low_memory=False, **kwargs)


def library():
    inputs = read(QUALIFIED, usecols=["molecule_id", "smiles", "scaffold", "nearest_train_similarity", "predicted_pIC50"])
    scores = read(SCORES, usecols=["molecule_id", "smiles", "scaffold", "RF", "Chemprop"])
    full = inputs.merge(scores, on=["molecule_id", "smiles", "scaffold"], how="outer", validate="one_to_one", indicator=True)
    if not full["_merge"].eq("both").all() or not np.array_equal(full.predicted_pIC50, full.RF):
        raise ValueError("Candidate identities or RF scores differ across archives")
    return full.rename(columns={"RF": "rf_pic50", "Chemprop": "chemprop_pic50"})


def rank(frame):
    if not frame.molecule_id.is_unique or not np.isfinite(frame[list(RANKERS.values())].to_numpy()).all():
        raise ValueError("Missing score or duplicated parent in pass set")
    pool = frame.assign(id_number=frame.molecule_id.str.removeprefix("CHEMBL").astype(int))
    for method, score in RANKERS.items():
        columns = list(dict.fromkeys([score, "nearest_train_similarity", "id_number"]))
        ordered = pool.sort_values(columns, ascending=[False] * (len(columns) - 1) + [True])
        leaders = ordered.drop_duplicates("scaffold")
        yield method, leaders


def main():
    protocol = json.loads((EXP / "screening/protocol.json").read_text())
    cap = protocol["max_representatives"]
    data = {"library": library()}
    replay = read(REPLAY)
    data.update({panel: group[group.passes_cascade] for panel, group in replay.groupby("panel")})
    selection = json.loads((SELECTION / "selection_audit.json").read_text())
    baseline = {"library": selection["selected_ids"]}
    for panel, group in read(C1 / "top_three.csv").groupby("panel"):
        baseline[panel] = group.molecule_id.tolist()
    details, summaries = [], []
    for cohort, pool in data.items():
        if cohort == "library" and (len(pool), pool.scaffold.nunique()) != (
                selection["passed_all_filters"], selection["distinct_qualifying_scaffolds"]):
            raise ValueError("Unexpected size of full-library pass set")
        rf_scaffolds = set(pool.loc[pool.molecule_id.isin(baseline[cohort]), "scaffold"])
        for method, leaders in rank(pool):
            top = leaders.head(cap)
            ids = top.molecule_id.tolist()
            if method == "RF" and ids != baseline[cohort]:
                raise ValueError(f"Original top-{cap} differs for {cohort}")
            summaries.append({"cohort": cohort, "ranker": method, "passing_parents": len(pool),
                              "distinct_scaffolds": len(leaders), "same_parents_as_rf": len(set(ids) & set(baseline[cohort])),
                              "same_scaffolds_as_rf": len(set(top.scaffold) & rf_scaffolds),
                              "top3_ids": "|".join(ids),
                              "top3_known_actives": int(top.is_active.sum()) if cohort != "library" else None})
            for i, row in enumerate(top.itertuples(), 1):
                details.append({"cohort": cohort, "ranker": method, "rank": i, "molecule_id": row.molecule_id,
                                "scaffold": row.scaffold, "rf_pic50": row.rf_pic50, "chemprop_pic50": row.chemprop_pic50,
                                "nearest_train_similarity": row.nearest_train_similarity,
                                "source": getattr(row, "source", "full_library"), "is_known_active": getattr(row, "is_active", None)})
    pd.DataFrame(summaries).to_csv(OUT / "rank_summary.csv", index=False)
    pd.DataFrame(details).to_csv(OUT / "rank_top_three.csv", index=False)
    paths = [QUALIFIED, SCORES, REPLAY, C1 / "top_three.csv", SELECTION / "selection_audit.json",
             EXP / "screening/protocol.json", OUT / "protocol.json"]
    hashes = {p.relative_to(EXP).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    (OUT / "rank_source_hashes.json").write_text(json.dumps(hashes, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
