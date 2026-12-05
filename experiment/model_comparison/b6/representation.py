"""Audit descriptor and prediction ties on the exact structure sets used in B-6."""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]


def read(path, **kwargs):
    return pd.read_csv(path, float_precision="round_trip", **kwargs)


def audit():
    features = read(HERE / "features.csv")
    columns = features.loc[features.retained, "descriptor"].tolist()
    matrix = read(HERE / "descriptors.csv.gz").set_index("molecule_id", verify_integrity=True)[columns]
    split = read(HERE / "split_predictions.csv")
    qualified = read(HERE / "qualified_predictions.csv.gz").assign(split="qualified")
    patents = read(HERE / "patent_predictions.csv").assign(split="patent")
    data = pd.concat([split, qualified, patents], ignore_index=True).set_index("molecule_id", verify_integrity=True)
    if set(data.index) != set(matrix.index) or not np.isfinite(matrix.to_numpy()).all():
        raise ValueError("Descriptor rows and scored structures differ")
    # Use full round-tripped values. Distinct representations may still follow the same tree paths.
    data["vector"] = matrix.groupby(columns, sort=False).ngroup()
    train = data.loc[data.split.eq("train")]
    if data.groupby("vector").lightgbm_pic50.nunique().max() != 1:
        raise ValueError("Identical model inputs produced different predictions")
    results = []
    for name, members in data.groupby("split", sort=False):
        scores = members.lightgbm_pic50
        results.append(dict(cohort=name, molecules=len(members), retained_descriptors=len(columns),
                            distinct_vectors=members.vector.nunique(), distinct_scores=scores.nunique(),
                            molecules_sharing_vector=int(members.vector.duplicated(keep=False).sum()),
                            molecules_sharing_score=int(scores.duplicated(keep=False).sum()),
                            max_score_tie=scores.value_counts().max(),
                            molecules_with_training_vector=int(members.vector.isin(train.vector).sum())))
    pd.DataFrame(results).to_csv(HERE / "representation_summary.csv", index=False)

    measured = read(EXP / "data/curated.csv", usecols=["molecule_id", "assay_id", "document_id"])
    labeled = split.merge(measured, on="molecule_id", validate="one_to_one").join(data.vector, on="molecule_id")
    rows = []
    for (doc, assay, _), group in labeled.groupby(["document_id", "assay_id", "vector"]):
        if len(group) >= 2:
            low, high = group.sort_values(["pIC50", "molecule_id"]).iloc[[0, -1]].to_dict("records")
            rows.append(dict(document_id=doc, assay_id=assay, molecules=len(group),
                             low_id=low["molecule_id"], high_id=high["molecule_id"],
                             low_split=low["split"], high_split=high["split"],
                             low_observed=low["pIC50"], high_observed=high["pIC50"],
                             observed_span=high["pIC50"]-low["pIC50"], prediction=high["lightgbm_pic50"]))
    output = pd.DataFrame(rows, columns=["document_id", "assay_id", "molecules", "low_id", "high_id",
                                         "low_split", "high_split", "low_observed", "high_observed",
                                         "observed_span", "prediction"])
    output.sort_values(["observed_span", "low_id"], ascending=[False, True]).to_csv(
        HERE / "same_assay_descriptor_matches.csv", index=False
    )


if __name__ == "__main__":
    audit()
