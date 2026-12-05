"""Check the frozen GlyT1 activity filter against uptake bounds from unseen documents."""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
sys.path.insert(0, str(EXP))
from chemistry import scaffold_smiles
from screen import RULE, connectivity
from predict import frozen_predictions


def cohort(cutoff_nm):
    audit = pd.read_csv(EXP / "data/measurement_audit.csv", keep_default_na=False)
    rows = audit.loc[audit.all_exclusions.eq("qualifier_or_missing_relation")].copy()
    if not (rows.standard_type.eq("IC50") & rows.standard_units.eq("nM")
            & rows.standard_relation.isin(["<", ">"]) & rows.assay_review.str.startswith("accepted_")).all():
        raise ValueError("Unexpected endpoints, qualifiers, units or assays in the frozen bounds")
    rows = rows.rename(columns={"standard_relation": "IC50_relation", "standard_value": "bound_nM"})
    rows["bound_nM"] = pd.to_numeric(rows.bound_nM)
    rows["class_from_bound"] = np.select(
        [rows.IC50_relation.eq("<") & rows.bound_nM.le(cutoff_nm),
         rows.IC50_relation.eq(">") & rows.bound_nM.ge(cutoff_nm)],
        ["active_side", "below_active_threshold"], default="unresolved_at_cutoff")
    archived = pd.read_csv(EXP / "feedback/censored_measurements.csv")
    pd.testing.assert_frame_equal(rows[archived.columns].sort_values("activity_id").reset_index(drop=True),
                                  archived.sort_values("activity_id").reset_index(drop=True), check_dtype=False)

    curated = pd.read_csv(EXP / "data/curated.csv")
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    if set(curated.molecule_id) != set(splits.molecule_id):
        raise ValueError("The curated parent IDs differ from the three frozen splits")
    all_source_ids = set(curated.molecule_ids.str.split("|", regex=False).explode())
    def parent(smiles):
        return connectivity(Chem.MolFromSmiles(smiles))
    rows["parent_connectivity"] = rows.smiles.map(parent)
    rows["document_in_curated"] = rows.document_id.isin(curated.document_id)
    rows["assay_in_curated"] = rows.assay_id.isin(curated.assay_id)
    rows["id_in_curated"] = rows.molecule_id.isin(all_source_ids)
    rows["parent_in_curated"] = rows.parent_connectivity.isin(curated.smiles.map(parent))
    rows["disposition"] = np.select([
        rows.class_from_bound.eq("unresolved_at_cutoff"), rows.document_in_curated,
        rows.assay_in_curated, rows.id_in_curated, rows.parent_in_curated],
        ["unresolved_at_cutoff", "document_in_curated", "assay_in_curated", "id_in_curated", "parent_in_curated"],
        default="included")
    for _, copies in rows.loc[rows.disposition.eq("included")].groupby("parent_connectivity"):
        if len(copies) == 1:
            continue
        contexts = copies[["assay_id", "document_id", "smiles", "class_from_bound"]].drop_duplicates()
        if len(contexts) > 1:
            rows.loc[copies.index, "disposition"] = "discordant_parent_or_context"
        else:
            rest = copies.sort_values("activity_id").index[1:]
            rows.loc[rest, "disposition"] = "duplicate_measurement"
    columns = ["activity_id", "document_id", "assay_id", "molecule_id", "smiles", "parent_connectivity",
               "IC50_relation", "bound_nM", "class_from_bound", "document_in_curated", "assay_in_curated",
               "id_in_curated", "parent_in_curated", "disposition"]
    rows = rows[columns].sort_values("activity_id").reset_index(drop=True)
    selected = rows.loc[rows.disposition.eq("included"), columns[:9]].copy()
    if not selected.molecule_id.is_unique or not selected.parent_connectivity.is_unique or selected.empty:
        raise ValueError("Independent parents must be identifiable and unique")
    selected["observed_active"] = selected.class_from_bound.eq("active_side")
    selected["scaffold"] = selected.smiles.map(scaffold_smiles)
    selected["scaffold_seen_in_training"] = selected.scaffold.isin(splits.loc[splits.split.eq("train"), "scaffold"])
    selected["scaffold_seen_in_curated"] = selected.scaffold.isin(splits.scaffold)
    return rows, selected, splits


def performance(group, model, label, scope, document, assay):
    observed, predicted = group.observed_active, group[label]
    tp, fn = int((observed & predicted).sum()), int((observed & ~predicted).sum())
    tn, fp = int((~observed & ~predicted).sum()), int((~observed & predicted).sum())
    sensitivity = tp / (tp + fn) if tp + fn else None
    specificity = tn / (tn + fp) if tn + fp else None
    return {
        "scope": scope, "document_id": document, "assay_id": assay, "model": model, "n": len(group),
        "tp": tp, "fn": fn, "tn": tn, "fp": fp, "sensitivity": sensitivity, "specificity": specificity,
        "accuracy": (tp + tn) / len(group),
        "balanced_accuracy": (sensitivity + specificity) / 2 if sensitivity is not None and specificity is not None else None,
    }


def verify_patent_bounds(selected, cutoff_nm):
    source = pd.read_csv(OUT / "source_review.csv")
    keys = ["activity_id", "molecule_id", "document_id", "assay_id"]
    evidence = ["patent_id", "patent_examples", "patent_relation", "patent_bound_nM", "patent_url"]
    joined = selected.merge(source[keys + evidence], on=keys, how="outer", validate="one_to_one", indicator=True)
    if not joined["_merge"].eq("both").all():
        raise ValueError("The independently reviewed patent examples must match all evaluation records")
    active = joined.patent_relation.eq("<=") & joined.patent_bound_nM.le(cutoff_nm)
    below = joined.patent_relation.eq(">=") & joined.patent_bound_nM.gt(cutoff_nm)
    if not ((active | below) & active.eq(joined.observed_active)
            & joined.patent_bound_nM.eq(joined.bound_nM)).all():
        raise ValueError("Published patent bounds do not support the archived binary labels")
    return joined.drop(columns="_merge")


def main():
    threshold = RULE["min_predicted_pIC50"]
    cutoff_nm = 10 ** (9 - threshold)
    rows, selected, splits = cohort(cutoff_nm)
    selected = verify_patent_bounds(selected, cutoff_nm)
    scores, replay_audit = frozen_predictions(selected)
    scored = selected.merge(scores, on="molecule_id", validate="one_to_one")
    if len(scored) != len(selected):
        raise ValueError("Missing predictions for independent parents")
    train_median = float(splits.loc[splits.split.eq("train"), "pIC50"].median())
    scored["passes_train_similarity"] = scored.nearest_train_similarity.ge(RULE["min_nearest_train_similarity"])
    scored["train_median_pic50"] = train_median
    model_columns = {"RF": "rf", "Chemprop": "chemprop", "TrainMedian": "train_median"}
    for prefix in model_columns.values():
        scored[prefix + "_active"] = scored[prefix + "_pic50"].ge(threshold)
    scored = scored.sort_values(["document_id", "assay_id", "activity_id"])
    metrics = []
    groups = [("pooled", "", "", scored)]
    groups += [("document_assay", doc, assay, frame) for (doc, assay), frame
               in scored.groupby(["document_id", "assay_id"])]
    for scope, document, assay, frame in groups:
        for model, prefix in model_columns.items():
            metrics.append(performance(frame, model, prefix + "_active", scope, document, assay))
    summary = {
        "release": "ChEMBL_37", "threshold_pic50": threshold, "cutoff_nM": cutoff_nm,
        "bounded_measurements": len(rows), "class_determinate_measurements": int(rows.class_from_bound.ne("unresolved_at_cutoff").sum()),
        "disposition_counts": {k: int(v) for k, v in rows.disposition.value_counts().items()},
        "independent_molecules": len(scored), "observed_active": int(scored.observed_active.sum()),
        "below_threshold": int((~scored.observed_active).sum()),
        "curated_reference_parents": len(splits), "train_parents": int(splits.split.eq("train").sum()),
        "train_median_pic50": train_median, "documents": int(scored.document_id.nunique()),
        "distinct_scaffolds": int(scored.scaffold.nunique()),
        "parents_with_scaffold_seen_in_training": int(scored.scaffold_seen_in_training.sum()),
        "parents_with_scaffold_seen_in_curated": int(scored.scaffold_seen_in_curated.sum()),
        "screening_train_similarity_minimum": RULE["min_nearest_train_similarity"],
        "parents_passing_train_similarity": int(scored.passes_train_similarity.sum()),
        "below_threshold_passing_train_similarity": int((~scored.observed_active & scored.passes_train_similarity).sum()),
        "below_threshold_ids": scored.loc[~scored.observed_active, "molecule_id"].tolist(),
    }
    rows.to_csv(OUT / "cohort_audit.csv", index=False)
    scored.to_csv(OUT / "predictions.csv", index=False)
    pd.DataFrame(metrics).to_csv(OUT / "metrics.csv", index=False)
    for name, data in (("summary", summary), ("prediction_audit", replay_audit)):
        (OUT / f"{name}.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    print(f"Evaluated {len(scored)} independent parents across {summary['documents']} documents.")


if __name__ == "__main__":
    main()
