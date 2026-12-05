"""Audit ChEMBL inequality labels against the frozen molecular and patent holdouts."""

import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from rdkit import Chem

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
sys.path.insert(0, str(EXP))
from chemistry import scaffold_smiles
from screen import RULE, connectivity


def parent(smiles):
    return connectivity(Chem.MolFromSmiles(smiles))


def source_tables():
    raw = pd.read_csv(EXP / "data/measurement_audit.csv", keep_default_na=False)
    bounds = raw.loc[raw.all_exclusions.eq("qualifier_or_missing_relation")].copy()
    bounds = bounds.rename(columns={"standard_relation": "IC50_relation", "standard_value": "bound_nM"})
    bounds["bound_nM"] = pd.to_numeric(bounds.bound_nM)
    if not (bounds.standard_type.eq("IC50") & bounds.standard_units.eq("nM")
            & bounds.IC50_relation.isin(["<", ">"]) & bounds.assay_review.str.startswith("accepted_")
            & np.isfinite(bounds.bound_nM) & bounds.bound_nM.gt(0)).all():
        raise ValueError("Unexpected endpoint or relation in the reviewed uptake bounds")
    if not bounds.activity_id.is_unique:
        raise ValueError("A source activity occurs more than once")
    cutoff = 10 ** (9 - RULE["min_predicted_pIC50"])
    active = bounds.IC50_relation.eq("<") & bounds.bound_nM.le(cutoff)
    below = bounds.IC50_relation.eq(">") & bounds.bound_nM.ge(cutoff)
    bounds["class_from_bound"] = np.select(
        [active, below], ["active_side", "below_active_threshold"], default="unresolved_at_cutoff"
    )
    archive = pd.read_csv(EXP / "feedback/censored_measurements.csv")
    order = lambda df: df.sort_values("activity_id").reset_index(drop=True)
    pd.testing.assert_frame_equal(order(bounds[archive.columns]), order(archive), check_dtype=False)
    bounds["parent_connectivity"] = bounds.smiles.map(parent)
    bounds["scaffold"] = bounds.smiles.map(scaffold_smiles)
    exact = pd.read_csv(EXP / "data/curated.csv")
    exact["parent_connectivity"] = exact.smiles.map(parent)
    external = pd.read_csv(EXP / "week2_validation/predictions.csv")
    reviewed = pd.read_csv(EXP / "week2_validation/source_review.csv")
    keys = ["activity_id", "molecule_id", "document_id", "assay_id"]
    checks = external.merge(reviewed[keys + ["patent_relation", "patent_bound_nM"]], on=keys,
                            validate="one_to_one", how="outer", indicator=True, suffixes=("", "_source"))
    published_active = checks.patent_relation_source.eq("<=") & checks.patent_bound_nM_source.le(cutoff)
    published_below = checks.patent_relation_source.eq(">=") & checks.patent_bound_nM_source.gt(cutoff)
    if not (checks["_merge"].eq("both") & checks.observed_active.eq(published_active)
            & (published_active | published_below)).all():
        raise ValueError("External labels do not match the reviewed patent bounds")
    archives = bounds.merge(external[keys + ["observed_active", "parent_connectivity", "scaffold"]],
                            on=keys, validate="one_to_one", suffixes=("", "_external"))
    if (len(archives) != len(external) or not external.parent_connectivity.is_unique or not
            (archives.parent_connectivity.eq(archives.parent_connectivity_external)
             & archives.scaffold.eq(archives.scaffold_external)
             & archives.class_from_bound.eq(np.where(archives.observed_active,
                                                      "active_side", "below_active_threshold"))).all()):
        raise ValueError("Mismatch between bounded records and frozen external data")
    bounds["external_evaluation_record"] = bounds.activity_id.isin(external.activity_id)
    for column in ["document_id", "assay_id", "molecule_id", "parent_connectivity", "scaffold"]:
        bounds[f"external_{column}_overlap"] = bounds[column].isin(external[column])
    exact_ids = set(exact.molecule_ids.str.split("|", regex=False).explode())
    if (exact_ids.intersection(external.molecule_id) or any(
            set(exact[col]) & set(external[col]) for col in ("document_id", "assay_id", "parent_connectivity", "scaffold"))):
        raise ValueError("The exact and external datasets overlap")
    bounds["exact_id_overlap"] = bounds.molecule_id.isin(exact_ids)
    bounds["exact_parent_overlap"] = bounds.parent_connectivity.isin(exact.parent_connectivity)
    masks = [bounds.class_from_bound.eq("unresolved_at_cutoff"), bounds.external_evaluation_record,
             bounds.external_document_id_overlap | bounds.external_assay_id_overlap,
             bounds.external_molecule_id_overlap | bounds.external_parent_connectivity_overlap | bounds.external_scaffold_overlap,
             bounds.exact_id_overlap | bounds.exact_parent_overlap]
    bounds["source_disposition"] = np.select(
        masks, ["unresolved_at_cutoff", "reserved_external_evaluation", "reserved_patent_context",
                "external_structure_or_scaffold", "exact_structure_or_id"], default="candidate"
    )
    candidates = bounds[bounds.source_disposition.eq("candidate")]
    for _, group in candidates.groupby("parent_connectivity"):
        if len(group[["smiles", "class_from_bound", "document_id", "assay_id"]].drop_duplicates()) > 1:
            bounds.loc[group.index, "source_disposition"] = "conflicting_parent_or_context"
        else:
            bounds.loc[group.sort_values("activity_id").index[1:], "source_disposition"] = "duplicate_measurement"
    return order(bounds), exact, external


def attach_split(bounds, split):
    by_scaffold = split[["scaffold", "split"]].drop_duplicates()
    if not by_scaffold.scaffold.is_unique:
        raise ValueError("Original assignment divides a scaffold")
    rows = bounds.copy()
    rows["exact_scaffold_split"] = rows.scaffold.map(by_scaffold.set_index("scaffold").split).fillna("new")
    eligible = rows.source_disposition.eq("candidate")
    rows["training_disposition"] = rows.source_disposition
    rows.loc[eligible, "training_disposition"] = rows.loc[eligible, "exact_scaffold_split"].map(
        {"validation": "validation_scaffold", "test": "test_scaffold", "train": "added", "new": "added"}
    )
    if rows.training_disposition.isna().any():
        raise ValueError("Unexpected split assignment")
    return rows


def main():
    bounds, _, _ = source_tables()
    original = pd.read_csv(EXP / "model_results/splits.csv")
    marked = attach_split(bounds, original)
    marked.to_csv(OUT / "bounds_audit.csv", index=False)
    kept = marked[marked.training_disposition.eq("added")].copy()
    kept["active"] = kept.class_from_bound.eq("active_side").astype(int)
    kept[["activity_id", "molecule_id", "document_id", "assay_id", "smiles", "parent_connectivity",
          "scaffold", "IC50_relation", "bound_nM", "active", "exact_scaffold_split"]].to_csv(
        OUT / "original_additions.csv", index=False
    )
    counts = lambda s: {str(k): int(v) for k, v in s.value_counts().items()}
    summary = {
        "IC50_cutoff_nM": 10 ** (9 - RULE["min_predicted_pIC50"]), "input_records": len(marked),
        "classes": counts(marked.class_from_bound), "original_split_dispositions": counts(marked.training_disposition),
        "all_unresolved_in_external_documents": bool(marked.loc[marked.class_from_bound.eq("unresolved_at_cutoff"),
                                                               "external_document_id_overlap"].all()),
        "source_eligible": int(marked.source_disposition.eq("candidate").sum()),
        "external_document_records": int(marked.external_document_id_overlap.sum()),
        "added_parents": kept.parent_connectivity.nunique(), "added_active": int(kept.active.sum()),
        "added_new_scaffolds": kept.loc[kept.exact_scaffold_split.eq("new"), "scaffold"].nunique(),
        "added_documents": sorted(kept.document_id.unique()),
    }
    (OUT / "curation_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
