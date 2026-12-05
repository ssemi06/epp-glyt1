"""Build the measured, held-out human GlyT1 panel for retrospective enrichment."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from rdkit import Chem

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from screen import RULE, connectivity

DATA = EXP / "data"
FIT = EXP / "model_results"
PATENT = EXP / "week2_validation"
THRESHOLD = RULE["min_predicted_pIC50"]
CUTOFF_NM = 10 ** (9 - THRESHOLD)


def parent(smiles):
    return connectivity(Chem.MolFromSmiles(smiles))


def exact_reference():
    curated = pd.read_csv(DATA / "curated.csv")
    splits = pd.read_csv(FIT / "splits.csv")
    joined = curated.merge(splits, on=["molecule_id", "smiles", "scaffold", "pIC50"],
                           how="outer", validate="one_to_one", indicator=True)
    if not joined.pop("_merge").eq("both").all():
        raise ValueError("Curated measurements differ from saved split assignments")
    joined["parent_connectivity"] = joined.smiles.map(parent)
    return joined


def scaffold_panel(curated):
    test = curated[curated.split.eq("test")].copy()
    pk = ["molecule_id", "smiles", "scaffold", "pIC50", "split"]
    preds = pd.read_csv(FIT / "predictions.csv").query("split == 'test'")
    test = test.merge(preds[pk + ["RandomForest", "Chemprop"]], on=pk, how="outer",
                      validate="one_to_one", indicator=True)
    if not test.pop("_merge").eq("both").all():
        raise ValueError("Test identities or labels differ from the frozen model results")
    raw = pd.read_csv(DATA / "measurement_audit.csv").set_index("activity_id")
    if not raw.index.is_unique:
        raise ValueError("Duplicate activity IDs in the source audit")
    for row in test.itertuples():
        records = raw.loc[[int(v) for v in str(row.activity_ids).split("|")]]
        if not (records.first_exclusion.eq("included") & records.assay_review.str.startswith("accepted_")
                & records.assay_id.eq(row.assay_id) & records.document_id.eq(row.document_id)
                & records.smiles.eq(row.smiles) & records.standard_relation.eq("=")
                & records.standard_units.eq("nM") & records.standard_type.eq("IC50")).all():
            raise ValueError(f"Invalid test activity provenance: {row.molecule_id}")
        pic50 = 9 - np.log10(pd.to_numeric(records.standard_value))
        if not np.isclose(pic50.median(), row.pIC50, rtol=0, atol=1e-8):
            raise ValueError(f"Cannot recover curated potency: {row.molecule_id}")
    test["observed_active"] = test.pIC50.ge(THRESHOLD)
    test["within_assay_class_consistent"] = test.pIC50_min.ge(THRESHOLD) | test.pIC50_max.lt(THRESHOLD)
    test["IC50_relation"] = "="
    test["bound_nM"] = 10 ** (9 - test.pIC50)
    test["source"] = "scaffold_test"
    test["source_url"] = "https://www.ebi.ac.uk/chembl/explore/assay/" + test.assay_id
    return test.rename(columns={"RandomForest": "rf_pic50", "Chemprop": "chemprop_pic50"})


def external_panel():
    week2 = pd.read_csv(PATENT / "predictions.csv")
    raw = pd.read_csv(PATENT / "cohort_audit.csv")
    table = pd.read_csv(PATENT / "source_review.csv")
    keys = ["activity_id", "molecule_id", "assay_id", "document_id"]
    for comparison, fields in ((raw.loc[raw.disposition.eq("included")], keys + [
            "smiles", "parent_connectivity", "IC50_relation", "bound_nM", "class_from_bound"]),
            (table, keys + ["patent_id", "patent_examples", "patent_bound_nM", "patent_relation", "patent_url"])):
        pd.testing.assert_frame_equal(week2[fields].sort_values(keys).reset_index(drop=True),
                                      comparison[fields].sort_values(keys).reset_index(drop=True),
                                      check_dtype=False)
    inclusive_active = week2.patent_relation.eq("<=") & week2.patent_bound_nM.le(CUTOFF_NM)
    inclusive_below = week2.patent_relation.eq(">=") & week2.patent_bound_nM.gt(CUTOFF_NM)
    strict_active = week2.IC50_relation.eq("<") & week2.bound_nM.le(CUTOFF_NM)
    strict_below = week2.IC50_relation.eq(">") & week2.bound_nM.ge(CUTOFF_NM)
    if not ((inclusive_active | inclusive_below) & inclusive_active.eq(strict_active)
            & inclusive_below.eq(strict_below) & inclusive_active.eq(week2.observed_active)
            & week2.patent_bound_nM.eq(week2.bound_nM)).all():
        raise ValueError("A published bound does not establish the reported class at the working cutoff")
    if not week2.parent_connectivity.eq(week2.smiles.map(parent)).all():
        raise ValueError("Patent parent differs from screen representation")
    week2["source"] = "external_patent"
    week2["molecule_ids"] = week2.molecule_id
    week2["activity_ids"] = week2.activity_id.astype(str)
    week2["within_assay_class_consistent"] = True
    week2["source_url"] = week2.patent_url
    return week2, raw


def main():
    curated = exact_reference()
    test = scaffold_panel(curated)
    patents, upstream = external_panel()
    candidates = pd.concat([test, patents], ignore_index=True).sort_values(
        "molecule_id", key=lambda ids: ids.str.removeprefix("CHEMBL").astype(int)).reset_index(drop=True)
    dev = curated[curated.split.isin(["train", "validation"])]
    dev_ids = set(dev.molecule_ids.str.split("|", regex=False).explode())
    candidates["id_or_alias_in_development"] = candidates.molecule_ids.map(
        lambda v: bool(set(v.split("|")) & dev_ids))
    for field, name in (("parent_connectivity", "parent"), ("scaffold", "scaffold"),
                        ("document_id", "document"), ("assay_id", "assay")):
        candidates[f"{name}_in_development"] = candidates[field].isin(dev[field])
    candidates["disposition"] = np.select(
        [candidates.id_or_alias_in_development, candidates.parent_in_development,
         ~candidates.within_assay_class_consistent,
         candidates.source.eq("external_patent") & (candidates.document_in_development | candidates.assay_in_development)],
        ["development_id_or_alias", "development_parent", "discordant_replicate_class", "patent_document_or_assay_overlap"],
        default="included")
    for _, group in candidates[candidates.disposition.eq("included")].groupby("parent_connectivity"):
        if group.observed_active.nunique() > 1 or group.source.nunique() > 1:
            candidates.loc[group.index, "disposition"] = "discordant_class_or_source"
        elif len(group) > 1:
            candidates.loc[group.index[1:], "disposition"] = "same_connectivity_higher_id"
    assays = pd.read_csv(DATA / "assay_audit.csv").set_index("assay_chembl_id")
    if not assays.index.is_unique:
        raise ValueError("Duplicate assay IDs in the source review")
    candidates["assay_review"] = candidates.assay_id.map(assays.review)
    if not candidates.assay_review.str.startswith("accepted_").all():
        raise ValueError("Panel contains an assay outside the reviewed human GlyT1 uptake set")
    cols = ["molecule_id", "smiles", "parent_connectivity", "scaffold", "source", "observed_active",
            "document_id", "assay_id", "pIC50", "IC50_relation", "bound_nM", "rf_pic50", "chemprop_pic50",
            "molecule_ids", "activity_ids", "patent_id", "patent_examples", "patent_relation", "source_url",
            "assay_review", "id_or_alias_in_development", "parent_in_development", "scaffold_in_development",
            "document_in_development", "assay_in_development", "within_assay_class_consistent", "disposition"]
    audit = candidates[cols]
    panel = audit[audit.disposition.eq("included")]
    if (panel.empty or not panel.molecule_id.is_unique or not panel.parent_connectivity.is_unique
            or not np.isfinite(panel[["rf_pic50", "chemprop_pic50"]]).all().all()
            or panel.scaffold_in_development.any()):
        raise ValueError("Invalid measured panel or overlapping development scaffolds")
    audit.to_csv(HERE / "cohort_audit.csv", index=False)
    panel.to_csv(HERE / "cohort.csv", index=False)
    counts = {}
    for name, group in panel.groupby("source"):
        counts[name] = {"parents": len(group), "active": int(group.observed_active.sum()),
                        "below_threshold": int((~group.observed_active).sum()), "documents": group.document_id.nunique(),
                        "assays": group.assay_id.nunique(), "scaffolds": group.scaffold.nunique(),
                        "parents_from_development_papers": int(group.document_in_development.sum())}
    paths = [DATA / "curated.csv", DATA / "measurement_audit.csv", DATA / "assay_audit.csv", FIT / "splits.csv",
             FIT / "predictions.csv", PATENT / "cohort_audit.csv", PATENT / "predictions.csv",
             PATENT / "source_review.csv", EXP / "screening/protocol.json"]
    summary = {"threshold_pIC50": THRESHOLD, "threshold_nM": CUTOFF_NM,
               "inputs_sha256": {p.relative_to(EXP).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                                 for p in paths},
               "original_split_counts": curated.split.value_counts().to_dict(),
               "source_counts": counts, "audit_dispositions": audit.disposition.value_counts().to_dict(),
               "upstream_bounds_dispositions": upstream.disposition.value_counts().to_dict(),
               "rule": "Use original scaffold test and reviewed class-determinate external patents. Exclude development IDs, aliases and connectivity; require no patent-assay or patent-document overlap. Compare frozen assay-parent predictions. Choose smallest numeric ChEMBL ID within class-concordant connectivity; preserve each stereoisomer in audit. Never use a model score for eligibility.",
               "exact_measurements": "pIC50 from single-assay median of exact measurements; the nM value is back-transformed from the median. Censored pIC50 stays missing.",
               "patent_sources": sorted(patents.source_url.unique()), "note": "The two patents share assignees and CHO human GlyT1c uptake protocol."}
    (HERE / "cohort_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(counts, indent=2))


if __name__ == "__main__":
    main()
