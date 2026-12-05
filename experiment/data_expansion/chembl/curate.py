"""Audit ChEMBL 37 GlyT1 auxiliary endpoints and build leakage-checked training tables."""

import hashlib
import json
import math
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path.insert(0, str(EXP))
from chemistry import scaffold_smiles, standardize_smiles
from prepare_data import load_snapshot, review_assay
from screen import connectivity


ENDPOINTS = {"EC50", "Ki", "Kd", "Inhibition"}
SPLITS = EXP / "model_results/splits.csv"
PATENTS = EXP / "week2_validation/predictions.csv"
REVIEW = EXP / "full_library/assay_review"
FIXED_UPTAKE_UM = {"CHEMBL3390090": 10, "CHEMBL993725": 3}
FIT_TASKS = ["uptake_pEC50", "binding_pKi"]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parent(smiles):
    return connectivity(Chem.MolFromSmiles(smiles))


def task_for(endpoint, assay):
    context = review_assay(assay)
    desc = assay["description"].lower()
    aid = assay["assay_chembl_id"]
    if endpoint == "EC50" and context.startswith("accepted_"):
        return "uptake_pEC50"
    if endpoint in ("Ki", "Kd") and context == "binding_or_displacement" and "human" in desc:
        return "binding_p" + endpoint
    if endpoint == "Inhibition" and aid in FIXED_UPTAKE_UM:
        return f"uptake_percent_at_{FIXED_UPTAKE_UM[aid]}uM"
    if endpoint == "Inhibition" and context.startswith("accepted_"):
        return "uptake_percent_without_single_verified_dose"
    return ""


def audit():
    manifest, activities, assays = load_snapshot()
    splits = pd.read_csv(SPLITS)
    held = splits[splits.split.ne("train")]
    pat = pd.read_csv(PATENTS)
    cur = pd.read_csv(EXP / "data/curated.csv")
    held_ids = set(held.molecule_id)
    for aliases in cur.loc[cur.molecule_id.isin(held_ids), "molecule_ids"]:
        held_ids.update(aliases.split("|"))
    holds = {
        "patent_document": set(pat.document_id), "patent_assay": set(pat.assay_id),
        "patent_molecule": set(pat.molecule_id), "patent_parent": set(pat.parent_connectivity),
        "patent_scaffold": set(pat.scaffold), "holdout_molecule": held_ids,
        "holdout_parent": set(held.smiles.map(parent)), "holdout_scaffold": set(held.scaffold),
    }
    records = []
    for a in activities:
        endpoint = a["standard_type"]
        if endpoint not in ENDPOINTS:
            continue
        aid = a["assay_chembl_id"]
        assay = assays[aid]
        task = task_for(endpoint, assay)
        smiles = standardize_smiles(a["canonical_smiles"])
        doc = a["document_chembl_id"]
        mid = a["molecule_chembl_id"]
        key, scaf = (parent(smiles), scaffold_smiles(smiles)) if smiles else ("", "")
        rel, value = a["standard_relation"], a["standard_value"]
        v = float(value) if value is not None else math.nan
        units = a["standard_units"]
        conc = endpoint != "Inhibition"
        keys = {"patent_document": doc, "patent_assay": aid, "patent_molecule": mid,
                "patent_parent": key, "patent_scaffold": scaf, "holdout_molecule": mid,
                "holdout_parent": key, "holdout_scaffold": scaf}
        overlap = [name for name, value in keys.items() if value in holds[name]]
        flags = []
        if a["target_chembl_id"] != "CHEMBL2337" or str(a["target_tax_id"]) != "9606":
            flags.append("different_target")
        if not task:
            flags.append("unverified_species_or_incompatible_readout")
        if rel != "=":
            flags.append("nonexact_or_missing_relation")
        if units != ("nM" if conc else "%") or not math.isfinite(v) or (conc and v <= 0):
            flags.append("missing_or_invalid_value_units")
        if a.get("standard_upper_value") is not None:
            flags.append("interval")
        if (a.get("data_validity_comment") not in (None, "Manually validated")
                or a.get("potential_duplicate") or not smiles or assay.get("variant_sequence")
                or a.get("assay_variant_accession") or a.get("assay_variant_mutation")):
            flags.append("quality_structure_or_variant")
        if task and task not in FIT_TASKS:
            flags.append("descriptive_endpoint_only")
        records.append({
            "activity_id": a["activity_id"], "source_record_id": a["record_id"],
            "molecule_id": mid, "document_id": doc,
            "assay_id": aid, "standard_type": endpoint, "source_type": a["type"],
            "standard_relation": rel, "standard_value": value, "standard_units": units,
            "smiles": smiles, "parent_connectivity": key, "scaffold": scaf,
            "assay_review": review_assay(assay), "auxiliary_task": task,
            "dose_uM": FIXED_UPTAKE_UM.get(aid), "quality_flags": "|".join(flags),
            "held_out_flags": "|".join(overlap), "fit_status": (flags + overlap or ["eligible"])[0],
        })
    frame = pd.DataFrame(records)
    eligible = frame[frame.fit_status.eq("eligible")]
    groups = []
    for (smiles, task), g in eligible.groupby(["smiles", "auxiliary_task"], sort=True):
        if len(g[["document_id", "assay_id"]].drop_duplicates()) != 1:
            frame.loc[g.index, "fit_status"] = "multiple_assay_contexts_for_task"
            continue
        r = g.iloc[0]
        numbers = g.standard_value.astype(float).map(lambda v: 9 - math.log10(v))
        if g.source_record_id.nunique() > 1 and numbers.nunique() > 1:
            stereo = Chem.FindPotentialStereo(Chem.MolFromSmiles(smiles))
            if any(c.specified == Chem.StereoSpecified.Unspecified for c in stereo):
                frame.loc[g.index, "fit_status"] = "distinct_source_records_unresolved_stereochemistry"
                continue
        frame.loc[g.index, "fit_status"] = "trained"
        groups.append({"smiles": smiles, "scaffold": r.scaffold,
                       "parent_connectivity": r.parent_connectivity, "task": task,
                       "target": numbers.median(), "target_min": numbers.min(),
                       "target_max": numbers.max(), "n_measurements": len(g),
                       "molecule_ids": "|".join(sorted(set(g.molecule_id))),
                       "activity_ids": "|".join(map(str, sorted(g.activity_id))),
                       "assay_id": r.assay_id, "document_id": r.document_id})
    aux = pd.DataFrame(groups)
    frame.to_csv(HERE / "measurement_audit.csv", index=False)
    aux.to_csv(HERE / "auxiliary_labels.csv", index=False)
    frame.groupby(["standard_type", "standard_units", "standard_relation"], dropna=False
                  ).size().rename("measurements").reset_index().to_csv(HERE / "endpoint_counts.csv", index=False)
    assay_rows = []
    for (aid, endpoint), g in frame.groupby(["assay_id", "standard_type"]):
        a = assays[aid]
        assay_rows.append({"assay_id": aid, "document_id": a["document_chembl_id"],
                           "standard_type": endpoint, "task": g.auxiliary_task.iloc[0],
                           "description": a["description"], "review": review_assay(a),
                           "confidence_score": a["confidence_score"], "records": len(g),
                           "trained_measurements": g.fit_status.eq("trained").sum()})
    pd.DataFrame(assay_rows).to_csv(HERE / "assay_review.csv", index=False)

    # The broader historical assay review also found patent Ki intervals under
    # other target assignments. None of these are point-valued auxiliary targets.
    extra_path = REVIEW / "extra_glyt1_activities.csv.gz"
    extra_manifest = json.loads((REVIEW / "extra_activity_manifest.json").read_text(encoding="utf-8"))
    if extra_manifest["release"]["chembl_db_version"] != manifest["chembl_db_version"] or digest(extra_path) != extra_manifest["file_sha256"]:
        raise ValueError("Auxiliary assay-review snapshot changed")
    extra = pd.read_csv(extra_path)
    extra = extra[extra.standard_type.isin(ENDPOINTS)]
    if set(extra.activity_id) & set(frame.activity_id) or extra.standard_relation.eq("=").any():
        raise ValueError("Review supplemental assay assignments and new exact values")
    (extra.groupby(["assay_id", "target_chembl_id", "standard_type", "standard_relation", "standard_units"],
                   dropna=False).size().rename("records").reset_index()
     .merge(pd.read_csv(REVIEW / "reviewed_assays.csv")[["assay_id", "document_id", "measurement_kind"]], on="assay_id", validate="many_to_one")
     .to_csv(HERE / "supplemental_intervals.csv", index=False))
    train = splits[splits.split.eq("train")]
    assert not set(aux.scaffold) & (holds["patent_scaffold"] | holds["holdout_scaffold"])
    assert not set(aux.parent_connectivity) & (holds["patent_parent"] | holds["holdout_parent"])
    assert not set(aux.document_id) & holds["patent_document"]
    assert set(aux.task) == set(FIT_TASKS) and not aux.duplicated(["smiles", "task"]).any()
    counts = {
        "release": manifest["chembl_db_version"], "target": manifest["target"],
        "target_activity_records": len(activities), "target_assays": len(assays),
        "endpoint_measurements": frame.standard_type.value_counts().to_dict(),
        "included_measurements": frame.loc[frame.fit_status.eq("trained"), "auxiliary_task"].value_counts().to_dict(),
        "task_structure_labels": aux.task.value_counts().to_dict(),
        "auxiliary_unique_isomeric_structures": aux.smiles.nunique(),
        "primary_train_graphs": len(train), "combined_train_graphs": len(set(train.smiles) | set(aux.smiles)),
        "combined_train_scaffolds": len(set(train.scaffold) | set(aux.scaffold)),
        "primary_train_scaffolds": train.scaffold.nunique(),
        "new_parent_connectivities_over_primary_training": len(set(aux.parent_connectivity) - set(train.smiles.map(parent))),
        "primary_trained_structures_with_auxiliary": len(set(train.smiles) & set(aux.smiles)),
        "unique_auxiliary_scaffolds": aux.scaffold.nunique(),
        "supplemental_other_target_assigned_interval_records": len(extra),
        "patent_documents": sorted(holds["patent_document"]),
        "sha256": {str(p.relative_to(EXP).as_posix()): digest(p) for p in
                   (EXP / "data/raw/glyt1_manifest.json", SPLITS, PATENTS, EXP / "data/curated.csv", extra_path,
                    HERE / "measurement_audit.csv", HERE / "auxiliary_labels.csv")},
    }
    (HERE / "curation_summary.json").write_text(json.dumps(counts, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in counts.items() if k != "sha256"}, indent=2))


if __name__ == "__main__":
    audit()
