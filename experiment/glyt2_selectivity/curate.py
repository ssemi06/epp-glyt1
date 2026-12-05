"""Replay the single-target human GlyT2 uptake regression cohort in ChEMBL 37."""
from collections import defaultdict
import gzip
import hashlib
import json
import math
from pathlib import Path
from statistics import median
import sys

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from chemistry import scaffold_smiles, standardize_smiles

TARGET = "CHEMBL3060"
REVIEWED = {
    "CHEMBL1073599": ("include", "10.1016/j.bmcl.2009.12.071", "Assay specifies human GlyT2-mediated glycine uptake in HEK293."),
    "CHEMBL3390091": ("include", "10.1016/j.bmcl.2014.06.059", "ChEMBL assay and PubChem AID 1162231 specify tritiated glycine uptake in human GlyT2-transfected HEK293. Paper reports concentration-response IC50."),
    "CHEMBL4434264": ("include", "10.1021/acsmedchemlett.9b00003", "Primary Table 2 and Fig. S8. Human GlyT2 uptake in porcine aortic endothelial cells. The corresponding GlyT1 construct in this paper is mouse."),
    "CHEMBL903409": ("include", "10.1016/j.bmcl.2006.12.109", "ChEMBL explicitly identifies human GlyT2 and tritiated glycine uptake in HEK293."),
    "CHEMBL680554": ("include", "10.1021/jm0011272", "Previous paired source review, Table 1 and notes 11-12, establishes human GlyT2 uptake in CHO. GlyT2 records have original and standardized nM units. The correction of four GlyT1 bounds does not affect GlyT2."),
    "CHEMBL4219901": ("include", "10.1111/bph.12343", "The secondary record reproduces the independent primary Figure 1 result for ALX-1393 at 100 nM in human transporter-expressing HEK293. Remove cross-assay repeats below."),
    "CHEMBL680555": ("indirect_uptake_evidence", "10.1016/j.bmcl.2003.09.080", "Explicit hGlyT2 in CHO, homolog database mapping. The conference abstract and primary patent corroborate this series, but the publication assay readout could not be directly verified. Preserve exact values separately."),
    "CHEMBL1838605": ("uncertain_species", "10.1016/j.bmcl.2011.07.096", "HEK293 refers to the host. Transporter species is unresolved, with homolog mapping, as recorded in the existing paired source review."),
    "CHEMBL2328381": ("include", "", "Explicit human transport, HEK293 and tritiated glycine uptake. Censored values cannot supply exact labels."),
    "CHEMBL4195543": ("include", "10.1021/acs.jmedchem.8b00372", "Human GlyT2-expressing HEK293, radiolabeled uptake. Censored records remain in audit."),
    "CHEMBL4429877": ("include", "", "Explicit human GlyT2 in HEK293, radiolabeled uptake. Censored records remain in audit."),
    "CHEMBL923316": ("include", "10.1016/j.bmcl.2007.06.074", "Human GlyT2, BE(2)-C radiolabeled glycine uptake; censored records remain in audit."),
    "CHEMBL4219905": ("secondary_reference", "10.1021/acs.jmedchem.7b00956", "Org-25543 reference duplicated from primary CHO experiment."),
    "CHEMBL4219914": ("secondary_reference", "10.1021/acs.jmedchem.7b00956", "Previously published reference activity."),
    "CHEMBL4357110": ("secondary_reference", "10.1021/acs.jmedchem.9b01237", "Review repeats the primary CHO Org-25543 value."),
    "CHEMBL4481259": ("secondary_reference", "10.1021/acs.jmedchem.8b01775", "Reported comparator from earlier HEK293 uptake work, ChEMBL duplicate flag."),
    "CHEMBL4481263": ("secondary_reference", "10.1021/acs.jmedchem.8b01775", "Previously published ALX-1393 reference in uptake assay."),
    "CHEMBL5723543": ("secondary_reference", "10.6019/CHEMBL5723379", "EUbOPEN literature compilation repeats 16 nM for the hydrochloride of Org-25543. The free-base parent is represented in the primary record."),
    "CHEMBL4481227": ("fixed_concentration", "10.1021/acs.jmedchem.8b01775", "GlyT2-labelled uptake assay deposited on GlyT1; readout at fixed concentrations. Zero IC50/EC50 in this snapshot."),
}


def review(assay):
    aid = assay["assay_chembl_id"]
    if aid in REVIEWED:
        return REVIEWED[aid]
    description = assay["description"].lower()
    if assay["target_chembl_id"] != TARGET:
        return "other_target", "", "Outside the target-mapped GlyT2 series and reviewed correction."
    if "voltage" in description or "membrane potential" in description:
        return "current_or_membrane_potential", "", "Electrical readout."
    if "displacement" in description:
        return "binding_displacement", "", "Displacement rather than uptake."
    if "unknown origin" in description:
        return "uncertain_species", "", "Species unresolved."
    return "uptake_not_verified", "", "No verified human GlyT2 uptake IC50 in this assay."


def summarize_structures(eligible):
    rows = []
    for smiles, group in eligible.groupby("smiles", sort=True):
        if group.assay_id.nunique() != 1 or group.document_id.nunique() != 1:
            raise ValueError("Assay or document collision")
        ids = sorted(group.molecule_id.unique(), key=lambda x: int(x[6:]))
        values = [9 - math.log10(v) for v in group.standard_value.astype(float)]
        rows.append({"molecule_id": ids[0], "smiles": smiles, "pIC50": round(median(values), 9),
                     "scaffold": scaffold_smiles(smiles), "assay_id": group.assay_id.iloc[0],
                     "document_id": group.document_id.iloc[0],
                     "activity_ids": "|".join(map(str, sorted(group.activity_id))),
                     "molecule_ids": "|".join(ids), "n_measurements": len(group),
                     "pIC50_min": min(values), "pIC50_max": max(values)})
    return pd.DataFrame(rows)


def main():
    path = EXP / "followup/glyt2_snapshot.json.gz"
    manifest = json.loads((path.parent / "glyt2_sources.json").read_text(encoding="utf-8"))
    if manifest["release"] != "ChEMBL_37" or hashlib.sha256(path.read_bytes()).hexdigest() != manifest["snapshot_sha256"]:
        raise ValueError("Release or receipt mismatch")
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        snapshot = json.load(stream)
    target = snapshot["target"]
    if (target["target_chembl_id"] != TARGET or target["tax_id"] != 9606 or
            {row["accession"] for row in target["target_components"]} != {"Q9Y345"}):
        raise ValueError("Unexpected target")
    assays = {row["assay_chembl_id"]: row for row in snapshot["assays"]}
    reviews = {aid: review(assay) for aid, assay in assays.items()}
    if not set(REVIEWED).issubset(assays):
        raise ValueError("A reviewed assay is absent")
    rows, context = [], defaultdict(list)
    for a in snapshot["activities"]:
        aid = a["assay_chembl_id"]
        if a["document_chembl_id"] != assays[aid]["document_chembl_id"] or a["target_chembl_id"] != assays[aid]["target_chembl_id"]:
            raise ValueError("Activity and assay annotation differ")
        smiles = standardize_smiles(a["canonical_smiles"])
        verdict = reviews[aid][0]
        try:
            nM = float(a["standard_value"])
        except (TypeError, ValueError):
            nM = math.nan
        checks = [(a["standard_type"] != "IC50", "other_endpoint"),
                  (a["standard_relation"] != "=", "not_exact"),
                  (a["standard_units"] != "nM", "wrong_units"),
                  (not math.isfinite(nM) or nM <= 0, "invalid_value"),
                  (a["standard_upper_value"] is not None, "interval"),
                  (bool(a["assay_variant_accession"] or a["assay_variant_mutation"] or
                        assays[aid]["variant_sequence"] and assays[aid]["variant_sequence"].get("mutation")), "variant"),
                  (bool(a["potential_duplicate"]), "flagged_duplicate"),
                  (a["data_validity_comment"] not in (None, "Manually validated"), "validity_warning"),
                  (not smiles, "missing_structure")]
        flags = [key for reject, key in checks if reject]
        if verdict != "include":
            flags.insert(0, verdict)
        record = {"activity_id": a["activity_id"], "molecule_id": a["molecule_chembl_id"], "smiles": smiles,
                  "assay_id": aid, "document_id": a["document_chembl_id"], "target_id": a["target_chembl_id"],
                  "standard_type": a["standard_type"], "standard_relation": a["standard_relation"],
                  "standard_value": a["standard_value"], "standard_units": a["standard_units"],
                  "deposited_type": a.get("type"), "deposited_relation": a.get("relation"),
                  "deposited_value": a.get("value"), "deposited_units": a.get("units"), "flags": flags}
        rows.append(record)
        if not flags:
            context[smiles].append(record)
    for group in context.values():
        if len({(r["assay_id"], r["document_id"]) for r in group}) > 1:
            for row in group:
                row["flags"].append("cross_assay_parent")
    for row in rows:
        flags = row.pop("flags")
        row["first_exclusion"] = flags[0] if flags else "included"
        row["all_exclusions"] = "|".join(flags)
    audit = pd.DataFrame(rows)
    if audit.activity_id.duplicated().any():
        raise ValueError("Duplicate activity ID")
    curated = summarize_structures(audit[audit.first_exclusion.eq("included")])
    sensitivity = summarize_structures(audit[audit.all_exclusions.eq("indirect_uptake_evidence")])
    if set(sensitivity.smiles) & set(curated.smiles) or curated.molecule_id.duplicated().any():
        raise ValueError("Duplicate compound across cohorts")
    audit.to_csv(HERE / "curat_measurements.csv", index=False)
    curated.to_csv(HERE / "curated.csv", index=False)
    sensitivity.to_csv(HERE / "curation_sensitivity.csv", index=False)
    listings = []
    for aid, assay in sorted(assays.items()):
        verdict, doi, reason = reviews[aid]
        group = audit[audit.assay_id.eq(aid)]
        listings.append({"assay_id": aid, "document_id": assay["document_chembl_id"], "target_id": assay["target_chembl_id"],
                         "description": assay["description"], "confidence_score": assay["confidence_score"],
                         "relationship": assay["relationship_type"], "decision": verdict, "rationale": reason,
                         "paper_doi": doi, "activity_rows": len(group), "IC50_rows": group.standard_type.eq("IC50").sum(),
                         "exact_IC50_rows": (group.standard_type.eq("IC50") & group.standard_relation.eq("=")).sum(),
                         "included_rows": group.first_exclusion.eq("included").sum()})
    pd.DataFrame(listings).to_csv(HERE / "curation_assays.csv", index=False)
    ic50 = audit[audit.target_id.eq(TARGET) & audit.standard_type.eq("IC50")]
    summary = {"release": manifest["release"], "source": "experiment/followup/glyt2_snapshot.json.gz",
               "snapshot_sha256": manifest["snapshot_sha256"], "target": TARGET, "uniprot": "Q9Y345",
               "scope": "Frozen target-mapped IC50/EC50 plus saved supplementary assays from the GlyT1 document search. Reconciles the full frozen snapshot.",
               "all_snapshot_rows": len(audit), "target_mapped_IC50_rows": len(ic50),
               "target_mapped_IC50_relation_counts": ic50.standard_relation.fillna("missing").value_counts().to_dict(),
               "target_mapped_IC50_first_exclusions": ic50.first_exclusion.value_counts().to_dict(),
               "exact_uptake_rows_before_context_check": sum(map(len, context.values())),
               "cross_assay_parents_omitted": int(audit.loc[audit.first_exclusion.eq("cross_assay_parent"), "smiles"].nunique()),
               "included_activity_rows": int(audit.first_exclusion.eq("included").sum()),
               "unique_structures": len(curated), "scaffolds": curated.scaffold.nunique(),
               "documents": curated.document_id.nunique(), "assays": curated.assay_id.nunique(),
               "document_structure_counts": curated.document_id.value_counts().to_dict(),
               "sensitivity_only_exact_structures": len(sensitivity),
               "IC50_nM_to_pIC50": "9 - log10(IC50 in nM). Median within a single isomeric parent and assay. Omit structures with multiple qualifying assay contexts.",
               "bounds": "Inequality records remain in the audit. EC50 and fixed-dose, potential and current readouts supply no regression targets."}
    (HERE / "curation_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
