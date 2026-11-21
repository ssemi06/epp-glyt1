"""Replay the human GlyT1 uptake curation from the checked-in ChEMBL snapshot."""
import csv
import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

from chemistry import scaffold_smiles, standardize_smiles
from fetch_glyt1 import RAW, TARGET


DATA = RAW.parent

# Assay descriptions manually reviewed in ChEMBL 37. A ChEMBL binding assay
# category includes some cellular uptake assays, so the measured readout governs.
UPTAKE = {
    "CHEMBL1007112", "CHEMBL1177033", "CHEMBL1639759", "CHEMBL1944458",
    "CHEMBL1944459", "CHEMBL2328380", "CHEMBL3266587", "CHEMBL4195521",
    "CHEMBL4219902", "CHEMBL4219906", "CHEMBL4221489", "CHEMBL4357108",
    "CHEMBL4429876", "CHEMBL4434265", "CHEMBL4434266", "CHEMBL4481228",
    "CHEMBL4624480", "CHEMBL5723530", "CHEMBL5723533", "CHEMBL5732342",
    "CHEMBL828567", "CHEMBL862962", "CHEMBL863598", "CHEMBL864835",
    "CHEMBL865813", "CHEMBL867170", "CHEMBL871493", "CHEMBL903197",
    "CHEMBL924334", "CHEMBL993724", "CHEMBL995040",
}
# These two patents explicitly name recombinant *human GlyT1c* and describe
# radiolabelled glycine uptake in CHO cells, despite the homolog mapping code.
EXPLICIT_HUMAN_PATENT = {"CHEMBL3705491", "CHEMBL3705884"}
FIXED_CONCENTRATION = {"CHEMBL3390090", "CHEMBL993725", "CHEMBL867171"}


def review_assay(a):
    desc = a["description"].lower()
    aid = a["assay_chembl_id"]
    if "glyt2" in desc:
        return "different_target_in_description"
    if "rat hippocampus" in desc:
        return "nonhuman_target_in_description"
    if "unknown origin" in desc:
        return "target_species_ambiguous"
    if a.get("variant_sequence"):
        return "variant_assay"
    if aid in EXPLICIT_HUMAN_PATENT and "human glyt1c" in desc and "glycine uptake" in desc:
        return "accepted_explicit_recombinant_human_despite_homology_code"
    if aid in UPTAKE and a["confidence_score"] == 9 and a["assay_tax_id"] == 9606:
        return "accepted_direct_human_uptake"
    if any(t in desc for t in ("radioligand binding", "radiometric assay of binding",
                               "binding affinity", "displacement", "binding to human")):
        return "binding_or_displacement"
    if any(t in desc for t in ("membrane current", "membrane potential", "channel current")):
        return "electrophysiology_or_indirect_readout"
    if aid in FIXED_CONCENTRATION:
        return "fixed_concentration_description"
    if a["confidence_score"] < 9 and not ("human glyt1" in desc or "human glycine transporter" in desc):
        return "target_species_ambiguous"
    return "no_verified_glycine_uptake_readout"


def write_table(name, columns, rows):
    with (DATA / name).open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=columns, extrasaction="ignore", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def load_snapshot():
    manifest = json.loads((RAW / "glyt1_manifest.json").read_text(encoding="utf-8"))
    for name, details in manifest["files"].items():
        if hashlib.sha256((RAW / name).read_bytes()).hexdigest() != details["sha256"]:
            raise ValueError(f"Raw data checksum mismatch: {name}")
    if manifest["chembl_db_version"] != "ChEMBL_37":
        raise ValueError("The reviewed assay list is for ChEMBL 37. Review new descriptions before updating.")
    target = json.loads((RAW / "glyt1_target.json").read_text(encoding="utf-8"))
    if target["tax_id"] != 9606 or not any(c["accession"] == "P48067" for c in target["target_components"]):
        raise ValueError("Unexpected organism or UniProt accession")
    with gzip.open(RAW / "glyt1_activities.json.gz", "rt", encoding="utf-8") as f:
        acts = json.load(f)
    with gzip.open(RAW / "glyt1_assays.json.gz", "rt", encoding="utf-8") as f:
        assays = {a["assay_chembl_id"]: a for a in json.load(f)}
    return manifest, acts, assays


def main():
    manifest, acts, assays = load_snapshot()
    assay_verdict = {i: review_assay(a) for i, a in assays.items()}
    assert all(assay_verdict[i].startswith("accepted_") for i in UPTAKE | EXPLICIT_HUMAN_PATENT)
    flags_count, first_count = Counter(), Counter()
    n_by_assay, exact_by_assay = Counter(), Counter()
    target_structures, by_structure, audit = set(), defaultdict(list), []
    for a in acts:
        aid = a["assay_chembl_id"]
        n_by_assay[aid] += 1
        assay_status = assay_verdict[aid]
        s = standardize_smiles(a["canonical_smiles"])
        if s:
            target_structures.add((a["molecule_chembl_id"], s))
        flags = []
        if a["target_chembl_id"] != TARGET or str(a["target_tax_id"]) != "9606":
            flags.append("wrong_target_or_species")
        if a["standard_type"] != "IC50":
            flags.append("other_endpoint_type")
        if a["standard_relation"] != "=":
            flags.append("qualifier_or_missing_relation")
        if a["standard_units"] != "nM":
            flags.append("wrong_or_missing_units")
        if not flags:
            exact_by_assay[aid] += 1
        if not assay_status.startswith("accepted_"):
            flags.append(assay_status)
        try:
            val = float(a["standard_value"])
        except (ValueError, TypeError):
            val = float("nan")
        if not (math.isfinite(val) and val > 0):
            flags.append("nonpositive_or_missing_value")
        if a.get("standard_upper_value") is not None:
            flags.append("interval_measurement")
        if a.get("data_validity_comment") not in (None, "Manually validated"):
            flags.append("chembl_validity_warning")
        if a.get("potential_duplicate"):
            flags.append("chembl_potential_duplicate")
        if a.get("assay_variant_accession") or a.get("assay_variant_mutation"):
            flags.append("variant_measurement")
        if not s:
            flags.append("invalid_or_missing_smiles")
        row = {"activity_id": a["activity_id"], "molecule_id": a["molecule_chembl_id"],
               "assay_id": aid, "document_id": a["document_chembl_id"], "smiles": s,
               "standard_type": a["standard_type"], "standard_relation": a["standard_relation"],
               "standard_units": a["standard_units"], "standard_value": a["standard_value"],
               "assay_review": assay_status, "flags": flags}
        audit.append(row)
        if not flags:
            by_structure[s].append(row)

    curated = []
    n_eligible = sum(map(len, by_structure.values()))
    excluded_across = 0
    for s, group in sorted(by_structure.items()):
        conditions = {(r["assay_id"], r["document_id"]) for r in group}
        # Conditions can shift IC50; avoid both cross-assay aggregation and
        # selecting the strongest observation. Preserve exclusions in the audit.
        if len(conditions) > 1:
            excluded_across += len(group)
            for r in group:
                r["flags"].append("same_structure_multiple_assay_contexts")
            continue
        values = [9 - math.log10(float(r["standard_value"])) for r in group]
        ids = sorted({r["molecule_id"] for r in group}, key=lambda i: int(i[6:]))
        assay, document = next(iter(conditions))
        curated.append({"molecule_id": ids[0], "smiles": s, "pIC50": f"{median(values):.9f}",
                        "scaffold": scaffold_smiles(s), "assay_id": assay, "document_id": document,
                        "activity_ids": "|".join(str(i) for i in sorted(r["activity_id"] for r in group)),
                        "molecule_ids": "|".join(ids), "n_measurements": len(group),
                        "pIC50_min": f"{min(values):.9f}", "pIC50_max": f"{max(values):.9f}"})
    for r in audit:
        flags_count.update(r["flags"])
        r["first_exclusion"] = r["flags"][0] if r["flags"] else "included"
        first_count[r["first_exclusion"]] += 1
        r["all_exclusions"] = "|".join(r["flags"])

    write_table("curated.csv", ["molecule_id", "smiles", "pIC50", "scaffold", "assay_id",
                                "document_id", "activity_ids", "molecule_ids", "n_measurements",
                                "pIC50_min", "pIC50_max"], curated)
    write_table("target_structures.csv", ["molecule_id", "smiles"],
                ({"molecule_id": i, "smiles": s} for i, s in sorted(target_structures)))
    write_table("measurement_audit.csv", ["activity_id", "molecule_id", "assay_id", "document_id",
                "smiles", "standard_type", "standard_relation", "standard_units", "standard_value",
                "assay_review", "first_exclusion", "all_exclusions"], audit)
    write_table("assay_audit.csv", ["assay_chembl_id", "document_chembl_id", "description", "assay_type",
                "confidence_score", "relationship_type", "assay_organism", "assay_tax_id", "review",
                "total_records", "exact_ic50_nm"],
                ({**a, "review": assay_verdict[i], "total_records": n_by_assay[i],
                  "exact_ic50_nm": exact_by_assay[i]} for i, a in sorted(assays.items())))
    # Include important zero-count checks so they can be reported without inference.
    for reason in ("invalid_or_missing_smiles", "nonpositive_or_missing_value", "wrong_target_or_species",
                   "wrong_or_missing_units", "qualifier_or_missing_relation", "interval_measurement",
                   "variant_measurement", "chembl_validity_warning", "chembl_potential_duplicate"):
        flags_count.setdefault(reason, 0)
    write_table("exclusions.csv", ["reason", "first_exclusion_records", "all_flagged_records"],
                ({"reason": reason, "first_exclusion_records": first_count[reason],
                  "all_flagged_records": flags_count[reason]} for reason in sorted(flags_count)))
    flow = [
        ("all_target_activities", "measurement", len(acts)),
        ("exact_ic50_nm", "measurement", sum(exact_by_assay.values())),
        ("reviewed_uptake_exact_ic50_nm", "measurement",
         sum(v for k, v in exact_by_assay.items() if assay_verdict[k].startswith("accepted_"))),
        ("quality_and_structure_pass", "measurement", n_eligible),
        ("single_assay_context_only", "measurement", n_eligible - excluded_across),
        ("within_context_median", "unique_standardized_structure", len(curated)),
        ("unique_murcko_scaffolds", "scaffold_group", len({r["scaffold"] for r in curated})),
    ]
    write_table("curation_flow.csv", ["stage", "unit", "count"],
                (dict(stage=s, unit=u, count=c) for s, u, c in flow))
    summary = {"release": manifest["chembl_db_version"], "retrieved_utc": manifest["retrieved_utc"],
               "n_assays_contributing": len({r["assay_id"] for r in curated}),
               "n_documents_contributing": len({r["document_id"] for r in curated}),
               "target_structure_rows": len(target_structures),
               "unique_observed_target_structures": len({s for _, s in target_structures}),
               "cross_context_structure_count": sum(len({r["assay_id"] for r in group}) > 1
                                                    for group in by_structure.values()),
               "flow": {s: c for s, _, c in flow}}
    (DATA / "curation_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
