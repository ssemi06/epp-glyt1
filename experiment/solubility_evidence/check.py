"""Look for published solubility measurements on the prespecified three leads and five controls."""
import csv
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from chemistry import standardize_smiles

SOURCES = {
    "source/aqsoldb_v1.csv": "7c47e021d03a5720f53cfddb7aef90c8911ea276a36306c839798733d8630332",
    "source/chembl_activities.json": "3ecf85e0449da33d79542bbe007c6744bf42c02b66c49fb3a5518e415e30c17e",
}
# These endpoints were reviewed with their assay descriptions in the hash-pinned response.
REVIEWED_ENDPOINTS = {"IC50", "Ki", "EC50", "Inhibition", "Percent Effect", "Z score"}


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def parent_key(smiles):
    parent = standardize_smiles(smiles)
    if parent:
        return Chem.MolToSmiles(Chem.MolFromSmiles(parent), isomericSmiles=False)
    return None


def main():
    RDLogger.DisableLog("rdApp.warning")
    for name, digest in SOURCES.items():
        if hashlib.sha256((HERE / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Snapshot differs from the one reviewed: {name}")

    leads = [r for r in read_rows(EXP / "selection_audit/finalist_decisions.csv") if r["scenario"] == "fixed"]
    controls = [r for r in read_rows(EXP / "retrospective_enrichment/heldout_replay.csv")
                if r["source"] == "external_patent" and r["observed_active"] == "True"
                and r["first_failure"] == "failed_physicochemical"]
    with gzip.open(EXP / "full_library/selection/qualified.csv.gz", "rt", encoding="utf-8", newline="") as stream:
        lead_ids = {r["molecule_id"] for r in leads}
        lead_esol = {r["molecule_id"]: r["esol_logS"] for r in csv.DictReader(stream) if r["molecule_id"] in lead_ids}
    rows = []
    for r in leads + controls:
        mid = r["molecule_id"]
        lead = mid in lead_ids
        rows.append(dict(molecule_id=mid, group="fixed_finalist" if lead else "external_active_ESOL_excluded",
                         parent_connectivity=parent_key(r["smiles"]),
                         reported_uptake_IC50_nM="" if lead else r["IC50_relation"] + r["bound_nM"],
                         predicted_ESOL_logS=lead_esol[mid] if lead else r["esol_logS"],
                         predicted_ADMET_logS=r.get("Solubility_AqSolDB", "")))
    keys = {r["parent_connectivity"] for r in rows}
    if (len(leads), len(controls), len(keys)) != (3, 5, 8) or None in keys:
        raise ValueError("Unexpected candidate or control cohort")

    database = read_rows(HERE / "source/aqsoldb_v1.csv")
    matches = defaultdict(list)
    missing = []
    for r in database:
        key = parent_key(r["SMILES"])
        if key is None and r["InChI"]:
            fallback = Chem.MolFromInchi(r["InChI"])
            key = parent_key(Chem.MolToSmiles(fallback)) if fallback else None
        if key is None:
            missing.append(r["ID"])
        if key in keys:
            matches[key].append(r)

    activities = json.loads((HERE / "source/chembl_activities.json").read_text(encoding="utf-8"))
    records = activities["activities"]
    if activities["page_meta"]["next"] or len(records) != activities["page_meta"]["total_count"]:
        raise ValueError("Incomplete ChEMBL response")
    if {act["standard_type"] for act in records} != REVIEWED_ENDPOINTS:
        raise ValueError("Unreviewed endpoint in ChEMBL snapshot")
    by_id = defaultdict(list)
    for act in records:
        by_id[act["parent_molecule_chembl_id"]].append(act)
    if set(by_id) != {r["molecule_id"] for r in rows}:
        raise ValueError("Unexpected ChEMBL parent ID coverage")
    for r in rows:
        source_rows = by_id[r["molecule_id"]]
        hits = matches[r["parent_connectivity"]]
        r.update(aqsoldb_matched_ids="|".join(v["ID"] for v in hits),
                 aqsoldb_reported_logS="|".join(v["Solubility"] for v in hits),
                 chembl_activity_ids="|".join(str(v["activity_id"]) for v in source_rows),
                 chembl_endpoint_types="|".join(sorted({v["standard_type"] for v in source_rows})),
                 chembl_reviewed_solubility_records=0)
    with (HERE / "evidence.csv").open("w", encoding="utf-8", newline="") as out:
        w = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    summary = dict(source_sha256=SOURCES, queried_parents=len(rows), aqsoldb_rows=len(database),
                   aqsoldb_unresolved_ids=missing, aqsoldb_matching_rows=sum(map(len, matches.values())),
                   chembl_reviewed_activities=len(records),
                   chembl_reviewed_solubility_records=0,
                   chembl_scope="All 17 endpoints and assay descriptions in this pinned snapshot reviewed; none reports measured solubility.")
    (HERE / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
