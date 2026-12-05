"""Verify the frozen 8WFJ control inputs against the archived assay and docking records."""

import csv
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path


HERE = Path(__file__).resolve().parent
EXP = HERE.parent
PREVIOUS = EXP / "docking_validation_followup"
CONTROLS = PREVIOUS / "controls"
RAW = EXP / "data/raw"
ASSAY = "CHEMBL2328380"
DOCUMENT = "CHEMBL2321762"
TARGET = "CHEMBL2337"


def csv_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def raw_json(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        return json.load(stream)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    protocol = json.loads((HERE / "protocol.json").read_text(encoding="utf-8"))
    panel = csv_rows(CONTROLS / "panel.csv")
    source = json.loads((CONTROLS / "manifest.json").read_text(encoding="utf-8"))
    frozen = {row["molecule_id"]: row for row in protocol["controls"]}
    require(len(panel) == len(frozen) == 4 and {r["molecule_id"] for r in panel} == set(frozen),
            "Frozen control identities disagree with the archived control panel")
    require(sha256(CONTROLS / "panel.csv") == protocol["sources_sha256"]["docking_validation_followup/controls/panel.csv"],
            "Archived panel CSV checksum changed")

    assay, = [x for x in raw_json(RAW / "glyt1_assays.json.gz") if x["assay_chembl_id"] == ASSAY]
    require((assay["assay_organism"], assay["assay_cell_type"], assay["target_chembl_id"],
             assay["document_chembl_id"], assay["confidence_score"]) == ("Homo sapiens", "JAR", TARGET, DOCUMENT, 9),
            "Unexpected assay, target or document")
    records = [x for x in raw_json(RAW / "glyt1_activities.json.gz") if x["assay_chembl_id"] == ASSAY]
    activities = {str(x["activity_id"]): x for x in records}
    eligibility = csv_rows(CONTROLS / "eligibility.csv")
    require(len(records) == len(activities) == len(eligibility) and
            set(activities) == {r["activity_id"] for r in eligibility}, "Eligibility does not cover the complete assay")
    require({r["activity_id"] for r in eligibility if r["eligibility"] == "eligible"} ==
            {r["activity_id"] for r in panel}, "Frozen panel excludes eligible records or contains extra records")

    decisions = {r["molecule_id"]: r for r in csv_rows(PREVIOUS / "decisions.csv")}
    week3 = {r["molecule_id"]: r for r in csv_rows(EXP / "week3_docking/top_poses.csv")}
    checked = []
    for row in panel:
        mid = row["molecule_id"]
        activity = activities[row["activity_id"]]
        observed = float(activity["standard_value"])
        require((activity["molecule_chembl_id"], activity["document_chembl_id"], activity["target_chembl_id"],
                 activity["standard_type"], activity["standard_relation"], activity["standard_units"]) ==
                (mid, DOCUMENT, TARGET, "IC50", "=", "nM"), f"Unexpected experimental record for {mid}")
        require(observed == float(row["ic50_nM"]) == frozen[mid]["ic50_nM"], f"IC50 disagrees for {mid}")
        require(row["role"] == frozen[mid]["role"] and int(row["control_pair"]) == frozen[mid]["pair"],
                f"Role or matched pair changed for {mid}")
        require(sha256(CONTROLS / row["sdf_file"]) == row["sdf_sha256"] == frozen[mid]["sdf_sha256"],
                f"Starting conformer changed for {mid}")
        decision = decisions[mid]
        require(mid not in week3 and decision["docked"] == "False" and not decision["CNNscore"]
                and not decision["CNNaffinity"], f"An earlier result exists for {mid}")
        checked.append({"molecule_id": mid, "pair": int(row["control_pair"]), "role": row["role"],
                        "ic50_nM": observed, "activity_id": activity["activity_id"], "source": row["activity_url"],
                        "paper_compound": int(row["paper_compound"]), "paper_locator": row["paper_locator"],
                        "split_2d": row["prior_2d_split"], "sdf": (CONTROLS / row["sdf_file"]).relative_to(EXP).as_posix(),
                        "sdf_sha256": row["sdf_sha256"]})

    prior_rmsd = {x["job"]: float(x["top_rmsd_A"]) for x in csv_rows(PREVIOUS / "structural_summary.csv")}
    audit_paths = [HERE / "protocol.json", RAW / "glyt1_activities.json.gz", RAW / "glyt1_assays.json.gz",
                   CONTROLS / "prepare.py", CONTROLS / "panel.csv", CONTROLS / "manifest.json", CONTROLS / "eligibility.csv",
                   PREVIOUS / "decisions.csv", PREVIOUS / "structural_summary.csv", EXP / "week3_docking/top_poses.csv"]
    report = {
        "assay": ASSAY, "document": DOCUMENT, "target": TARGET, "organism": assay["assay_organism"],
        "cell": assay["assay_cell_type"], "endpoint": "GlyT1a glycine uptake inhibition, IC50 (nM)",
        "assay_url": source["assay"], "publication": source["paper"],
        "radiolabel_discrepancy": source["provenance_discrepancy"],
        "raw_assay_records": len(records),
        "prior_eligibility_counts": dict(sorted(Counter(r["eligibility"] for r in eligibility).items())),
        "controls": checked, "pairing": source["pairing"], "input_microstate": source["microstate_model"],
        "prior_2d_overlap": source["curation_exception"],
        "previous_studies": {
            "cognate_redocking_top_pose_rmsd_A_known_before_F1": prior_rmsd,
            "reported_control_docking_scores_in_week3_or_followup": 0,
            "F1_candidates_with_reported_week3_9J8D_scores": {
                mid: {"CNNscore": float(week3[mid]["CNNscore"]), "CNNaffinity": float(week3[mid]["CNNaffinity"])}
                for mid in protocol["candidate_budget"]
            },
        },
        "source_sha256_relative_to_experiment": {p.relative_to(EXP).as_posix(): sha256(p) for p in audit_paths},
    }
    (HERE / "panel_audit.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"Verified {len(checked)} frozen control inputs against {len(records)} same-assay ChEMBL activities.")


if __name__ == "__main__":
    main()
