"""Compare the first candidate with observed compounds in the archived assay sources."""

import argparse
from collections import Counter
import csv
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys

from rdkit import Chem

HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parents[1]
sys.path.insert(0, str(EXPERIMENT))
from chemistry import standardize_smiles

LEAD = "CHEMBL4575765"
CID = "53523837"
SNAPSHOT = HERE / "public_sources_2026-12-03.json.gz"
SOURCES = [
    ("data/raw/glyt1_activities.json.gz", "ChEMBL 사람 GlyT1 표적", "canonical_smiles"),
    ("followup/glyt2_snapshot.json.gz", "GlyT2 조회 및 같은 문헌의 비교 표적", "canonical_smiles"),
    ("full_library/assay_review/extra_glyt1_activities.csv.gz", "표적 주석을 교차 점검한 GlyT1 실험", "canonical_smiles"),
    ("data_expansion/uptake_activities.json.gz", "글리신 흡수 추가 검색", "canonical_smiles"),
    ("data_expansion/chembl/measurement_audit.csv", "ChEMBL 보완 측정 기록", "smiles"),
    ("data_expansion/pubchem/measurement_audit.csv.gz", "PubChem 보완 측정 기록", "smiles"),
    ("data_expansion/patents/bi_examples.csv", "과제에서 검토한 특허 실시예", "source_smiles"),
    ("glyt2_selectivity/pair_checks.csv", "사람 두 수송체의 문헌 측정쌍", "smiles"),
]


def load_rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        if ".json" in path.suffixes:
            obj = json.load(handle)
            return obj["activities"] if isinstance(obj, dict) else obj
        return list(csv.DictReader(handle))


@lru_cache(maxsize=None)
def parent_key(smiles):
    parent = standardize_smiles(smiles)
    if parent:
        mol = Chem.MolFromSmiles(parent)
        if mol:
            return Chem.MolToInchiKey(mol) or None
    return None


def audit_rows(records, smiles_field, key):
    tally = Counter(total=0, structure_readable=0, exact_parent=0, same_connectivity=0, id_match=0)
    id_fields = ("molecule_id", "molecule_chembl_id", "parent_molecule_chembl_id",
                 "glyt1_molecule_ids", "glyt2_molecule_ids", "cid")
    for row in records:
        tally["total"] += 1
        ids = {val for field in id_fields for val in re.split(r"[|,;\s]+", str(row.get(field) or ""))}
        tally["id_match"] += bool({LEAD, CID} & ids)
        found = parent_key(row.get(smiles_field) or "")
        if found:
            tally["structure_readable"] += 1
            tally["exact_parent"] += found == key
            tally["same_connectivity"] += found[:14] == key[:14]
    return dict(tally)


def review():
    with gzip.open(SNAPSHOT, "rt", encoding="utf-8") as stream:
        web = json.load(stream)
    molecule = web["chembl_molecule"]["data"]
    ref = next(row for row in load_rows(EXPERIMENT / "selection_audit/finalist_decisions.csv")
               if row["molecule_id"] == LEAD)
    key = parent_key(ref["smiles"])
    pubchem = web["pc_identity"]["data"]["PropertyTable"]["Properties"][0]
    if molecule["id"] != LEAD or str(pubchem["CID"]) != CID or not (
            key == molecule["standard_inchi_key"] == pubchem["InChIKey"] == parent_key(pubchem["ConnectivitySMILES"])):
        raise ValueError("Project, ChEMBL and PubChem compound identities differ")
    local = []
    for filename, label, field in SOURCES:
        path = EXPERIMENT / filename
        data = load_rows(path)
        entry = {"label": label, "source": filename, **audit_rows(data, field, key)}
        with path.open("rb") as stream:
            entry["sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
        if filename == "followup/glyt2_snapshot.json.gz":
            entry["rows_annotated_human_glyt2"] = sum(r["target_chembl_id"] == "CHEMBL3060" for r in data)
        local.append(entry)
    affinities = web["bindingdb_targets"]["data"]["getLindsByUniprotsResponse"]["affinities"]
    bindingdb = {name: audit_rows((row for row in affinities if row["query"] == name), "smile", key)
                 for name in sorted({row["query"] for row in affinities})}
    ch = web["chembl_activity"]["data"]
    if ch["page_meta"]["next"] or len(ch["rows"]) != ch["page_meta"]["total_count"]:
        raise ValueError("Incomplete ChEMBL activity response")
    pubs = web["pc_assays"]["data"]
    if any(str(row["CID"]) != CID for row in pubs):
        raise ValueError("Unexpected compound in PubChem assay response")
    matched = [{"activity_id": row["activity_id"], "aid": item["AID"]}
               for row in ch["rows"] for item in pubs
               if row["assay_title_sha256"] == item["assay_title_sha256"]]
    if (len(matched) != len(ch["rows"]) or len({r["aid"] for r in matched}) != len(pubs)
            or len({r["activity_id"] for r in matched}) != len(ch["rows"])):
        raise ValueError("Review the assay record crosswalk for this snapshot")
    pairs = load_rows(EXPERIMENT / "glyt2_selectivity/pair_checks.csv")
    positive, = [row for row in pairs if row["glyt1_molecule_ids"] == row["glyt2_molecule_ids"] == "CHEMBL475562"
                 and row["glyt1_relation"] == row["glyt2_relation"] == "=" and row["endpoint"] == "IC50"]
    if not key or key == parent_key(positive["smiles"]) or not parent_key(positive["smiles"]):
        raise ValueError("The independent measurement control must be a different, readable structure")
    return {"candidate": LEAD, "pubchem_cid": CID, "standard_parent_inchikey": key, "local": local,
            "chembl_activity_ids": [r["activity_id"] for r in ch["rows"]],
            "chembl_target_ic50_rows": sum(r["target_chembl_id"] in {"CHEMBL2337", "CHEMBL3060"}
                                          and r["standard_type"] == "IC50" for r in ch["rows"]),
            "pubchem_assay_ids": [r["AID"] for r in pubs], "assays_matched_by_title": matched,
            "bindingdb": bindingdb,
            "bindingdb_compound_hits": int(web["bindingdb_exact"]["data"]["getLindsByUniprotResponse"]["bdb.hit"]),
            "europe_pmc_hits": web["epmc_exact"]["data"]["hitCount"],
            "measurement_control": {k: positive[k] for k in (
                "glyt1_molecule_ids", "glyt1_nM", "glyt2_nM", "glyt1_assay", "glyt2_assay", "source_doi")},
            "measurement_control_t2_over_t1": float(positive["glyt2_nM"]) / float(positive["glyt1_nM"])}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Write the recalculation to a JSON file")
    parser.add_argument("--check", type=Path, help="Verify the recalculation against a saved JSON file")
    args = parser.parse_args()
    audited = review()
    if args.check and audited != json.loads(args.check.read_text(encoding="utf-8")):
        raise ValueError(f"Recalculated measurements or source files differ from {args.check}")
    result = json.dumps(audited, ensure_ascii=False, indent=2) + "\n"
    if args.output:
        args.output.write_text(result, encoding="utf-8", newline="\n")
    print(result)
