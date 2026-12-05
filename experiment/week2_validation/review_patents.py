"""Recheck the frozen ChEMBL uptake records against the two patent grant tables."""

import csv
import gzip
import json
import re
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
from urllib.request import Request, urlopen

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
API = "https://www.ebi.ac.uk/chembl/api/data"
DOCUMENTS = [
    ("CHEMBL3638740", "CHEMBL3705884", "9067871"),
    ("CHEMBL3638939", "CHEMBL3705491", "8653100"),
]
SIGNS = {"≦": "<=", "≧": ">=", "≤": "<=", "≥": ">="}


def fetch(url):
    req = Request(url, headers={"User-Agent": "GlyT1-course-source-audit/1.0"})
    with urlopen(req, timeout=45) as response:
        return response.read().decode("utf-8")


def uptake_table(page):
    table = ET.fromstring(re.search(r'<tables\b[^>]*\bid="TABLE-US-00001".*?</tables>', page, re.S)[0])
    rows = [["".join(cell.itertext()).strip() for cell in row.findall("td")] for row in table.iter("tr")]
    if not any(len(row) == 3 and row[1] == "Glycine uptake" for row in rows):
        raise ValueError("The second column in Table 1 must contain the uptake measurement")
    if not any(len(row) == 3 and row[1] == "IC50 [μmol]" for row in rows):
        raise ValueError("Unexpected Table 1 IC50 units")
    values = {}
    for row in rows:
        if len(row) != 3 or not row[0].isdigit():
            continue
        bound = re.fullmatch(r"([≦≧≤≥])\s*([.\d]+)", row[1])
        if bound:
            example = int(row[0])
            if example in values:
                raise ValueError(f"Multiple uptake results for example {example}")
            values[example] = (SIGNS[bound[1]], float(bound[2]))
    return values


def main():
    with gzip.open(EXP / "data/raw/glyt1_activities.json.gz", "rt", encoding="utf-8") as f:
        activities = json.load(f)
    with (EXP / "feedback/censored_measurements.csv").open(encoding="utf-8", newline="") as f:
        eligible = {int(row["activity_id"]): row["class_from_bound"] for row in csv.DictReader(f)}
    reviewed, documents = [], []
    for doc, assay, number in DOCUMENTS:
        publication = f"US{number}B2"
        url = f"https://patents.google.com/patent/{publication}/en"
        table = uptake_table(fetch(url))
        records_url = f"{API}/compound_record.json?document_chembl_id={doc}&limit=1000"
        response = json.loads(fetch(records_url))
        records = {r["record_id"]: r for r in response["compound_records"]}
        if response["page_meta"]["total_count"] != len(records):
            raise ValueError("Incomplete patent compound-record lookup")
        counts = Counter()
        warning_examples = []
        rows = [a for a in activities if a["assay_chembl_id"] == assay]
        for activity in rows:
            identifier = activity["activity_id"]
            rec = records[activity["record_id"]]
            if (rec["molecule_chembl_id"] != activity["molecule_chembl_id"]
                    or rec["document_chembl_id"] != doc or activity["target_chembl_id"] != "CHEMBL2337"
                    or activity["standard_type"] != "IC50" or activity["standard_units"] != "nM"):
                raise ValueError(f"Inconsistent assay or compound identity at activity {identifier}")
            examples = [int(x) for x in re.findall(rf"US{number}, (\d+)", rec["compound_name"])]
            relation, bound = activity["standard_relation"], float(activity["standard_value"])
            matches = sorted(n for n in examples if n in table and table[n][0][0] == relation
                             and table[n][1] * 1000 == bound)
            if not matches:
                raise ValueError(f"No matching Table 1 entry for activity {identifier}")
            patent_sign, patent_bound = table[matches[0]]
            if identifier not in eligible:
                if not activity["data_validity_comment"]:
                    raise ValueError(f"Investigate the exclusion of activity {identifier}")
                counts["excluded_by_archived_quality_rule"] += 1
                if patent_sign == ">=":
                    warning_examples.extend(matches)
                continue
            label = eligible[identifier]
            counts[label] += 1
            if label == "unresolved_at_cutoff":
                continue
            reviewed.append({
                "activity_id": identifier, "molecule_id": rec["molecule_chembl_id"], "document_id": doc,
                "assay_id": assay, "patent_id": publication, "patent_examples": "|".join(map(str, matches)),
                "record_id": rec["record_id"], "record_example_names": rec["compound_name"],
                "patent_relation": patent_sign, "patent_table_value": patent_bound,
                "patent_bound_nM": patent_bound * 1000, "chembl_relation": relation, "chembl_bound_nM": bound,
                "class_from_bound": label, "patent_url": url + "#TABLE-US-00001",
            })
        documents.append({
            "document_id": doc, "assay_id": assay, "patent_id": publication,
            "patent_table": url + "#TABLE-US-00001", "chembl_document": f"{API}/document/{doc}.json",
            "chembl_assay": f"{API}/assay/{assay}.json", "chembl_compound_records": records_url,
            "patent_table_uptake_examples": len(table), "archived_uptake_activity_rows_checked": len(rows),
            "dispositions": dict(counts), "excluded_lower_bound_examples_with_quality_warning": warning_examples,
        })
    reviewed.sort(key=lambda r: (r["document_id"], r["activity_id"]))
    with (OUT / "source_review.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=reviewed[0].keys())
        writer.writeheader()
        writer.writerows(reviewed)
    review = {
        "scope": "Table 1 of two United States patent grants, biological testing section. Both disclose human GlyT1c expressed in CHO cells and [3H]-glycine uptake. Compare the glycine-uptake IC50 column. The adjacent column concerns binding.",
        "reporting": "The authors report concentration-response fitting, then publish inclusive upper or lower bounds. The table header prints IC50 [μmol]. ChEMBL's normalized nM bound is 1000 times the printed number. ChEMBL stores strict signs. At a cutoff of 10^(9 - 6.5) nM the strict and inclusive signs yield the same classifications for the tested bounds.",
        "independence": "Both patents list AbbVie Inc. and AbbVie Deutschland among the assignees and describe the same uptake method. Between-patent results therefore do not represent two independent laboratory protocols.",
        "mapping": "Match the archived activity record_id to the ChEMBL compound record and its patent example name(s). For each listed example check the inequality direction and concentration in the patent table. Some compound records have multiple example aliases, including additional compatible looser limits. The CSV preserves record names and matching example number(s).",
        "scope_of_csv": "The CSV contains every archived quality-eligible measurement in these two assays with an informative side of the project's 6.5 cutoff. Rebuild using review_patents.py. Inspect any compound record by appending /compound_record/{record_id}.json to the ChEMBL API base URL.",
        "documents": documents,
    }
    (OUT / "source_review.json").write_text(json.dumps(review, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
