"""Trace the final representatives' ChEMBL assay and document annotations back to source records."""
import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
from urllib.parse import urlencode, urljoin

from fetch_source import get_json

HERE = Path(__file__).resolve().parent
OUT = HERE / "selection"
API = "https://www.ebi.ac.uk/chembl/api/data/"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refresh", action="store_true", help="fetch fresh provenance from the same ChEMBL release")
    args = parser.parse_args()
    with (OUT / "representatives.csv").open(encoding="utf-8-sig", newline="") as f:
        ids = [r["molecule_id"] for r in csv.DictReader(f)]
    dest = OUT / "representative_provenance.json"
    if dest.exists() and not args.refresh:
        cached = json.loads(dest.read_text(encoding="utf-8"))
        if cached.get("representatives") == ids:
            print(f"Reused the ChEMBL annotations for {len(ids)} representatives")
            return
    version = get_json(API+"status.json")["chembl_db_version"]
    if version != "ChEMBL_37":
        raise ValueError("Live release changed; use the archived annotations")
    fields = ["molecule_chembl_id","target_chembl_id","target_pref_name","target_organism",
              "assay_chembl_id","standard_type","document_chembl_id"]
    urls, activities = [], []
    if ids:
        url = API + "activity.json?" + urlencode({"molecule_chembl_id__in": ",".join(ids),
                                                   "only": ",".join(fields), "limit": 1000, "order_by": "activity_id"})
        while url:
            page = get_json(url)
            urls.append(url)
            activities.extend(page["activities"])
            url = urljoin(API, page["page_meta"]["next"]) if page["page_meta"]["next"] else None
        if len(activities) != page["page_meta"]["total_count"]:
            raise ValueError("Incomplete annotation query")
    evidence = []
    for entity, key, wanted in [
        ("assay","assay_chembl_id",["description","assay_type","target_chembl_id","document_chembl_id"]),
        ("document","document_chembl_id",["title","year","doi","patent_id","pubmed_id"])]:
        for accession in sorted({r[key] for r in activities if r.get(key)}):
            url = API + f"{entity}/{accession}.json"
            record = get_json(url)
            evidence.append({"url": url, "record": {k: record.get(k) for k in [key,*wanted]}})
    result = {"release": version, "representatives": ids, "retrieved_utc": datetime.now(timezone.utc).isoformat(),
              "role": "Retrospective source check on the selected compounds. No assay outcome used to fit or rank.",
              "activity_urls": urls, "count": len(activities), "activity_records": activities,
              "document_and_assay": evidence}
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    tmp.replace(dest)
    print(f"Archived {len(activities)} ChEMBL annotations for {len(ids)} representatives.")


if __name__ == "__main__":
    main()
