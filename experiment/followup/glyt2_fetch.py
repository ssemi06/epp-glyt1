"""Freeze release-37 assays and same-document half-inhibitory uptake endpoints."""
import gzip
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
REVIEW = EXP / "full_library" / "assay_review"
sys.path.insert(0, str(REVIEW))
from fetch_review import ACTIVITY_FIELDS, API, ASSAY_FIELDS, SEARCH, fetch, paged, status

ALIAS = (r"gly[[:space:]_-]*t[[:space:]_-]*(2|ii([abc[:space:]]|$))|"
         r"slc[[:space:]_-]*6[[:space:]_-]*a[[:space:]_-]*5|q9y345|"
         r"solute carrier family 6.{0,60}(member|number)[[:space:]_-]*5")
EXTRA_FIELDS = ["document_chembl_id", "standard_upper_value", "data_validity_comment",
                "potential_duplicate", "assay_variant_accession", "assay_variant_mutation"]


def main():
    release = status()
    urls = []
    def collect(kind, params, fields):
        rows, pages = paged(kind, params, fields, "activities" if kind == "activity" else "assays")
        urls.extend(pages)
        return rows

    target_url = API + "target/CHEMBL3060.json"
    target = fetch(target_url)
    if target["organism"] != "Homo sapiens" or "Q9Y345" not in {c["accession"] for c in target["target_components"]}:
        raise ValueError("Unexpected GlyT2 reference target")
    urls.append(target_url)
    assay_fields = ASSAY_FIELDS + ["variant_sequence", "relationship_type"]
    assays = {}
    for params in ({"target_chembl_id":"CHEMBL3060"}, {"description__iregex":ALIAS},
                   {"description__iregex":SEARCH["glycine_transport_or_uptake"]}):
        for r in collect("assay", params, assay_fields):
            assays[r["assay_chembl_id"]] = r
    with gzip.open(EXP/"data/raw/glyt1_assays.json.gz", "rt", encoding="utf8") as handle:
        docs = {r["document_chembl_id"] for r in json.load(handle)}
    import csv
    with (REVIEW/"confirmed_assay_counts.csv").open(encoding="utf8") as handle:
        docs.update(r["document_id"] for r in csv.DictReader(handle))
    candidates = sorted(a for a,r in assays.items() if r["document_chembl_id"] in docs)
    activity_fields = ACTIVITY_FIELDS + EXTRA_FIELDS
    rows = {}
    for params in [{"target_chembl_id":"CHEMBL3060"}] + [
        {"assay_chembl_id__in":",".join(candidates[i:i+24])} for i in range(0,len(candidates),24)]:
        for r in collect("activity", dict(params,standard_type__in="IC50,EC50"), activity_fields):
            rows[r["activity_id"]] = r
    if release["chembl_db_version"] != status()["chembl_db_version"]:
        raise ValueError("Release changed during retrieval")
    payload = {"target":target, "assays":[assays[k] for k in sorted(assays)],
               "activities":[rows[k] for k in sorted(rows)], "documents_considered":sorted(docs)}
    packed = gzip.compress(json.dumps(payload, sort_keys=True).encode(), mtime=0)
    (HERE/"glyt2_snapshot.json.gz").write_bytes(packed)
    manifest = {"release":release["chembl_db_version"], "target":"CHEMBL3060",
                "retrieved_utc":datetime.now(timezone.utc).isoformat(),
                "snapshot_sha256":hashlib.sha256(packed).hexdigest(),
                "scope":"Target-mapped GlyT2 IC50/EC50 plus those endpoints for target/alias/glycine-uptake search assays "
                        "that occur in the documents of the stored GlyT1 target or supplementary assay review.",
                "assays":len(assays),"candidate_assays_in_glyt1_documents":len(candidates),
                "activity_records":len(rows),"source_urls":[API+"status.json", *urls]}
    (HERE/"glyt2_sources.json").write_text(json.dumps(manifest, indent=2)+"\n",encoding="utf8")
    print("Downloaded",len(assays),"assays and", len(rows),"IC50/EC50 rows")


if __name__ == "__main__":
    main()
