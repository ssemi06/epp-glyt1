"""Retrieve a release-checked global search of ChEMBL assay descriptions and reviewed participants."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import io
import json
from pathlib import Path
import shutil
import subprocess
from urllib.parse import urlencode
from urllib.request import urlopen

DIR = Path(__file__).resolve().parent
API = "https://www.ebi.ac.uk/chembl/api/data/"
TARGET = "CHEMBL2337"
# PostgreSQL case-insensitive regexes. The last query also finds descriptions
# with no explicit transporter name. All queries cover every target annotation.
SEARCH = {
    "transporter_or_gene_alias": r"gly[[:space:]_-]*t[[:space:]_-]*(1|i([abc[:space:]]|$))|slc[[:space:]_-]*6[[:space:]_-]*a[[:space:]_-]*9|p48067|solute carrier family 6.{0,60}(member|number)[[:space:]_-]*9",
    "glycine_transport_or_uptake": r"glycine.{0,45}(transport|uptake)|(transport|uptake).{0,45}glycine",
}
ASSAY_FIELDS = ["assay_chembl_id","target_chembl_id","document_chembl_id","assay_organism","assay_tax_id",
                "assay_cell_type","cell_chembl_id","assay_type","confidence_score","description"]
ACTIVITY_FIELDS = ["activity_id","assay_chembl_id","target_chembl_id","molecule_chembl_id","canonical_smiles",
                   "standard_type","standard_relation","standard_value","standard_units"]


def fetch(url):
    curl = shutil.which("curl")
    if curl:
        payload = subprocess.check_output([curl,"-fsSL","--compressed","--max-time","180","--retry","3",url])
    else:
        with urlopen(url,timeout=180) as resp:
            payload=resp.read()
    return json.loads(payload)


def paged(resource, filters, fields, key):
    sort = "activity_id" if resource=="activity" else "assay_chembl_id"
    def get(offset):
        url = API + resource + ".json?" + urlencode(dict(filters, only=",".join(fields), order_by=sort, limit=1000, offset=offset))
        return fetch(url), url
    first,url=get(0)
    records,urls=list(first[key]),[url]
    count=first["page_meta"]["total_count"]
    with ThreadPoolExecutor(max_workers=4) as pool:
        for data,url in pool.map(get, range(1000,count,1000)):
            if data["page_meta"]["total_count"]!=count:
                raise ValueError("Pagination count changed")
            records.extend(data[key])
            urls.append(url)
    if len(records)!=count or len({r[sort] for r in records})!=count:
        raise ValueError("Incomplete or duplicated search result")
    return records, urls


def csv_file(path, fields, rows):
    payload=io.StringIO(newline="")
    writer=csv.DictWriter(payload,fieldnames=fields,extrasaction="ignore",lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    raw=payload.getvalue().encode("utf-8")
    if path.suffix==".gz":
        raw=gzip.compress(raw,mtime=0)
    path.write_bytes(raw)


def save(name, metadata):
    path=DIR/(name+".json")
    path.write_text(json.dumps(metadata,indent=2,ensure_ascii=False)+"\n", encoding="utf-8")


def status():
    s=fetch(API+"status.json")
    if s["chembl_db_version"]!="ChEMBL_37" or s["disinct_compounds"]!=2_921_148:
        raise ValueError("This correction was reviewed against ChEMBL release 37")
    return s


def assay_snapshot():
    state=status()
    def run(item):
        label,regex=item
        records, urls=paged("assay",{"description__iregex":regex},ASSAY_FIELDS,"assays")
        return label,records,urls
    index={}
    queries={}
    with ThreadPoolExecutor(max_workers=2) as pool:
        for label, records, urls in pool.map(run, SEARCH.items()):
            queries[label]={"regex":SEARCH[label],"assays":len(records),"urls":urls}
            for r in records:
                i=r["assay_chembl_id"]
                if i not in index:
                    index[i]=dict(r,matched_queries=[])
                index[i]["matched_queries"].append(label)
    if status()!=state:
        raise ValueError("Release changed")
    records=sorted(index.values(),key=lambda r:int(r["assay_chembl_id"][6:]))
    for r in records:
        r["matched_queries"]="|".join(sorted(r["matched_queries"]))
    file=DIR/"assay_search.csv.gz"
    csv_file(file,ASSAY_FIELDS+["matched_queries"],records)
    save("assay_search_manifest",{"release":state, "retrieved_utc":datetime.now(timezone.utc).isoformat(),
        "queries":queries,"unique_assays":len(records),"outside_annotated_target":sum(r["target_chembl_id"]!=TARGET for r in records),
        "file_sha256":hashlib.sha256(file.read_bytes()).hexdigest()})
    print(f"Captured {len(records)} matching assay descriptions",flush=True)


def activities():
    state=status()
    with (DIR/"reviewed_assays.csv").open(encoding="utf-8", newline="") as f:
        confirmed=sorted(r["assay_id"] for r in csv.DictReader(f) if r["verdict"]=="confirmed_human_GlyT1")
    if not confirmed:
        raise ValueError("No confirmed assays")
    records,urls=paged("activity",{"assay_chembl_id__in":",".join(confirmed)},ACTIVITY_FIELDS,"activities")
    if status()!=state or any(r["assay_chembl_id"] not in confirmed or r["target_chembl_id"]==TARGET for r in records):
        raise ValueError("Unexpected assay or release")
    rows=[dict(r,assay_id=r["assay_chembl_id"],molecule_id=r["molecule_chembl_id"]) for r in records]
    cols=["activity_id","assay_id","target_chembl_id","molecule_id","canonical_smiles",*ACTIVITY_FIELDS[5:]]
    file=DIR/"extra_glyt1_activities.csv.gz"
    csv_file(file,cols,rows)
    save("extra_activity_manifest",{"release":state,"retrieved_utc":datetime.now(timezone.utc).isoformat(),
        "urls":urls,"confirmed_assay_ids":confirmed,"records":len(records),
        "unique_molecule_ids":len({r["molecule_id"] for r in rows}),"file_sha256":hashlib.sha256(file.read_bytes()).hexdigest()})
    print(f"Captured {len(rows)} human GlyT1 activity records from {len(confirmed)} misannotated assays",flush=True)


def documents():
    ids = ["CHEMBL1134076","CHEMBL1141019","CHEMBL1157011","CHEMBL2169877",
           "CHEMBL5725823","CHEMBL5725824","CHEMBL5725984","CHEMBL1208781"]
    state=status()
    data=fetch(API+"document.json?"+urlencode({"document_chembl_id__in":",".join(ids),"limit":100}))
    if {r["document_chembl_id"] for r in data["documents"]} != set(ids) or status()!=state:
        raise ValueError("Supporting document snapshot is incomplete or from another release")
    save("supporting_documents", [{k:r.get(k) for k in ("document_chembl_id","title","doi","pubmed_id","patent_id")}
                                  for r in data["documents"]])


def summarize():
    with (DIR/"reviewed_assays.csv").open(encoding="utf-8", newline="") as h:
        review={r["assay_id"]:r for r in csv.DictReader(h) if r["verdict"]=="confirmed_human_GlyT1"}
    with gzip.open(DIR/"extra_glyt1_activities.csv.gz","rt",encoding="utf-8",newline="") as h:
        activities=list(csv.DictReader(h))
    with gzip.open(DIR.parents[1]/"data/raw/glyt1_activities.json.gz","rt",encoding="utf-8") as h:
        baseline={r["molecule_chembl_id"] for r in json.load(h)}
    manifest=json.loads((DIR/"extra_activity_manifest.json").read_text(encoding="utf-8"))
    actual_ids={r["molecule_id"] for r in activities}
    if (len(activities)!=len({r["activity_id"] for r in activities}) or len(activities)!=manifest["records"]
            or len(actual_ids)!=manifest["unique_molecule_ids"] or set(review)!=set(manifest["confirmed_assay_ids"])
            or hashlib.sha256((DIR/"extra_glyt1_activities.csv.gz").read_bytes()).hexdigest()!=manifest["file_sha256"]):
        raise ValueError("Assay provenance, activity snapshot or row coverage mismatch")
    report=[]
    for assay,r in sorted(review.items()):
        members=[x for x in activities if x["assay_id"]==assay]
        ids={x["molecule_id"] for x in members}
        report.append({"assay_id":assay,"target_chembl_id":r["target_chembl_id"],"document_id":r["document_id"],
                       "measurement_kind":r["measurement_kind"],"activity_records":len(members),"unique_ids":len(ids),
                       "ids_already_in_target_query":len(ids&baseline),"ids_outside_target_query":len(ids-baseline)})
    csv_file(DIR/"confirmed_assay_counts.csv",list(report[0]),report)
    print(f"{len(actual_ids)} confirmed IDs; {len(actual_ids-baseline)} IDs absent from the original target query.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=("assays","activities","documents","summarize"))
    args=parser.parse_args()
    {"assays":assay_snapshot,"activities":activities,"documents":documents,"summarize":summarize}[args.stage]()
