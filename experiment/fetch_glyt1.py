"""Freeze ChEMBL activity, assay, target and release metadata with source URLs."""
import argparse
import gzip
import hashlib
import json
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urljoin
from urllib.request import urlopen


BASE = "https://www.ebi.ac.uk/chembl/api/data/"
RAW = Path(__file__).resolve().parent / "data" / "raw"
TARGET = "CHEMBL2337"


def fetch(url):
    curl = shutil.which("curl")
    if curl:
        payload = subprocess.check_output([curl, "-fsSL", "--compressed", "--retry",
                                           "3", "--max-time", "150", url])
    else:
        with urlopen(url, timeout=150) as response:
            payload = response.read()
    return json.loads(payload)


def collect(resource, key):
    url = f"{BASE}{resource}.json?target_chembl_id={TARGET}&limit=500&order_by=" + (
        "activity_id" if resource == "activity" else "assay_chembl_id")
    records, urls = [], []
    while url:
        page = fetch(url)
        urls.append(url)
        records.extend(page[key])
        meta = page["page_meta"]
        url = urljoin(BASE, meta["next"]) if meta["next"] else None
    if len(records) != meta["total_count"]:
        raise ValueError(f"Incomplete {resource} download")
    id_key = "activity_id" if resource == "activity" else "assay_chembl_id"
    if len({r[id_key] for r in records}) != len(records):
        raise ValueError(f"Duplicate {resource} IDs across pages")
    return records, urls


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refresh", action="store_true", help="replace an existing complete snapshot")
    args = parser.parse_args()
    RAW.mkdir(exist_ok=True, parents=True)
    manifest_path = RAW / "glyt1_manifest.json"
    if manifest_path.exists() and not args.refresh:
        print("Using the existing snapshot.")
        return
    started = datetime.now(timezone.utc).isoformat()
    status = fetch(BASE + "status.json")
    target = fetch(BASE + f"target/{TARGET}.json")
    activities, activity_urls = collect("activity", "activities")
    assays, assay_urls = collect("assay", "assays")
    if fetch(BASE + "status.json")["chembl_db_version"] != status["chembl_db_version"]:
        raise ValueError("ChEMBL release changed during retrieval")
    manifest = {"retrieved_utc": started, "chembl_db_version": status["chembl_db_version"],
                "target": TARGET, "records": len(activities), "assays": len(assays), "files": {}}
    for name, content, urls in [
        ("glyt1_activities.json.gz", activities, activity_urls),
        ("glyt1_assays.json.gz", assays, assay_urls),
        ("glyt1_target.json", target, [BASE + f"target/{TARGET}.json"]),
        ("glyt1_status.json", status, [BASE + "status.json"]),
    ]:
        data = json.dumps(content, sort_keys=True, ensure_ascii=False).encode("utf-8")
        if name.endswith(".gz"):
            data = gzip.compress(data, mtime=0)
        (RAW / name).write_bytes(data)
        manifest["files"][name] = {"urls": urls, "sha256": hashlib.sha256(data).hexdigest()}
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"{len(activities)} activity records, {len(assays)} assays ({status['chembl_db_version']})")


if __name__ == "__main__":
    main()
