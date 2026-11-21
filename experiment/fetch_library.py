"""Archive the fixed ChEMBL external-screen queries. Offline replay uses these files."""
import argparse
import csv
import hashlib
import json
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import build_opener

OUT = Path(__file__).resolve().parent / "screening"
API = "https://www.ebi.ac.uk/chembl/api/data/"


def get_json(session, endpoint, params=None):
    url = API + endpoint
    if params:
        url += "?" + urlencode(params)
    curl = shutil.which("curl")
    if curl:
        response = subprocess.check_output([curl, "--fail", "--silent", "--show-error", "--location",
                                            "--compressed", "--retry", "3", "--max-time", "120", url])
        return json.loads(response), url
    for attempt in range(5):
        try:
            with session.open(url, timeout=100) as response:
                return json.load(response), response.geturl()
        except (HTTPError, URLError, TimeoutError, ConnectionError) as exc:
            retryable = not isinstance(exc, HTTPError) or exc.code in {429, 500, 502, 503, 504}
            if not retryable or attempt == 4:
                raise
            time.sleep(2 ** attempt)


def pages(session, endpoint, params, key):
    limit = 500
    def page(offset):
        return get_json(session, endpoint, dict(params, limit=limit, offset=offset))

    first, url = page(0)
    total = first["page_meta"]["total_count"]
    records, urls = first[key], [url]
    with ThreadPoolExecutor(max_workers=3) as pool:
        for data, url in pool.map(page, range(limit, total, limit)):
            records.extend(data[key])
            urls.append(url)
    id_field = "activity_id" if key == "activities" else "molecule_chembl_id"
    if len(records) != total or len({record[id_field] for record in records}) != total:
        raise ValueError("Incomplete or repeated " + endpoint + " records")
    print(f"Retrieved {total} {key}", flush=True)
    return records, urls


def atomic_csv(path, fieldnames, rows):
    temp = path.with_suffix(".tmp")
    with temp.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def read_snapshot():
    manifest = json.loads((OUT / "source_manifest.json").read_text(encoding="utf-8"))
    for name, expected in manifest["sha256"].items():
        if hashlib.sha256((OUT / name).read_bytes()).hexdigest() != expected:
            raise ValueError("Snapshot checksum mismatch in " + name)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refresh", action="store_true", help="replace the downloaded release snapshot")
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    manifest_path = OUT / "source_manifest.json"
    if manifest_path.exists() and not args.refresh:
        read_snapshot()
        print("Reusing archived external-library inputs")
        return
    session = build_opener()
    status, status_url = get_json(session, "status.json")
    ref, ref_url = get_json(session, "molecule/CHEMBL1171829.json")
    target, target_url = get_json(session, "target/CHEMBL3060.json")
    if ref["pref_name"] != "BITOPERTIN" or target["organism"] != "Homo sapiens":
        raise ValueError("ChEMBL reference mismatch")
    if "Q9Y345" not in {x["accession"] for x in target["target_components"]}:
        raise ValueError("Expected human GlyT2 accession Q9Y345")
    clinical, phase_urls = pages(session, "molecule.json", {
        "molecule_type": "Small molecule", "max_phase": 4, "order_by": "molecule_chembl_id",
        "only": "molecule_chembl_id,molecule_structures,pref_name"
    }, "molecules")
    glyt2, glyt2_urls = pages(session, "activity.json", {
        "target_chembl_id": "CHEMBL3060", "order_by": "activity_id",
        "only": "activity_id,molecule_chembl_id,canonical_smiles"
    }, "activities")
    rows = []
    for m in clinical:
        rows.append({
            "source": "phase4_small_molecule", "molecule_id": m["molecule_chembl_id"],
            "name": m.get("pref_name") or "", "activity_id": "",
            "raw_smiles": (m.get("molecule_structures") or {}).get("canonical_smiles") or ""
        })
    for a in glyt2:
        rows.append({
            "source": "human_GlyT2_record", "molecule_id": a["molecule_chembl_id"],
            "name": "", "activity_id": a["activity_id"], "raw_smiles": a.get("canonical_smiles") or ""
        })
    status_after, _ = get_json(session, "status.json")
    if status["chembl_db_version"] != status_after["chembl_db_version"]:
        raise RuntimeError("ChEMBL release changed during extraction")
    atomic_csv(OUT / "library_source.csv", ["source", "molecule_id", "name", "activity_id", "raw_smiles"], rows)
    ref_path = OUT / "reference_source.json"
    ref_path.write_text(json.dumps({
        "molecule_id": ref["molecule_chembl_id"], "name": ref["pref_name"],
        "raw_smiles": ref["molecule_structures"]["canonical_smiles"],
        "standard_inchi_key": ref["molecule_structures"]["standard_inchi_key"], "url": ref_url
    }, indent=2) + "\n", encoding="utf-8")
    manifest = {
        "retrieved_utc": datetime.now(timezone.utc).isoformat(),
        "status": status, "status_url": status_url, "target_url": target_url, "bitopertin_url": ref_url,
        "phase4_urls": phase_urls, "glyt2_urls": glyt2_urls,
        "phase4_records": len(clinical), "glyt2_records": len(glyt2),
        "source": "Data from EMBL-EBI ChEMBL (CC BY-SA 3.0). Archive stores the queried columns required for replay.",
        "sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in (OUT / "library_source.csv", ref_path)}
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Archived {len(clinical)} phase-4 molecule rows and {len(glyt2)} GlyT2 activity rows")


if __name__ == "__main__":
    main()
