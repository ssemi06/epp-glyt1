"""Archive the specified ChEMBL target and derive FECH evidence from its original responses."""

import argparse
import csv
from collections import Counter
import gzip
import hashlib
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote, urljoin

import requests
from rdkit import Chem, rdBase
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RAW = HERE / "source/chembl"
OUTPUT = ROOT / ".work/fech_offtarget/chembl.csv"
API = "https://www.ebi.ac.uk/chembl/api/data/"
TARGET = "CHEMBL3879831"
FROZEN = "ff05b58bceebf2ecf8a2c2d24f253d63fb173db873329586c5381ce1606b5570"
sys.path.insert(0, str(HERE.parent))
from chemistry import standardize_smiles
COLUMNS = ["record_id", "matched_id", "smiles", "direct_grade", "outcome", "value", "units",
           "relation", "endpoint", "source", "confirmatory_inactive", "origin_file"]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_json_bytes(data):
    if data.startswith(b"\x1f\x8b"):
        data = gzip.decompress(data)
    return json.loads(data)


class Archive:
    def __init__(self, allow_download):
        self.allow_download = allow_download
        self.path = RAW / "manifest.json"
        self.files = {}
        if self.path.exists():
            manifest = json.loads(self.path.read_text(encoding="utf-8"))
            if manifest["decision_sha256"] != FROZEN or manifest["target"] != TARGET:
                raise ValueError("ChEMBL manifest belongs to another freeze or target")
            self.files = {entry["path"]: entry for entry in manifest["files"]}
        self.session = requests.Session()
        self.session.headers.update({"Accept": "application/json", "Accept-Encoding": "identity",
                                     "User-Agent": "EPP-GlyT1 academic FECH evidence audit/1"})
        retry = Retry(total=4, backoff_factor=1, status_forcelist=(429, 500, 502, 503, 504))
        self.session.mount("https://", HTTPAdapter(max_retries=retry))

    def read(self, name, url, acceptable=(200,)):
        path = RAW / name
        if name in self.files:
            entry = self.files[name]
            data = path.read_bytes()
            if entry["url"] != url or sha(data) != entry["sha256"] or len(data) != entry["bytes"]:
                raise ValueError(f"Archived ChEMBL response differs for {name}")
            return read_json_bytes(data)
        if not self.allow_download:
            raise FileNotFoundError(f"Missing archived ChEMBL response {name}; use --download")
        if path.exists():
            raise ValueError(f"Untracked source file {name}; refusing to overwrite")
        RAW.mkdir(parents=True, exist_ok=True)
        with self.session.get(url, timeout=(15, 90), stream=True) as response:
            if response.status_code not in acceptable:
                response.raise_for_status()
                raise ValueError(f"Unexpected HTTP {response.status_code}: {url}")
            data = response.raw.read(decode_content=False)
            result = read_json_bytes(data)
            timestamp = datetime.now(timezone.utc).isoformat()
            entry = {"path": name, "url": url, "response_url": response.url, "sha256": sha(data),
                     "bytes": len(data), "retrieved_utc": timestamp,
                     "http_status": response.status_code,
                     "content_encoding": response.headers.get("Content-Encoding", "identity")}
        with path.open("xb") as stream:
            stream.write(data)
        self.files[name] = entry
        manifest = {"provider": "ChEMBL", "target": TARGET, "decision_sha256": FROZEN,
                    "files": list(self.files.values())}
        temp = self.path.with_suffix(".tmp")
        temp.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        temp.replace(self.path)
        print(f"Archived {name}: {len(data)} bytes", flush=True)
        return result

    def pages(self, url, key, prefix):
        rows = []
        total = None
        seen = set()
        n = 0
        while url:
            if url in seen:
                raise ValueError("Pagination loop")
            seen.add(url)
            name = f"{prefix}_{n:03d}.json"
            page = self.read(name, url)
            if total is None:
                total = page["page_meta"]["total_count"]
            if total != page["page_meta"]["total_count"]:
                raise ValueError(f"Pagination count changed for {prefix}")
            rows.extend((r, name) for r in page[key])
            next_url = page["page_meta"]["next"]
            url = urljoin(API, next_url) if next_url else None
            n += 1
        if len(rows) != total:
            raise ValueError(f"Expected {total} rows in {prefix}, got {len(rows)}")
        return rows


def achiral_parent(smiles):
    parent = standardize_smiles(smiles)
    if not parent:
        raise ValueError("Cannot standardize the ChEMBL/PubChem fallback structure")
    return Chem.MolToSmiles(Chem.MolFromSmiles(parent), isomericSmiles=False)


def acquire(archive):
    archive.read("api_status.json", API + "status.json")
    target = archive.read("target.json", API + "target/" + TARGET + ".json")
    if (target["target_chembl_id"] != TARGET or target["organism"] != "Homo sapiens"
            or "ferrochelatase" not in target["pref_name"].lower()
            or int(target["tax_id"]) != 9606 or [c["accession"] for c in target["target_components"]] != ["P22830"]):
        raise ValueError(f"Specified target has unexpected identity: {target['pref_name']} {target['organism']}")
    activities = archive.pages(API+"activity.json?target_chembl_id="+TARGET+"&limit=1000", "activities", "activity")
    if (len({r["activity_id"] for r, _ in activities}) != len(activities)
            or any(r["target_chembl_id"] != TARGET for r, _ in activities)):
        raise ValueError("Unexpected or duplicated activity")
    assays = archive.pages(API+"assay.json?target_chembl_id="+TARGET+"&limit=1000", "assays", "assay")
    by_assay = {r["assay_chembl_id"]: r for r, _ in assays}
    if not {r["assay_chembl_id"] for r, _ in activities} <= set(by_assay):
        raise ValueError("Missing assay metadata")
    missing_ids = sorted({r["molecule_chembl_id"] for r, _ in activities if not r["canonical_smiles"]})
    missing = {mid: archive.read("molecule_" + mid + ".json", API + "molecule/" + mid + ".json")
               for mid in missing_ids}
    resolved, resolution = {}, {}
    for mid in missing_ids:
        records = archive.pages(API + "compound_record.json?molecule_chembl_id=" + mid + "&limit=1000",
                                "compound_records", "records_" + mid)
        aliases = {r["compound_key"] for r, _ in records if r.get("compound_key")}
        props = {}
        primary = (missing[mid].get("molecule_structures") or {}).get("canonical_smiles")
        if primary:
            resolved[mid] = primary
            resolution[mid] = {"via": "ChEMBL molecule endpoint"}
            continue
        for alias in sorted(aliases):
            source_sid = re.fullmatch(r"SID(\d+)", alias)
            if source_sid:
                url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/substance/sid/" + source_sid[1] + "/cids/JSON"
            else:
                url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/" + quote(alias, safe="") + "/cids/JSON"
            obj = archive.read(f"xref_{mid}_{alias}.json", url, acceptable=(200, 404))
            cids = obj.get("IdentifierList", {}).get("CID", [])
            if cids:
                cid_list = ",".join(str(c) for c in sorted(cids))
                prop = archive.read("xref_" + mid + "_structures_" + cid_list + ".json",
                                    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/" + cid_list
                                    + "/property/CanonicalSMILES,IsomericSMILES,Title/JSON")
                for item in prop["PropertyTable"]["Properties"]:
                    props[item["CID"]] = item["SMILES"]
        # A name lookup can be ambiguous. Use it only when every returned structure
        # unifies to the same parent under the pre-existing connectivity definition.
        unique_parents = {achiral_parent(smiles) for smiles in props.values()}
        if len(unique_parents) == 1:
            resolved[mid] = props[min(props)]
        resolution[mid] = {"via": "ChEMBL compound records and PubChem identity/structure lookup",
                           "aliases": sorted(aliases), "cids": sorted(props),
                           "equivalent_achiral_parents": sorted(unique_parents),
                           "resolved": mid in resolved}
    return activities, by_assay, resolved, resolution


def normalize(activity, assay, name, resolved):
    mid = activity["molecule_chembl_id"]
    aid = activity["assay_chembl_id"]
    kind = activity["standard_type"]
    text = activity.get("standard_text_value") or activity.get("activity_comment") or ""
    # Only this archived assay explicitly measures human FECH inhibition. The
    # others measure protein binding/stabilization or the thermal positive control.
    if aid == "CHEMBL3987222":
        if (kind != "Inhibition" or assay["assay_organism"] != "Homo sapiens"
                or len(assay["assay_parameters"]) != 1
                or assay["assay_parameters"][0]["standard_type"] != "CONC"
                or assay["assay_parameters"][0]["standard_value"] != "10.0"
                or assay["assay_parameters"][0]["standard_units"] != "uM"):
            raise ValueError("Single-concentration FECH assay no longer matches its archived metadata")
        label = text.casefold().strip()
        grade = {"active": "B", "not active": "C", "inactive": "C"}.get(label, "U")
        outcome = f"Primary FECH inhibition at 10 uM: {text or 'no deposited call'}"
    else:
        grade = "U"
        outcome = f"{assay['description']} / {kind}: {text or 'reported quantitative value'}; no functional inhibition call"
    activity_id = activity["activity_id"]
    return {"record_id": f"ChEMBL:activity:{activity_id}", "matched_id": mid,
            "smiles": activity["canonical_smiles"] or resolved.get(mid, ""),
            "direct_grade": grade, "outcome": outcome,
            "value": activity["standard_value"] or "", "units": activity["standard_units"] or "",
            "relation": activity["standard_relation"] or "", "endpoint": kind,
            "source": API + f"activity/{activity_id}.json",
            "confirmatory_inactive": "0", "origin_file": (RAW / name).relative_to(ROOT).as_posix()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true", help="Fetch missing official ChEMBL responses")
    args = parser.parse_args()
    if sha((HERE/"decision_protocol.json").read_bytes()) != FROZEN:
        raise ValueError("Frozen decision protocol differs")
    if rdBase.rdkitVersion != "2026.03.6":
        raise ValueError("Use RDKit 2026.03.6 for the frozen parent definition")
    archive = Archive(args.download)
    activities, assays, resolved, resolution = acquire(archive)
    rows = [normalize(r, assays[r["assay_chembl_id"]], name, resolved) for r, name in activities]
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    temp = OUTPUT.with_suffix(".tmp")
    with temp.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(OUTPUT)
    manifest = {"status":"complete", "provider":"ChEMBL", "target":TARGET, "decision_sha256":FROZEN,
                "target_identity": {"name":"Ferrochelatase, mitochondrial", "tax_id":9606, "uniprot":"P22830"},
                "normalized_rows":len(rows), "normalized_sha256":sha(OUTPUT.read_bytes()),
                "normalized_compounds":len({row["matched_id"] for row in rows}),
                "assays_returned":len(assays), "assays_with_activity":len({r["assay_chembl_id"] for r,_ in activities}),
                "source_grade_counts":dict(sorted(Counter(row["direct_grade"] for row in rows).items())),
                "structure_resolution":resolution,
                "unmapped_record_ids":[row["record_id"] for row in rows if not row["smiles"]],
                "normalized_path":OUTPUT.relative_to(ROOT).as_posix(),
                "files":list(archive.files.values())}
    old = json.loads(archive.path.read_bytes())
    if old.get("status") == "complete" and old != manifest:
        raise ValueError("Derived ChEMBL summary differs from the verified snapshot")
    if old != manifest:
        tmp = archive.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        tmp.replace(archive.path)
    print(f'ChEMBL {len(rows)} activities, {manifest["source_grade_counts"]}, '
          f'{len(manifest["unmapped_record_ids"])} unresolved, {manifest["normalized_sha256"]}')


if __name__ == "__main__":
    main()
