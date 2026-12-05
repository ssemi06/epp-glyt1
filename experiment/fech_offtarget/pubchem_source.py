"""Fetch or replay PubChem AID 1671448 and export its deposited single-point evidence."""

import argparse
import csv
import hashlib
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
import time

import requests
from rdkit import Chem


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SOURCE = HERE / "source/pubchem"
MANIFEST = SOURCE / "manifest.json"
OUTPUT = REPO / ".work/fech_offtarget/pubchem.csv"
FREEZE_HASH = "ff05b58bceebf2ecf8a2c2d24f253d63fb173db873329586c5381ce1606b5570"
BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
AID = 1671448
ASSAY = f"{BASE}/assay/aid/{AID}"
ROWS_PER_REQUEST = 5000  # PUG limits one assay record response to 10,000 SIDs.
COLUMNS = ("record_id", "matched_id", "smiles", "direct_grade", "outcome", "value",
           "units", "relation", "endpoint", "source", "confirmatory_inactive", "origin_file")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def write_json(path, value):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def retrieve(session, path, url, files, form=None, request_note=None):
    """Preserve the successful HTTP entity bytes before reading JSON or CSV from disk."""
    method = "POST" if form else "GET"
    for attempt in range(5):
        try:
            with session.request(method, url, data=form, stream=True, timeout=(15, 90)) as response:
                response.raise_for_status()
                encoding = response.headers.get("Content-Encoding", "identity")
                if encoding.lower() != "identity":
                    raise ValueError(f"Archive expected identity encoding for {url}, got {encoding}")
                original = response.raw.read(decode_content=False)
                when = datetime.now(timezone.utc).isoformat()
                final_url = response.url
                request_body = response.request.body or b""
                if isinstance(request_body, str):
                    request_body = request_body.encode("ascii")
            break
        except (requests.RequestException, OSError):
            if attempt == 4:
                raise
            time.sleep(2 ** attempt)
    target = SOURCE / path
    if target.exists() and target.read_bytes() != original:
        raise ValueError(f"Raw archive already contains different bytes for {path}.")
    if not target.exists():
        tmp = target.with_suffix(target.suffix + ".tmp")
        tmp.write_bytes(original)
        tmp.replace(target)
    info = dict(path=path, url=final_url, method=method, sha256=digest(original),
                bytes=len(original), retrieved_utc=when, content_encoding=encoding)
    if form:
        info.update(form_field=next(iter(form)), request_body_sha256=digest(request_body),
                    request_reconstruction=request_note)
    files.append(info)
    return original


def load_sids():
    sids = (SOURCE / "tested_sids.txt").read_text(encoding="ascii").splitlines()
    if not sids or len(set(sids)) != len(sids) or not all(s.isdecimal() for s in sids):
        raise ValueError("Expected one unique numeric SID per deposited substance.")
    return sids


def parse_batches(files):
    rows = []
    sids = load_sids()
    for item in files:
        if not item["path"].startswith("assay_rows_"):
            continue
        path = SOURCE / item["path"]
        span = item["request_reconstruction"]["index_range_0based_halfopen"]
        with path.open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.DictReader(stream)
            batch = [row for row in reader if row["PUBCHEM_RESULT_TAG"].isdigit()]
        if set(r["PUBCHEM_SID"] for r in batch) != set(sids[slice(*span)]) or len(batch) != span[1] - span[0]:
            raise ValueError(f"PubChem did not return exactly the requested SIDs in {path.name}.")
        rows.extend((r, path) for r in batch)
    if len(rows) != len(sids) or {r["PUBCHEM_SID"] for r, _ in rows} != set(sids):
        raise ValueError("Missing or duplicate rows across the deposited assay.")
    return rows


def load_assay():
    desc = json.loads((SOURCE / "description.json").read_bytes())["PC_AssayContainer"][0]["assay"]["descr"]
    summary = json.loads((SOURCE / "summary.json").read_bytes())["AssaySummaries"]["AssaySummary"][0]
    full_text = " ".join(desc["description"] + desc["protocol"]).lower()
    if (desc["aid"]["id"] != AID or summary["AID"] != AID
            or not all(s in full_text for s in ("purified human fech", "1 concentration (10microm)", "3 sd"))
            or len(desc["results"]) != 1):
        raise ValueError("Expected the deposited single-point human FECH assay and hit-rule field.")
    return summary, desc["results"][0]["name"]


def valid_smiles(value):
    return bool(value) and Chem.MolFromSmiles(value) is not None


def acquire():
    SOURCE.mkdir(parents=True, exist_ok=True)
    files = []
    with requests.Session() as session:
        session.headers.update({"Accept-Encoding": "identity", "User-Agent": "GlyT1-FECH-evidence/1.0"})
        for name, endpoint in (("description.json", "description/JSON"), ("summary.json", "summary/JSON"),
                               ("tested_sids.txt", "sids/TXT")):
            retrieve(session, name, f"{ASSAY}/{endpoint}", files)
        sids = load_sids()
        for start in range(0, len(sids), ROWS_PER_REQUEST):
            end = min(start + ROWS_PER_REQUEST, len(sids))
            note = {"input": "tested_sids.txt", "index_range_0based_halfopen": [start, end],
                    "encoding": "application/x-www-form-urlencoded; comma-separated SID list"}
            retrieve(session, f"assay_rows_{start + 1:05d}_{end:05d}.csv", f"{ASSAY}/CSV", files,
                     {"sid": ",".join(sids[start:end])}, note)
        rows = parse_batches(files)
        missing = sorted({int(r["PUBCHEM_CID"]) for r, _ in rows
                          if not valid_smiles(r["PUBCHEM_EXT_DATASOURCE_SMILES"]) and r["PUBCHEM_CID"]})
        for start in range(0, len(missing), 100):
            chunk = missing[start:start+100]
            ids = ",".join(map(str, chunk))
            retrieve(session, f"fallback_cid_{start + 1:05d}.csv",
                     f"{BASE}/compound/cid/{ids}/property/SMILES/CSV", files)
    return files


def normalize(files):
    summary, endpoint = load_assay()
    for item in files:
        raw = (SOURCE / item["path"]).read_bytes()
        if len(raw) != item["bytes"] or digest(raw) != item["sha256"]:
            raise ValueError(f"Raw byte checksum mismatch for {item['path']}.")
    rows = parse_batches(files)
    fallback = {}
    for item in files:
        if item["path"].startswith("fallback_cid_"):
            with (SOURCE / item["path"]).open(encoding="utf-8-sig", newline="") as handle:
                fallback.update({r["CID"]: r["SMILES"] for r in csv.DictReader(handle)})
    counts = Counter()
    no_structure = []
    fallback_sids = []
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    tmp = OUTPUT.with_suffix(".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        for raw, path in rows:
            sid, cid = raw["PUBCHEM_SID"], raw["PUBCHEM_CID"]
            outcome = raw["PUBCHEM_ACTIVITY_OUTCOME"]
            result = raw[endpoint]
            grade = {"Active": "B", "Inactive": "C"}.get(outcome, "U")
            if grade in {"B", "C"} and result.upper() != ("TRUE" if grade == "B" else "FALSE"):
                raise ValueError(f"Official outcome and threshold flag disagree for SID {sid}.")
            smiles = raw["PUBCHEM_EXT_DATASOURCE_SMILES"]
            if not valid_smiles(smiles):
                smiles = fallback.get(cid, "")
                if valid_smiles(smiles):
                    fallback_sids.append(sid)
                else:
                    smiles = ""
                    no_structure.append(sid)
            counts[outcome] += 1
            writer.writerow(dict(record_id=f"PubChem:AID{AID}:SID{sid}", matched_id=f"CID:{cid}" if cid else f"SID:{sid}",
                                 smiles=smiles, direct_grade=grade, outcome=outcome, value=result,
                                 units="", relation="", endpoint="primary human FECH inhibition at 10 uM: deposited 3-SD hit flag",
                                 source=f"PubChem AID {AID}", confirmatory_inactive="0", origin_file=path.relative_to(REPO).as_posix()))
    if (len(rows) != summary["SIDCountAll"]
            or len({r["PUBCHEM_CID"] for r, _ in rows if r["PUBCHEM_CID"]}) != summary["CIDCountAll"]
            or any(counts.get(k, 0) != summary[f"SIDCount{k}"]
                   for k in ("Active", "Inactive", "Inconclusive", "Probe", "Unspecified"))):
        raise ValueError("Per-outcome, SID or CID totals differ from the official assay summary.")
    tmp.replace(OUTPUT)
    return dict(status="complete", aid=AID, protocol_sha256=FREEZE_HASH, files=files,
                normalized_sha256=digest(OUTPUT.read_bytes()), normalized_rows=len(rows),
                outcome_counts=dict(counts), unique_sids=len(rows), unique_cids=summary["CIDCountAll"],
                unresolved_structure_sids=no_structure, fallback_structure_sids=fallback_sids,
                source_structure_field="PUBCHEM_EXT_DATASOURCE_SMILES from the measured/deposited substance. "
                                       "Use the matched PubChem CID structure only if that field cannot be parsed.",
                test_concentration_uM=10, endpoint_value="Deposited TRUE/FALSE primary inhibition hit flag; "
                                                          "no concentration-response potency in this AID.")


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--offline", action="store_true", help="Require previously archived, checksum-verified sources.")
    args = arg.parse_args()
    if digest((HERE / "decision_protocol.json").read_bytes()) != FREEZE_HASH:
        raise ValueError("Decision protocol checksum changed.")
    previous = json.loads(MANIFEST.read_text(encoding="utf-8")) if MANIFEST.is_file() else None
    if args.offline and not previous:
        raise FileNotFoundError("PubChem source manifest is missing.")
    output = normalize(previous["files"] if previous else acquire())
    if previous:
        if previous != output:
            raise ValueError("Replayed PubChem evidence differs from its archived manifest.")
    else:
        write_json(MANIFEST, output)
    print(f"{output['normalized_rows']} PubChem rows: {output['outcome_counts']}; "
          f"unresolved structures: {len(output['unresolved_structure_sids'])}")


if __name__ == "__main__":
    main()
