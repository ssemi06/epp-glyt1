"""Fetch every ID of the frozen ChEMBL 37 release and audit its structure inventory."""
import argparse
import concurrent.futures
import datetime
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
from urllib.parse import urlencode
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parent
BASE = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/"
API = "https://www.ebi.ac.uk/chembl/api/data/"
ARCHIVE = "chembl_37_chemreps.txt.gz"
MISSING = "missing_smiles_ids.csv.gz"
SHA256 = "ea6181ce8dc7af41974e35b92e1febb0c9dcbe2c62f7ccc4a5d983ac19f696e7"
EXPECTED = 2_921_148
SOURCE_SELECTION = {"molecule_structures__canonical_smiles__isnull": "true",
                    "only": "molecule_chembl_id", "order_by": "molecule_chembl_id"}


def checksum(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def get_json(url):
    curl = shutil.which("curl")
    if curl:
        result = subprocess.check_output([curl, "-fsSL", "--compressed", "--retry", "3",
                                          "--max-time", "150", url])
    else:
        with urlopen(url, timeout=150) as response:
            result = response.read()
    return json.loads(result)


def download_archive():
    path = ROOT / ARCHIVE
    expected = dict(line.split()[::-1] for line in (ROOT / "checksums.txt").read_text().splitlines()
                    if line.strip()).get(ARCHIVE)
    if expected != SHA256:
        raise ValueError("Unexpected official checksum for ChEMBL 37")
    if path.is_file():
        if checksum(path) != expected:
            raise ValueError("Existing release archive failed SHA-256")
        return
    url = BASE + ARCHIVE
    with urlopen(Request(url, method="HEAD"), timeout=60) as response:
        size = int(response.headers["Content-Length"])
    chunk_size = 4 * 1024 * 1024
    segments = ROOT / (ARCHIVE + ".parts")
    segments.mkdir(exist_ok=True)

    def obtain(number):
        start = number * chunk_size
        end = min(start + chunk_size, size) - 1
        final = segments / f"{number:04d}"
        if final.is_file() and final.stat().st_size == end - start + 1:
            return final
        partial = final.with_suffix(".tmp")
        curl = shutil.which("curl")
        if curl:
            code = subprocess.check_output([curl, "-fsSL", "--retry", "3", "--max-time", "180",
                                           "--range", f"{start}-{end}", "-o", str(partial),
                                           "-w", "%{http_code}", url])
            if code != b"206":
                raise ValueError(f"HTTP range not supported for segment {number}")
        else:
            with urlopen(Request(url, headers={"Range": f"bytes={start}-{end}"}), timeout=180) as src:
                if src.status != 206:
                    raise ValueError(f"HTTP range not supported for segment {number}")
                with partial.open("wb") as out:
                    shutil.copyfileobj(src, out)
        if partial.stat().st_size != end - start + 1:
            raise IOError(f"Unexpected byte count for segment {number}")
        partial.replace(final)
        return final

    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as pool:
        parts = list(pool.map(obtain, range((size + chunk_size - 1) // chunk_size)))
    assembled = ROOT / (ARCHIVE + ".assembling")
    with assembled.open("wb") as handle:
        for part in parts:
            with part.open("rb") as source:
                shutil.copyfileobj(source, handle)
    if checksum(assembled) != expected:
        raise ValueError("Assembled file differs from the official release checksum")
    assembled.replace(path)
    for part in parts:
        part.unlink()
    segments.rmdir()
    print(f"Verified {ARCHIVE} ({size:,} bytes)", flush=True)


def missing_ids():
    status_url = API + "status.json"
    before = get_json(status_url)
    if before["chembl_db_version"] != "ChEMBL_37" or before["disinct_compounds"] != EXPECTED:
        raise ValueError("Live ChEMBL no longer matches release 37. Use the committed missing-ID snapshot.")
    page_size = 1000

    def page(offset):
        url = API + "molecule.json?" + urlencode(dict(SOURCE_SELECTION, limit=page_size, offset=offset))
        data = get_json(url)
        return data, url

    first, url = page(0)
    total = first["page_meta"]["total_count"]
    rows = first["molecules"]
    urls = [url]
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
        for data, url in pool.map(page, range(page_size, total, page_size)):
            if data["page_meta"]["total_count"] != total:
                raise ValueError("Missing-SMILES count changed during retrieval")
            rows.extend(data["molecules"])
            urls.append(url)
    ids = sorted({r["molecule_chembl_id"] for r in rows}, key=lambda s: int(s.removeprefix("CHEMBL")))
    if len(rows) != total or len(ids) != total or before != get_json(status_url):
        raise ValueError("Missing-ID query changed, duplicated an ID or is incomplete")
    contents = ("molecule_id\n" + "".join(s + "\n" for s in ids)).encode("ascii")
    (ROOT / MISSING).write_bytes(gzip.compress(contents, compresslevel=9, mtime=0))
    provenance = {"release_status": before, "status_url": status_url, "page_urls": urls,
                  "retrieved_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
                  "records": total, "sha256": checksum(ROOT / MISSING)}
    (ROOT / "missing_smiles_source.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print(f"Verified {len(ids):,} distinct ChEMBL IDs without canonical SMILES", flush=True)


def audit():
    manifest = json.loads((ROOT / "missing_smiles_source.json").read_text(encoding="utf-8"))
    if checksum(ROOT / MISSING) != manifest["sha256"] or checksum(ROOT / ARCHIVE) != SHA256:
        raise ValueError("Raw file checksum failure")
    seen = bytearray(8_000_000)

    def register(identifier, value):
        if not identifier.startswith(b"CHEMBL") or not identifier[6:].isdigit():
            raise ValueError(f"Unexpected ChEMBL ID {identifier!r}")
        numeric = int(identifier[6:])
        if numeric >= len(seen):
            seen.extend(bytearray(numeric + 1 - len(seen)))
        if seen[numeric]:
            raise ValueError(f"Duplicate ChEMBL ID or overlap with the missing-SMILES inventory: {identifier!r}")
        seen[numeric] = value

    structured = 0
    with gzip.open(ROOT / ARCHIVE, "rb") as handle:
        if handle.readline().rstrip().split(b"\t") != [b"chembl_id", b"canonical_smiles", b"standard_inchi", b"standard_inchi_key"]:
            raise ValueError("Unexpected ChEMBL chemreps schema")
        for line in handle:
            identifier, smiles, _, _ = line.rstrip(b"\r\n").split(b"\t")
            if not smiles:
                raise ValueError(f"Missing canonical SMILES inside chemreps: {identifier!r}")
            register(identifier, 1)
            structured += 1
    missing_count = 0
    with gzip.open(ROOT / MISSING, "rb") as handle:
        if handle.readline().strip() != b"molecule_id":
            raise ValueError("Unexpected missing-ID schema")
        for line in handle:
            register(line.strip(), 2)
            missing_count += 1
    if structured + missing_count != EXPECTED or missing_count != manifest["records"]:
        raise ValueError(f"Reconciled {structured + missing_count:,} of {EXPECTED:,} source IDs "
                         f"({structured:,} structured, {missing_count:,} missing)")
    result = {"release": "ChEMBL_37", "expected_compound_ids": EXPECTED,
              "distinct_compound_ids": structured + missing_count, "ids_with_canonical_smiles": structured,
              "ids_without_canonical_smiles": missing_count, "duplicate_ids": 0, "source_overlap": 0,
              "structure_archive": {"file": ARCHIVE, "url": BASE + ARCHIVE, "sha256": SHA256,
                                    "size_bytes": (ROOT / ARCHIVE).stat().st_size},
              "official_checksums_url": BASE + "checksums.txt",
              "release_notes_url": BASE + "chembl_37_release_notes.txt", "missing_id_file": MISSING,
              "missing_id_file_sha256": manifest["sha256"],
              "inventory_sha256": hashlib.sha256(seen.rstrip(b"\0")).hexdigest(),
              "inventory_hash_format": "One byte per numeric ChEMBL ID, from numeric ID 0 to the largest ID: "
                                       "0 absent, 1 has canonical SMILES, 2 missing canonical SMILES.",
              "data_license": "ChEMBL, EMBL-EBI, CC BY-SA 3.0"}
    (ROOT / "source_manifest.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", nargs="?", default="all", choices=("all", "archive", "missing", "audit"))
    args = parser.parse_args()
    if args.stage in ("all", "archive"):
        download_archive()
    if args.stage == "missing" or (args.stage == "all" and not (ROOT / MISSING).exists()):
        missing_ids()
    if args.stage in ("all", "audit"):
        audit()


if __name__ == "__main__":
    main()
