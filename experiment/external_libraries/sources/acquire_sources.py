"""Fetch the defined external cohorts and sample them before any model is run."""

import argparse
import csv
import gzip
import hashlib
import heapq
import io
import json
import os
import tempfile
import threading
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


ROOT = Path(__file__).resolve().parent
SEED = b"EPP-GlyT1-E2-external-2026-v1\0"
CAP = 10_000
COCONUT_URL = "https://coconut.s3.uni-jena.de/prod/downloads/2026-11/coconut_csv_lite-11-2026.zip"
COCONUT_SHA = "81f3edc1731f01da289fe6b84d162667863e331d52041a781565e1af2eb79939"
E10M_COMMIT = "2de2411827972efc34dcf397cecb17953d940ee2"
E10M_URL = f"https://media.githubusercontent.com/media/santiromoli/ml_score_benchmark_set/{E10M_COMMIT}/E10M_plants_docking.zip"
E10M_SHA = "f11852fc5904956acea0350a956a73e0d28ac3f8fb506d86dadb0e96459fe269"
E10M_COMPLETE_PREFIX = 5_354_410
E10M_OTHER_RECORDS = 2_352_097
ZINC_BASE = "https://cache.docking.org/2D/"
THREAD_STATE = threading.local()


@contextmanager
def task_lock(name):
    """Coordinate independent CLI jobs; the OS releases the lock on process exit."""
    namespace = hashlib.sha256(os.fsencode(ROOT)).hexdigest()[:16]
    path = Path(tempfile.gettempdir()) / f"epp-e2-{namespace}-{name}.lock"
    with path.open("a+b") as stream:
        if os.name == "nt":
            import msvcrt

            if not path.stat().st_size:
                stream.write(b"0")
                stream.flush()
            stream.seek(0)
            while True:
                try:
                    msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
                    break
                except PermissionError:
                    time.sleep(0.25)
        else:
            import fcntl

            fcntl.flock(stream.fileno(), fcntl.LOCK_EX)
        yield


def session():
    if not hasattr(THREAD_STATE, "session"):
        http = requests.Session()
        retry = Retry(total=4, backoff_factor=0.5, status_forcelist=[429, 500, 502, 503, 504])
        http.mount("https://", HTTPAdapter(max_retries=retry))
        THREAD_STATE.session = http
    return THREAD_STATE.session


def digest_file(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fetch(url, path, allow_missing=False):
    with session().get(url, stream=True, timeout=(15, 90)) as response:
        if response.status_code == 404 and allow_missing:
            return None
        response.raise_for_status()
        tmp = path.with_suffix(path.suffix + ".partial")
        with tmp.open("wb") as out:
            for block in response.iter_content(1024 * 1024):
                out.write(block)
        promised = response.headers.get("Content-Length")
        if promised and not response.headers.get("Content-Encoding") and tmp.stat().st_size != int(promised):
            raise ValueError(f"Truncated transfer: {url}")
        tmp.replace(path)
        return response.headers.get("Last-Modified", "")


class BottomSample:
    """Track distinct keys with the lowest fixed hash; independent of file order."""

    def __init__(self, source):
        self.prefix = SEED + source.encode("ascii") + b"\0"
        self.heap = []
        self.rows = {}
        self.read = 0
        self.missing = 0

    def add(self, key, name, smiles):
        self.read += 1
        if not key or not smiles:
            self.missing += 1
            return
        rank = int.from_bytes(hashlib.sha256(self.prefix + key.encode("utf-8")).digest(), "big")
        if len(self.heap) == CAP and rank > -self.heap[0][0]:
            return
        if key in self.rows:
            if self.rows[key][1] != smiles:
                raise ValueError(f"Conflicting structures for selected {key}")
            return
        if len(self.heap) == CAP:
            _, old = heapq.heappop(self.heap)
            del self.rows[old]
        self.rows[key] = (name, smiles)
        heapq.heappush(self.heap, (-rank, key))

    def write(self, path, expected=None):
        tmp = path.with_suffix(".tmp")
        with tmp.open("wb") as raw:
            with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
                with io.TextIOWrapper(gz, encoding="utf-8", newline="") as text:
                    writer = csv.writer(text, lineterminator="\n")
                    writer.writerow(["source_id", "name", "raw_smiles"])
                    for key, (name, smiles) in sorted(self.rows.items()):
                        writer.writerow([key, name, smiles])
        fingerprint = digest_file(tmp)
        if expected and fingerprint != expected:
            tmp.unlink()
            raise ValueError(f"Sample does not match the recorded snapshot: {path.name}")
        tmp.replace(path)
        return {
            "rows_read": self.read, "rows_missing_id_or_structure": self.missing,
            "sample_unique_source_ids": len(self.rows), "sample_file": path.name,
            "sample_sha256": fingerprint,
        }


def archive_cohort(source, cache, local, previous):
    csv.field_size_limit(32 * 1024 * 1024)
    coconut = source == "coconut"
    url = COCONUT_URL if coconut else E10M_URL
    size = 199108039 if coconut else 489822566
    expected = COCONUT_SHA if coconut else E10M_SHA
    archive = local or cache / url.rsplit("/", 1)[1]
    if not archive.exists():
        if local:
            raise FileNotFoundError(local)
        fetch(url, archive)
    fingerprint = digest_file(archive)
    if archive.stat().st_size != size or fingerprint != expected:
        raise ValueError(f"Archive does not match the recorded snapshot: {archive}")
    sample = BottomSample(source)
    with zipfile.ZipFile(archive) as bundle:
        member = "coconut_csv_lite-11-2026.csv" if coconut else "E10M_plants_docking.csv"
        with bundle.open(member) as file, io.TextIOWrapper(file, encoding="utf-8-sig", newline="") as text:
            reader = csv.reader(text)
            fields = next(reader)
            if coconut:
                id_idx, name_idx, smiles_idx = [fields.index(k) for k in ("identifier", "name", "canonical_smiles")]
                for row in reader:
                    sample.add(row[id_idx].strip(), row[name_idx].strip(), row[smiles_idx].strip())
            else:
                smiles_idx = fields.index("SMILES")
                for data_row, row in enumerate(reader, 1):
                    if data_row == E10M_COMPLETE_PREFIX + 1:
                        if len(row) != 9:
                            raise ValueError("Recorded E10M corrupted-block boundary has changed")
                        trailing = 0
                        for other in reader:
                            if len(other) != 3:
                                raise ValueError(f"Unexpected E10M trailing schema at line {reader.line_num}")
                            trailing += 1
                        if trailing != E10M_OTHER_RECORDS:
                            raise ValueError("Unexpected E10M trailing record count")
                        break
                    if len(row) != len(fields):
                        raise ValueError(f"Unexpected E10M row width at CSV line {reader.line_num}")
                    smiles = row[smiles_idx].strip()
                    if smiles:
                        key = "E10M-" + hashlib.sha256(smiles.encode("utf-8")).hexdigest()
                    else:
                        key = ""
                    sample.add(key, "", smiles)
                if sample.read != E10M_COMPLETE_PREFIX:
                    raise ValueError("Incomplete E10M structural block")
    details = {
        "archive_url": url, "archive_sha256": fingerprint,
        "archive_bytes": size, "archive_member": member,
    }
    if coconut:
        details.update({
            "cohort": "COCONUT natural products, November 2026 complete CSV Lite release",
            "source_page": "https://coconut.naturalproducts.net/download",
            "citation": "https://doi.org/10.1093/nar/gkae1063",
            "official_archive_etag": "ff30cff5276dfe8880fb3c8ce539b7ef-24",
            "terms": "CC0 as stated on the COCONUT download page.",
            "source_id": "Released CNP identifier, including the version suffix.",
            "structure_field": "canonical_smiles (as deposited, including stereochemical annotations)",
        })
    else:
        details.update({
            "cohort": "Verified contiguous structural block of the E10M public research subset of the January 2024 Enamine REAL Diversity Set",
            "source_page": f"https://github.com/santiromoli/ml_score_benchmark_set/tree/{E10M_COMMIT}",
            "methods": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12019444/",
            "citation": "https://doi.org/10.1021/acsomega.5c00829",
            "official_latest_subset_page": "https://enamine.net/compound-collections/real-compounds/real-database-subsets",
            "official_latest_download_status": "The advertised current 16.1M sample redirects to the supplier login page.",
            "source_frame": "Authors report a 48M REAL Diversity Set, filtered to about 19M by 180 < MW < 500, logP >= -4, and fewer than five chiral centers, then randomly subsampled to 10M. The published PLANTS payload changes schema mid-file. Our frame contains all 5,354,410 complete molecular records in its verified initial block, counted after the header; data row 5,354,411 (file line 5,354,412) is a hybrid record with the wrong column count. Selection uses the full deposited SMILES/CXSMILES field, with no docking score. The order and truncation of this public file can bias a comparison against the full E10M and supplier sets.",
            "artifact_data_rows_including_nonmolecular": E10M_COMPLETE_PREFIX + 1 + E10M_OTHER_RECORDS,
            "artifact_column_count_histogram": {"11": E10M_COMPLETE_PREFIX, "9": 1, "3": E10M_OTHER_RECORDS},
            "companion_file_audit": "The Vina ZIP at the same commit matches its published SHA-256 db61811c4ba85e3b86b75e42794880b5a2c89c89935812ef5a3cd92a864f6786. Only its first 163,823 data lines have the documented 11 fields and a nonempty text structure. Later sections contain 3-field records and non-UTF-8 bytes. None of its rows enter the sample.",
            "source_id": "E10M- followed by the full SHA-256 hex of the exact trimmed UTF-8 source SMILES. This is a local structure key; the release supplies no Enamine vendor identifiers or molecule names.",
            "terms": "Author-deposited data for the published benchmark, with public release linked by the article. No separate redistribution license is supplied by the repository. Retain the sample for local coursework and distribute citations, screening results and regeneration instructions. Do not infer current availability or vendor identifiers.",
        })
    details.update(sample.write(ROOT / f"{source}.csv.gz", previous.get("sample_sha256")))
    return details


def zinc_cohort(cache, expected_sample_sha):
    zinc_cache = cache / "zinc"
    zinc_cache.mkdir(exist_ok=True)
    codes = [a+b+"C"+s for a in "ABCDEFGHIJK" for b in "ABCDEFGHIJK" for s in "AB"]
    inventory_path = ROOT / "zinc_tranches.csv"
    previous = {}
    if inventory_path.exists():
        with inventory_path.open(encoding="utf-8", newline="") as f:
            previous = {row["code"]: row for row in csv.DictReader(f)}

    def retrieve(code):
        url = f"{ZINC_BASE}{code[:2]}/{code}.smi"
        path = zinc_cache / (code + ".smi")
        old = previous.get(code, {})
        if old.get("http_status") == "404":
            date = None
        elif path.exists() and digest_file(path) == old.get("sha256"):
            date = old["last_modified"]
        else:
            date = fetch(url, path, allow_missing=True)
        sha = digest_file(path) if date is not None else ""
        status = 404 if date is None else 200
        if code in previous and (str(status) != previous[code]["http_status"] or sha != previous[code]["sha256"]):
            raise ValueError(f"ZINC snapshot changed since recorded inventory: {code}")
        return dict(code=code, url=url, http_status=status, last_modified=date or "", sha256=sha,
                    bytes=path.stat().st_size if date is not None else 0, data_rows=0)

    with ThreadPoolExecutor(max_workers=4) as pool:
        inventory = list(pool.map(retrieve, codes))
    sample = BottomSample("zinc")
    seen = set()
    for item in inventory:
        if item["http_status"] == 404:
            continue
        with (zinc_cache / (item["code"] + ".smi")).open(encoding="utf-8-sig") as stream:
            if next(stream).split() != ["smiles", "zinc_id"]:
                raise ValueError(item["url"])
            for line in stream:
                if line.strip():
                    smiles, zid = line.split()
                    if not zid.isdecimal():
                        raise ValueError(f"Unexpected ZINC accession: {zid}")
                    source_id = f"ZINC{int(zid):012d}"
                    item["data_rows"] += 1
                    seen.add(source_id)
                    sample.add(source_id, "", smiles)
    tmp = inventory_path.with_suffix(".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, list(inventory[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(inventory)
    tmp.replace(inventory_path)
    found = [x for x in inventory if x["http_status"] == 200]
    return {
        "cohort": "ZINC20 2D static tranches, reactivity C and purchasability A or B",
        "source_page": ZINC_BASE, "inventory_file": inventory_path.name,
        "inventory_sha256": digest_file(inventory_path),
        "inventory_description": "All 121 indexed molecular-weight/logP bins (AA to KK); queried CA and CB within each. The source defines C in position 3 as clean (but PAINS ok), and A/B in position 4 as in stock. Other reactivity categories, availability through agents, make-on-demand, boutique and annotated/not-for-sale are outside this frame. Repeated accessions receive a single sampling key. Availability describes the timestamped export.",
        "queried_files": len(inventory), "files_found": len(found),
        "no_file_404": [x["code"] for x in inventory if x["http_status"] == 404],
        "unique_source_ids_in_frame": len(seen),
        "source_id": "ZINC plus zero-padded (12 digits) numeric zinc_id from the tranche.",
        "terms": "ZINC permits sharing search/screening results; redistribution of major portions requires the written permission specified at the source URL. This local comparison sample represents a small portion of ZINC.",
        **sample.write(ROOT / "zinc.csv.gz", expected_sample_sha),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", choices=["coconut", "enamine", "zinc"])
    parser.add_argument("--cache", type=Path, default=Path(tempfile.gettempdir()) / "epp-e2-source-cache")
    parser.add_argument("--local-archive", type=Path)
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    manifest = ROOT / "sources_manifest.json"
    info = json.loads(manifest.read_text(encoding="utf-8")) if manifest.exists() else {
        "sampling": "Retain up to 10,000 distinct source IDs per frame with lowest SHA-256 of UTF-8 bytes 'EPP-GlyT1-E2-external-2026-v1', NUL, lowercase source (coconut/enamine/zinc), NUL, source_id. No model output, activity, scaffold or descriptors enter selection. Input rows must have a source identifier and SMILES. Project standardization and connectivity deduplication follow sampling.",
        "sources": {},
    }
    with task_lock(args.source):
        if manifest.exists():
            info = json.loads(manifest.read_text(encoding="utf-8"))
        previous = info["sources"].get(args.source, {})
        if args.source == "zinc":
            result = zinc_cohort(args.cache, previous.get("sample_sha256"))
        else:
            result = archive_cohort(args.source, args.cache, args.local_archive, previous)
        result["retrieved_utc"] = previous.get("retrieved_utc") or datetime.now(timezone.utc).date().isoformat()
        with task_lock("manifest"):
            if manifest.exists():
                info = json.loads(manifest.read_text(encoding="utf-8"))
            info["sources"][args.source] = result
            tmp = manifest.with_suffix(".tmp")
            tmp.write_text(json.dumps(info, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
            os.replace(tmp, manifest)
    print(args.source, result["rows_read"], result["sample_unique_source_ids"], result["sample_sha256"])


if __name__ == "__main__":
    main()
