"""Evaluate the four frozen gates for every external parent, with one checkpoint per RF shard."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import sqlite3
import sys
import time
import zlib
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
FULL = EXP / "full_library"
SELECTION = FULL / "selection"
RESULTS = FULL / "results"
sys.path.insert(0, str(EXP))
from screen import RULE, descriptors
from rdkit.Chem import Descriptors, rdMolDescriptors

EXTERNAL = {"failed_predicted_activity", "failed_bitopertin_dissimilarity", "failed_nearest_train_support",
            "failed_physicochemical", "lower_ranked_same_scaffold", "below_representative_cap", "selected"}
OUTSIDE = 255
CACHE = HERE / "parent_gates.sqlite"
MEMBERS = None
REFERENCE_SCAFFOLD = None


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def metadata():
    paths = [SELECTION / "id_decisions.csv.gz", SELECTION / "selection_audit.json",
             RESULTS / "score_manifest.json", EXP / "screening/protocol.json", EXP / "screening/reference.csv",
             EXP / "screen.py", HERE / "gate_cache.py"]
    return {"sha256": {p.relative_to(EXP).as_posix(): sha(p) for p in paths}, "rdkit": rdBase.rdkitVersion}


def membership():
    flags = bytearray(8_000_000)
    counts = Counter()
    with gzip.open(SELECTION / "id_decisions.csv.gz", "rt", newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        assert next(reader) == ["molecule_id", "decision", "failed_property_rules"]
        for name, disposition, _ in reader:
            idx = int(name[6:])
            if idx >= len(flags):
                flags.extend(bytes(idx + 1 - len(flags)))
            if flags[idx]:
                raise ValueError(f"Repeated ID in frozen release decisions: {name}")
            flags[idx] = 1 if disposition in EXTERNAL else 2
            counts[disposition] += 1
    with (SELECTION / "decision_counts.csv").open(newline="", encoding="utf-8") as f:
        expected = {r["decision"]: int(r["id_count"]) for r in csv.DictReader(f)}
    if counts != expected or sum(counts[k] for k in EXTERNAL) != 2595427 or sum(counts.values()) != 2921148:
        raise ValueError("Frozen decision counts changed")
    return bytes(flags)


def init(members, reference):
    global MEMBERS, REFERENCE_SCAFFOLD
    MEMBERS, REFERENCE_SCAFFOLD = members, reference


def property_gate(smi):
    # Any single out-of-range value is sufficient to fail. Reuse the full original
    # descriptor implementation for the remaining bounds, including its ESOL fit.
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        raise ValueError("Ungraphable external parent")
    if Descriptors.MolWt(mol) > RULE["max_mw_da"] or rdMolDescriptors.CalcTPSA(mol) > RULE["max_tpsa_A2"]:
        return False
    d = descriptors(mol)
    if not all(math.isfinite(v) for v in d.values()):
        raise ValueError("Nonfinite property")
    return (RULE["min_logP"] <= d["logP"] <= RULE["max_logP"]
            and d["esol_logS"] >= RULE["min_esol_logS_mol_L"])


def compute(record):
    started = time.perf_counter()
    path = RESULTS / record["file"]
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != record["sha256"]:
        raise ValueError(f"Score archive checksum mismatch: {path.name}")
    flags = bytearray()
    failures = 0
    reader = csv.DictReader(io.StringIO(gzip.decompress(data).decode("utf-8"), newline=""))
    for row in reader:
        idx = int(row["molecule_id"][6:])
        if MEMBERS[idx] != 1:
            flags.append(OUTSIDE)
            continue
        if row["score_status"] != "scored" or row["chemical_scope"] != "in_scope":
            raise ValueError("External selection includes a disallowed score row")
        active = float(row["predicted_pIC50"]) >= RULE["min_predicted_pIC50"]
        ref = (float(row["bitopertin_similarity"]) <= RULE["max_bitopertin_similarity"]
               and row["scaffold"] != REFERENCE_SCAFFOLD)
        support = float(row["nearest_train_similarity"]) >= RULE["min_nearest_train_similarity"]
        try:
            prop = property_gate(row["smiles"])
        except (ValueError, RuntimeError, OverflowError):
            failures += 1
            prop = False
        flags.append(int(active) | (int(ref) << 1) | (int(support) << 2) | (int(prop) << 3))
    if len(flags) != record["rows"]:
        raise ValueError("Wrong number of RF score rows")
    return (path.name, record["sha256"], hashlib.sha256(flags).hexdigest(), len(flags),
            len(flags) - flags.count(OUTSIDE), failures, round(time.perf_counter() - started, 4),
            zlib.compress(flags, level=6))


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--workers", type=int, default=8)
    args = arg.parse_args()
    records = json.loads((RESULTS / "score_manifest.json").read_text(encoding="utf-8"))["shards"]
    source_signature = json.dumps(metadata(), sort_keys=True)
    with sqlite3.connect(CACHE) as db:
        db.execute("create table if not exists meta (signature text primary key)")
        db.execute("""create table if not exists shards (name text primary key, score_sha text,
                   gate_sha text, rows integer, parents integer, errors integer, seconds real, flags blob)""")
        if not db.execute("select count(*) from meta").fetchone()[0]:
            db.execute("insert into meta values(?)", (source_signature,))
        if db.execute("select signature from meta").fetchone()[0] != source_signature:
            raise ValueError("Cached gate results belong to a different source signature")
        db.commit()
        completed = {}
        for name, score_sha, gate_sha, blob in db.execute("select name,score_sha,gate_sha,flags from shards"):
            if hashlib.sha256(zlib.decompress(blob)).hexdigest() != gate_sha:
                raise ValueError(f"Corrupt gate checkpoint: {name}")
            completed[name] = score_sha
        if any(completed[r["file"]] != r["sha256"] for r in records if r["file"] in completed):
            raise ValueError("Archived shard signature changed")
        todo = [r for r in records if r["file"] not in completed]
        if todo:
            with (EXP / "screening/reference.csv").open(encoding="utf-8", newline="") as h:
                reference = next(csv.DictReader(h))["scaffold"]
            members = membership()
            start = time.perf_counter()
            with ProcessPoolExecutor(max_workers=args.workers, initializer=init, initargs=(members, reference)) as pool:
                jobs = [pool.submit(compute, record) for record in todo]
                for n, job in enumerate(as_completed(jobs), 1):
                    with db:
                        db.execute("insert into shards values(?,?,?,?,?,?,?,?)", job.result())
                    if n == 1 or n % 20 == 0 or n == len(todo):
                        print(f"{n+len(completed)}/{len(records)} RF shards, {time.perf_counter()-start:.1f}s", flush=True)
        total = db.execute("select count(*),sum(rows),sum(parents),sum(errors) from shards").fetchone()
        if total[:3] != (len(records), 2897819, 2595427):
            raise ValueError(f"Gate coverage mismatch: {total}")
        print(f"Verified {total[1]:,} structured rows, {total[2]:,} external parents, {total[3]} descriptor errors.")


if __name__ == "__main__":
    main()
