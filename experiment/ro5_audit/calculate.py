"""Apply the W13 RDKit Lipinski rules to the frozen ChEMBL standardized parents."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import hashlib
from importlib.metadata import version
import io
import json
import math
import os
from pathlib import Path
import shutil
import tempfile

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski


OUT = Path(__file__).resolve().parent
LIB = OUT.parent / "full_library"
FIELDS = ["molecule_id", "mw_da", "logP", "hbd", "hba", "violation_count",
          "violated_rules", "ro5_status", "unassessable_reason"]
RULES = [("MW", 500), ("logP", 5), ("HBD", 5), ("HBA", 10)]


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def assess(row):
    molecule_id = row["molecule_id"]
    if not row["smiles"]:
        return [molecule_id, "", "", "", "", "", "", "unassessable", row["score_status"]]
    mol = Chem.MolFromSmiles(row["smiles"])
    if mol is None or not mol.GetNumAtoms():
        raise ValueError(f"Stored standardized SMILES cannot be read for {molecule_id}")
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    if not math.isfinite(mw) or not math.isfinite(logp):
        raise ValueError(f"Nonfinite descriptors for {molecule_id}")
    values = [mw, logp, hbd, hba]
    violations = [name for value, (name, limit) in zip(values, RULES) if value > limit]
    return [molecule_id, *values, len(violations), "|".join(violations),
            "pass" if len(violations) <= 1 else "exclude", ""]


def gzip_text(path):
    # Stable basenames and a fixed timestamp keep each compressed member reproducible.
    stream = gzip.GzipFile(filename=str(path), mode="wb", mtime=0, compresslevel=4)
    return io.TextIOWrapper(stream, encoding="utf-8", newline="")


def qualified(directory):
    selected_path = LIB / "selection" / "representatives.csv"
    source = LIB / "selection" / "qualified.csv.gz"
    with selected_path.open(encoding="utf-8", newline="") as handle:
        selected = [r["molecule_id"] for r in csv.DictReader(handle)]
    selected_rows = {}
    counts = Counter()
    with gzip.open(source, "rt", newline="", encoding="utf-8") as inp, gzip_text(directory / "qualified.csv.gz") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(FIELDS)
        for row in csv.DictReader(inp):
            values = assess(row)
            if not (math.isclose(values[1], float(row["mw_da"]), rel_tol=1e-12)
                    and math.isclose(values[2], float(row["logP"]), abs_tol=1e-10)):
                raise ValueError("Stored screening descriptors differ for " + row["molecule_id"])
            writer.writerow(values)
            counts[values[7]] += 1
            if row["molecule_id"] in selected:
                selected_rows[row["molecule_id"]] = values
    with (directory / "representatives.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(selected_rows[idx] for idx in selected)
    return counts


def shard(job):
    number, info, directory = job
    source = LIB / "results" / info["file"]
    if digest(source) != info["sha256"]:
        raise ValueError(f"Input digest mismatch for {source}")
    out = directory / f"part_{number:05}.gz"
    counts = Counter()
    with gzip.open(source, "rt", newline="", encoding="utf-8") as inp, gzip_text(out) as handle:
        writer = csv.writer(handle, lineterminator="\n")
        if number == 0:
            writer.writerow(FIELDS)
        for row in csv.DictReader(inp):
            values = assess(row)
            writer.writerow(values)
            counts[values[7], values[5], values[8]] += 1
    if sum(counts.values()) != info["rows"]:
        raise ValueError(f"Row count mismatch for {source}")
    return counts


def missing_ids(directory, source):
    filename = LIB / source["missing_id_file"]
    if digest(filename) != source["missing_id_file_sha256"]:
        raise ValueError("Missing-ID digest mismatch")
    n = 0
    with gzip.open(filename, "rt", newline="", encoding="utf-8") as inp, gzip_text(directory/"missing.gz") as out:
        writer = csv.writer(out, lineterminator="\n")
        for row in csv.DictReader(inp):
            writer.writerow([row["molecule_id"], "", "", "", "", "", "", "unassessable", "missing_canonical_smiles"])
            n += 1
    if n != source["ids_without_canonical_smiles"]:
        raise ValueError("Wrong number of IDs without canonical SMILES")
    return n


def run(workers, subset):
    manifest = json.loads((LIB/"results/score_manifest.json").read_text(encoding="utf-8"))
    source = json.loads((LIB/"source_manifest.json").read_text(encoding="utf-8"))
    rdkit_version = version("rdkit")
    if rdkit_version != manifest["signature"]["software_versions"]["rdkit"]:
        raise ValueError("Use the RDKit version in the original score manifest")
    with tempfile.TemporaryDirectory(dir=OUT) as dirname:
        directory = Path(dirname)
        counts = qualified(directory)
        for name in ("qualified.csv.gz", "representatives.csv"):
            (directory/name).replace(OUT/name)
        print("Qualified parents:", dict(counts), flush=True)
        if subset:
            return
        counts_full = Counter()
        shards = manifest["shards"]
        with ProcessPoolExecutor(max_workers=workers) as executor:
            jobs = [(i, entry, directory) for i, entry in enumerate(shards)]
            for i, report in enumerate(executor.map(shard, jobs), start=1):
                counts_full.update(report)
                if i % 25 == 0 or i == len(shards):
                    print(f"Ro5 shards {i}/{len(shards)}", flush=True)
        counts_full["unassessable", "", "missing_canonical_smiles"] = missing_ids(directory, source)
        if sum(counts_full.values()) != source["distinct_compound_ids"]:
            raise ValueError("Mismatch with ChEMBL release population")
        result = directory / "id_ro5.csv.gz"
        with result.open("wb") as dest:
            for part in [*sorted(directory.glob("part_*.gz")), directory/"missing.gz"]:
                with part.open("rb") as inp:
                    shutil.copyfileobj(inp, dest)
        with (directory/"counts.csv").open("w", encoding="utf-8", newline="") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(["ro5_status", "violation_count", "unassessable_reason", "release_ids"])
            for key, num in sorted(counts_full.items()):
                writer.writerow([*key, num])
        metadata = {
            "release": manifest["release"], "rdkit": rdkit_version,
            "calculation": "Descriptors.MolWt, Crippen.MolLogP, Lipinski.NumHDonors, Lipinski.NumHAcceptors on stored standardized parent SMILES",
            "strict_upper_bounds": dict(RULES), "maximum_retained_violations": 1,
            "input_score_manifest_sha256": digest(LIB/"results/score_manifest.json"),
            "id_inventory_sha256": source["inventory_sha256"],
            "qualified_parents": dict(counts),
            "id_ro5_sha256": digest(result),
        }
        (directory/"audit.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
        for name in ("id_ro5.csv.gz", "counts.csv", "audit.json"):
            (directory/name).replace(OUT/name)


def verify():
    """Reconcile every saved decision, ID and qualified-parent row against source records."""
    source = json.loads((LIB/"source_manifest.json").read_text(encoding="utf-8"))
    info = json.loads((OUT/"audit.json").read_text(encoding="utf-8"))
    ledger = OUT/"id_ro5.csv.gz"
    if (digest(ledger) != info["id_ro5_sha256"] or
            digest(LIB/"results/score_manifest.json") != info["input_score_manifest_sha256"]):
        raise ValueError("Data or input manifest has changed since this audit")
    with gzip.open(OUT/"qualified.csv.gz", "rt", newline="", encoding="utf-8") as handle:
        qualified_rows = {r[0]: r for r in list(csv.reader(handle))[1:]}
    n_qualified = len(qualified_rows)
    if n_qualified != sum(info["qualified_parents"].values()):
        raise ValueError("Qualified ID count mismatch")
    with gzip.open(LIB/"selection/qualified.csv.gz", "rt", newline="", encoding="utf-8") as handle:
        if set(qualified_rows) != {row["molecule_id"] for row in csv.DictReader(handle)}:
            raise ValueError("Qualified IDs differ from the original selection")
    with (OUT/"counts.csv").open(encoding="utf-8", newline="") as handle:
        expected = {(r["ro5_status"], r["violation_count"], r["unassessable_reason"]): int(r["release_ids"])
                    for r in csv.DictReader(handle)}
    inventory = bytearray(8_000_000)
    counts = Counter()
    with gzip.open(ledger, "rt", newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        if next(reader) != FIELDS:
            raise ValueError("Unexpected Ro5 ledger header")
        for row in reader:
            idx, mw, logp, hbd, hba, count, rules, status, reason = row
            if not idx.startswith("CHEMBL"):
                raise ValueError("Invalid ID: " + idx)
            number = int(idx[6:])
            if number >= len(inventory):
                inventory.extend(bytearray(number + 1 - len(inventory)))
            if inventory[number]:
                raise ValueError("Duplicate ID: " + idx)
            inventory[number] = 2 if reason == "missing_canonical_smiles" else 1
            if status == "unassessable":
                if not reason or any(row[1:7]):
                    raise ValueError("Invalid unassessable record: " + idx)
            else:
                values = [float(mw), float(logp), int(hbd), int(hba)]
                hits = [key for (key, upper), value in zip(RULES, values) if value > upper]
                expected_status = "pass" if len(hits) <= 1 else "exclude"
                if ("|".join(hits), str(len(hits)), expected_status, "") != (rules, count, status, reason):
                    raise ValueError("Invalid per-rule decision: " + idx)
            counts[status, count, reason] += 1
            if idx in qualified_rows and qualified_rows.pop(idx) != row:
                raise ValueError("Qualified and release records disagree: " + idx)
    if (counts != expected or qualified_rows or sum(counts.values()) != source["distinct_compound_ids"] or
            hashlib.sha256(inventory.rstrip(b"\0")).hexdigest() != source["inventory_sha256"]):
        raise ValueError("Saved rows fail population, summary or qualified subset reconciliation")
    print(f"Verified {sum(counts.values()):,} IDs and {n_qualified:,} qualified parent records.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=min(os.cpu_count() or 1, 12))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--qualified-only", action="store_true", help="Only calculate the existing qualified and representative tables")
    mode.add_argument("--verify", action="store_true", help="Check the saved release inventory, rules and qualified parents")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    if args.verify:
        verify()
    else:
        run(args.workers, args.qualified_only)
