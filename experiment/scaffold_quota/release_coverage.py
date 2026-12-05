"""Replay W13's activity-independent Ro5 then scaffold quota on all ChEMBL 37 IDs."""
import csv
import gzip
import hashlib
import io
import json
import sqlite3
import tempfile
from collections import Counter
from pathlib import Path


HERE = Path(__file__).resolve().parent
LIB = HERE.parent / "full_library"
RO5 = HERE.parent / "ro5_audit"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def check_digest(path, expected):
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
            raise ValueError(f"Checksum mismatch: {path}")


def load_eligible(db):
    audit = read_json(RO5 / "audit.json")
    manifest_path = LIB / "results/score_manifest.json"
    check_digest(manifest_path, audit["input_score_manifest_sha256"])
    manifest = read_json(manifest_path)
    inventory = read_json(LIB / "source_manifest.json")
    ledger = RO5 / "id_ro5.csv.gz"
    check_digest(ledger, audit["id_ro5_sha256"])
    check_digest(LIB / inventory["missing_id_file"], inventory["missing_id_file_sha256"])
    db.execute("CREATE TABLE eligible (id INTEGER PRIMARY KEY, scaffold TEXT NOT NULL, violations INTEGER NOT NULL)")
    counts = Counter()
    with gzip.open(ledger, "rt", newline="", encoding="utf-8") as stream:
        records = csv.DictReader(stream)
        for shard in manifest["shards"]:
            batch = []
            path = LIB / "results" / shard["file"]
            check_digest(path, shard["sha256"])
            with gzip.open(path, "rt", newline="", encoding="utf-8") as source:
                for row in csv.DictReader(source):
                    record = next(records)
                    if row["molecule_id"] != record["molecule_id"]:
                        raise ValueError(f"Ro5 and scaffold IDs differ at {row['molecule_id']}")
                    status = record["ro5_status"]
                    counts[status] += 1
                    if status == "pass":
                        scaffold = row["scaffold"]
                        violations = int(record["violation_count"])
                        if not scaffold or violations not in (0, 1):
                            raise ValueError(f"Invalid scaffold or Ro5 count for {row['molecule_id']}")
                        batch.append((int(row["molecule_id"][6:]), scaffold, violations))
            db.executemany("INSERT INTO eligible VALUES (?, ?, ?)", batch)
        with gzip.open(LIB / inventory["missing_id_file"], "rt", newline="", encoding="utf-8") as missing:
            for row, record in zip(csv.DictReader(missing), records, strict=True):
                if (row["molecule_id"] != record["molecule_id"] or record["ro5_status"] != "unassessable"
                        or record["unassessable_reason"] != "missing_canonical_smiles"):
                    raise ValueError("Missing structures differ between inventory and Ro5 ledger")
                counts["unassessable"] += 1
    if sum(counts.values()) != inventory["distinct_compound_ids"]:
        raise ValueError("Incomplete ChEMBL inventory")
    return counts


def main():
    with tempfile.TemporaryDirectory(dir=HERE) as directory:
        temp = Path(directory)
        db = sqlite3.connect(temp / "eligible.sqlite")
        with gzip.open(LIB / "selection/qualified.csv.gz", "rt", newline="", encoding="utf-8") as stream:
            parents = {int(row["molecule_id"][6:]): row for row in csv.DictReader(stream)}
        parent_ranks = {}
        try:
            counts = load_eligible(db)
            query = "SELECT id, scaffold, violations FROM eligible ORDER BY scaffold, violations, id"
            totals = Counter()
            prior = None
            with (temp / "release_scaffold_ranks.csv.gz").open("wb") as raw:
                with gzip.GzipFile(fileobj=raw, filename="", mode="wb", mtime=0, compresslevel=4) as compressed:
                    with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as stream:
                        writer = csv.writer(stream, lineterminator="\n")
                        writer.writerow(["molecule_id", "scaffold", "violation_count", "within_scaffold_rank"])
                        for idx, scaffold, violations in db.execute(query):
                            if scaffold != prior:
                                rank = 0
                                prior = scaffold
                                totals["groups"] += 1
                            rank += 1
                            totals["pass"] += 1
                            totals["cap2"] += int(rank <= 2)
                            totals["cap3"] += int(rank <= 3)
                            writer.writerow([f"CHEMBL{idx}", scaffold, violations, rank])
                            if idx in parents:
                                if parents[idx]["scaffold"] != scaffold:
                                    raise ValueError(f"Different scaffolds for qualified ID {idx}")
                                parent_ranks[idx] = rank
        finally:
            db.close()
        if totals["pass"] != counts["pass"]:
            raise ValueError("Ro5 pass rows do not match ranked IDs")
        with (temp / "release_coverage.csv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["stage", "molecule_ids", "scaffold_groups", "removed_from_ro5_pass"])
            writer.writerow(["all_release_ids", sum(counts.values()), "", ""])
            writer.writerow(["ro5_evaluated", counts["pass"] + counts["exclude"], "", ""])
            writer.writerow(["ro5_pass", counts["pass"], totals["groups"], 0])
            for cap in (2, 3):
                retained = totals[f"cap{cap}"]
                writer.writerow([f"ro5_pass_cap{cap}", retained, totals["groups"], counts["pass"] - retained])
        ordered = sorted(parents, key=lambda idx: int(parents[idx]["qualified_rank"]))
        with (temp / "release_qualified.csv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["molecule_id", "qualified_rank", "scaffold_rank_in_release_ro5_pass",
                             "release_cap2_pass", "release_cap3_pass"])
            for idx in ordered:
                rank = parent_ranks.get(idx)
                writer.writerow([parents[idx]["molecule_id"], parents[idx]["qualified_rank"], rank,
                                 rank is not None and rank <= 2, rank is not None and rank <= 3])
        with (temp / "release_qualified_counts.csv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["release_scaffold_cap", "qualified_parent_ids_retained", "qualified_scaffolds_retained",
                             "first_id", "second_id", "third_id"])
            for cap in (2, 3):
                kept = [parents[idx] for idx in ordered if idx in parent_ranks and parent_ranks[idx] <= cap]
                if len(kept) < 3:
                    raise ValueError("Fewer than three eligible candidates")
                writer.writerow([cap, len(kept), len({row["scaffold"] for row in kept}),
                                 *(row["molecule_id"] for row in kept[:3])])
        for name in ("release_scaffold_ranks.csv.gz", "release_coverage.csv", "release_qualified.csv",
                     "release_qualified_counts.csv"):
            (temp / name).replace(HERE / name)
        print(dict(counts), dict(totals))


if __name__ == "__main__":
    main()
