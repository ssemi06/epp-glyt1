"""Rebuild the ChEMBL 37 funnel from the per-ID selection ledger and paired score shards."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import tempfile
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SELECTION = ROOT / "selection"
OUTPUT = SELECTION / "screening_funnel.csv"

# Each ID belongs to all stages up to and including its last retained stage.
# Ranks and parents are represented by one surviving source ID after deduplication.
STAGES = [
    ("all_release_ids", "molecule_id", ["missing_canonical_smiles"]),
    ("with_canonical_smiles", "molecule_id", ["unscorable"]),
    ("both_models_scored", "molecule_id", ["bitopertin_reference", "known_human_GlyT1_record"]),
    ("external_after_reference_and_known_GlyT1", "molecule_id", ["inorganic_or_unsupported_element", "outside_heavy_atom_range"]),
    ("eligible_chemical_scope", "molecule_id", ["duplicate_parent_connectivity"]),
    ("unique_external_parents", "unique_parent", ["failed_predicted_activity"]),
    ("predicted_activity", "unique_parent", ["failed_bitopertin_dissimilarity"]),
    ("bitopertin_dissimilarity", "unique_parent", ["failed_nearest_train_support"]),
    ("nearest_train_support", "unique_parent", ["failed_physicochemical"]),
    ("physicochemical", "unique_parent", ["lower_ranked_same_scaffold"]),
    ("scaffold_representative", "scaffold_group", ["below_representative_cap"]),
    ("top_representatives", "unique_parent", ["selected"]),
]
FIELDS = ["order", "stage", "unit", "count", "unique_parents", "scaffold_groups",
          "scaffold_groups_absent_from_train", "acyclic_records"]


def load_json(path):
    return json.loads(path.read_bytes())


def load_ledger(source):
    last_stage = {reason: level for level, (_, _, reasons) in enumerate(STAGES, 1) for reason in reasons}
    levels = bytearray()
    totals = Counter()
    selected = set()
    with gzip.open(SELECTION / "id_decisions.csv.gz", "rt", encoding="utf-8", newline="") as stream:
        entries = csv.reader(stream)
        if next(entries)[:2] != ["molecule_id", "decision"]:
            raise ValueError("Unexpected selection ledger columns")
        for molecule_id, reason, _ in entries:
            index = int(molecule_id.removeprefix("CHEMBL"))
            if index >= len(levels):
                levels.extend(bytes(index + 1 - len(levels)))
            if levels[index]:
                raise ValueError(f"Duplicate selection decision for {molecule_id}")
            level = last_stage["unscorable" if reason.startswith("unscorable_") else reason]
            levels[index] = level
            totals[level] += 1
            if reason == "selected":
                selected.add(molecule_id)
    # Source inventory convention: 0 absent, 1 canonical SMILES available, 2 missing.
    inventory = levels.translate(bytes([0, 2] + [1] * 254))
    if hashlib.sha256(inventory).hexdigest() != source["inventory_sha256"]:
        raise ValueError("Selection ledger does not match the official release ID inventory")
    return levels, totals, selected


def read_shard(folder, record):
    raw = (ROOT / folder / record["file"]).read_bytes()
    if hashlib.sha256(raw).hexdigest() != record["sha256"]:
        raise ValueError(f"Checksum mismatch for {record['file']}")
    return csv.reader(io.StringIO(gzip.decompress(raw).decode("utf-8"), newline=""))


def count_structure_coverage(levels):
    rf = load_json(ROOT / "results/score_manifest.json")
    deep = load_json(ROOT / "chemprop_results/chemprop_manifest.json")
    # A structure may appear under many IDs. Its furthest surviving ID uniquely determines
    # every nested stage in which that parent connectivity or scaffold is represented.
    parents, scaffolds = {}, {}
    acyclic = Counter()
    for r, c in zip(rf["shards"], deep["shards"], strict=True):
        if c["signature"]["source_sha256"] != r["sha256"] or c["rows"] != r["rows"]:
            raise ValueError(f"Model score shards do not correspond: {r['file']}")
        forest, graph = read_shard("results", r), read_shard("chemprop_results", c)
        header = next(forest)
        ident, conn, scaf, status, value = [header.index(key) for key in
            ("molecule_id", "connectivity", "scaffold", "score_status", "predicted_pIC50")]
        if next(graph) != ["molecule_id", "chemprop_pIC50", "chemprop_status"]:
            raise ValueError("Unexpected Chemprop score columns")
        rows = 0
        for row, (key, cp_score, cp_status) in zip(forest, graph, strict=True):
            rows += 1
            idx = int(key.removeprefix("CHEMBL"))
            level = levels[idx]
            if row[ident] != key or level < 2:
                raise ValueError(f"Missing, misaligned or duplicated score row: {key}")
            levels[idx] = 0
            scoreable = level >= 3
            if (row[status] == "scored") != scoreable or (cp_status == "scored") != scoreable:
                raise ValueError(f"Models and ledger disagree on score availability: {key}")
            if not scoreable:
                continue
            if not math.isfinite(float(row[value])) or not math.isfinite(float(cp_score)):
                raise ValueError(f"Missing or nonfinite model prediction for {key}")
            parent, scaffold = row[conn], row[scaf]
            if not parent or not scaffold:
                raise ValueError(f"Missing structural annotation for a scored ID: {key}")
            if level > parents.get(parent, 0):
                parents[parent] = level
            if level > scaffolds.get(scaffold, 0):
                scaffolds[scaffold] = level
            if scaffold == "ACYCLIC":
                acyclic[level] += 1
        if rows != r["rows"]:
            raise ValueError(f"Wrong row count in {r['file']}")
    if max(levels) > 1:
        raise ValueError("A canonical-SMILES ID is absent from the paired score shards")
    with (ROOT.parent / "model_results/splits.csv").open(encoding="utf-8", newline="") as stream:
        train = {row["scaffold"] for row in csv.DictReader(stream) if row["split"] == "train"}
    unseen = Counter(level for scaffold, level in scaffolds.items() if scaffold not in train)
    return Counter(parents.values()), Counter(scaffolds.values()), unseen, acyclic


def build():
    source = load_json(ROOT / "source_manifest.json")
    levels, totals, selected = load_ledger(source)
    coverage = count_structure_coverage(levels)
    with (SELECTION / "flow.csv").open(encoding="utf-8", newline="") as stream:
        original = {r["stage"]: r for r in csv.DictReader(stream)}
    if int(original["rf_scored"]["count"]) != int(original["with_selection_annotations"]["count"]):
        raise ValueError("The two merged scoring and annotation stages differ")
    if selected != set(load_json(SELECTION / "selection_audit.json")["selected_ids"]):
        raise ValueError("Final representatives differ from the selection audit")
    rows = []
    for level, (stage, unit, _) in enumerate(STAGES, 1):
        count = sum(n for last, n in totals.items() if last >= level)
        archived = original["rf_scored" if stage == "both_models_scored" else stage]
        if (count, unit) != (int(archived["count"]), archived["unit"]):
            raise ValueError(f"Independent ledger counts disagree with the selection flow at {stage}")
        # Unprocessed or absent structures prevent a full-population structural count
        # in the first two rows. Empty fields distinguish this from an observed zero.
        structural = [None] * 4
        if level >= 3:
            structural = [sum(n for last, n in counts.items() if last >= level) for counts in coverage]
            if unit != "molecule_id" and structural[0] != count:
                raise ValueError(f"Duplicate parent connectivity survived at {stage}")
            if unit == "scaffold_group" and structural[1] != count:
                raise ValueError("Scaffold representatives do not have distinct scaffolds")
        rows.append(dict(zip(FIELDS, (level, stage, unit, count, *structural), strict=True)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="Rebuild in memory and compare the saved CSV bytes")
    args = parser.parse_args()
    rows = build()
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=FIELDS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    content = stream.getvalue().encode("utf-8")
    if args.verify:
        if OUTPUT.read_bytes() != content:
            raise ValueError("Saved screening funnel differs from recomputed values")
    else:
        with tempfile.NamedTemporaryFile(dir=OUTPUT.parent, delete=False) as handle:
            tmp = Path(handle.name)
            handle.write(content)
        try:
            tmp.replace(OUTPUT)
        finally:
            tmp.unlink(missing_ok=True)
    print(f"{len(rows)} stages: {rows[0]['count']:,} release IDs, {rows[-1]['count']} representatives.")


if __name__ == "__main__":
    main()
