"""Count scaffold diversity on the exact external and passing populations."""
import csv
import gzip
import json
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parent
EXPERIMENT = ROOT.parent
OUT = ROOT / "selection"
QUALIFIED = {"selected", "below_representative_cap", "lower_ranked_same_scaffold"}
EXTERNAL = QUALIFIED | {"failed_predicted_activity", "failed_bitopertin_dissimilarity",
                        "failed_nearest_train_support", "failed_physicochemical"}


def summarize(stage, counts, train):
    absent = counts.keys() - train
    return [stage, sum(counts.values()), len(counts), sum(n == 1 for n in counts.values()),
            len(absent), sum(counts[s] for s in absent), counts["ACYCLIC"]]


def main(out=OUT):
    with (EXPERIMENT / "model_results/splits.csv").open(newline="", encoding="utf-8") as f:
        train = {r["scaffold"] for r in csv.DictReader(f) if r["split"] == "train"}
    manifest = json.loads((ROOT / "results/score_manifest.json").read_text(encoding="utf-8"))
    audit = json.loads((out / "selection_audit.json").read_text(encoding="utf-8"))
    if audit["score_run_signature"] != manifest["run_signature"]:
        raise ValueError("Coverage inputs come from different score runs")
    membership = bytearray(8_000_000)
    with gzip.open(out / "id_decisions.csv.gz", "rt", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            reason = r["decision"]
            if reason in EXTERNAL:
                idx = int(r["molecule_id"][6:])
                if idx >= len(membership):
                    membership.extend(bytearray(idx+1-len(membership)))
                if membership[idx]:
                    raise ValueError("Duplicate external candidate in decision ledger")
                membership[idx] = 2 if reason in QUALIFIED else 1
    ext, qual = Counter(), Counter()
    for shard in manifest["shards"]:
        with gzip.open(ROOT / "results" / shard["file"], "rt", newline="", encoding="utf-8") as h:
            rows = csv.reader(h)
            header = next(rows)
            id_column, scaffold_column = header.index("molecule_id"), header.index("scaffold")
            for row in rows:
                idx = int(row[id_column][6:])
                tag = membership[idx] if idx < len(membership) else 0
                if tag:
                    scaffold = row[scaffold_column]
                    if not scaffold:
                        raise ValueError("Missing scaffold for external candidate " + row[id_column])
                    ext[scaffold] += 1
                    if tag == 2:
                        qual[scaffold] += 1
                    membership[idx] = 0
    if any(membership):
        raise ValueError("A candidate ID in the decision ledger lacks a scaffold record")
    rows = [summarize("unique_external_parents", ext, train), summarize("qualifying_parents", qual, train)]
    if rows[0][1] != audit["unique_external_parents"] or rows[1][1:3] != [
            audit["passed_all_filters"], audit["distinct_qualifying_scaffolds"]]:
        raise ValueError("Scaffold diversity counts do not match the full selection")
    path = out / "scaffold_coverage.csv"
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(["stage", "molecules", "scaffold_groups", "singleton_scaffold_groups",
                    "scaffold_groups_absent_from_train", "molecules_on_scaffolds_absent_from_train",
                    "acyclic_molecules"])
        w.writerows(rows)
    tmp.replace(path)
    print(path.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
