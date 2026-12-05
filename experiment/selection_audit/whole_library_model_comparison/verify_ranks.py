"""Check exported cohort medians, ADMET decisions and every retained rank using the standard library."""

from collections import Counter
import csv
import gzip
import json
from pathlib import Path
from statistics import median


HERE = Path(__file__).resolve().parent


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    data = rows(HERE / "parents.csv.gz")
    summary = rows(HERE / "comparison.csv")
    gate = json.loads((HERE.parent / "admet_gate.json").read_text(encoding="utf-8"))
    protocol = json.loads((HERE.parents[1] / "screening/protocol.json").read_text(encoding="utf-8"))
    fixed = {rule["endpoint"]: rule["value"] for rule in gate["thresholds"]}
    operators = {rule["endpoint"]: rule["operator"] for rule in gate["thresholds"]}
    if set(operators.values()) != {"lt", "ge"}:
        raise ValueError("Unexpected endpoint operator")
    if len(data) != len({r["molecule_id"] for r in data}):
        raise ValueError("Repeated parent ID")
    limits = {"fixed": fixed}
    pools = {}
    for model in ("RF", "Chemprop"):
        group = [r for r in data if float(r[model]) >= protocol["min_predicted_pIC50"]]
        pools[model] = group
        limits[model + "_median"] = {k: median(float(r[k]) for r in group) for k in fixed}
    for r in rows(HERE / "admet_thresholds.csv"):
        for rule, limit in limits.items():
            if float(r[rule]) != limit[r["endpoint"]]:
                raise ValueError(f"Median or fixed boundary differs: {r['endpoint']}, {rule}")

    def passes(row, cutoffs):
        for name, threshold in cutoffs.items():
            value = float(row[name])
            if (operators[name] == "lt" and value >= threshold) or (
                operators[name] == "ge" and value < threshold
            ):
                return False
        return True

    for s in summary:
        gate_model, ranker, rule = s["activity_gate"], s["rank_model"], s["admet_rule"]
        passed = [r for r in pools[gate_model] if passes(r, limits[rule])]
        ordered = sorted(
            passed,
            key=lambda r: (
                -float(r[ranker]),
                -float(r["nearest_train_similarity"]),
                int(r["molecule_id"].removeprefix("CHEMBL")),
            ),
        )
        seen = Counter()
        retained = []
        for candidate in ordered:
            scaffold = candidate["scaffold"]
            seen[scaffold] += 1
            if seen[scaffold] <= 3:
                retained.append(candidate["molecule_id"])
        col = f"rank_{gate_model}_{ranker}_{rule}"
        archived = {r["molecule_id"]: int(r[col]) for r in data if r[col]}
        if archived != {value: rank for rank, value in enumerate(retained, 1)}:
            raise ValueError(f"Retained IDs or ranks changed: {col}")
        expected = (
            int(s["admet_pass"]),
            int(s["after_scaffold_cap"]),
            int(s["priority_rank"]),
            s["top1"],
            s["top2"],
            s["top3"],
        )
        observed = (len(passed), len(retained), retained.index(s["priority_id"]) + 1, *retained[:3])
        if expected != observed:
            raise ValueError(f"Summary differs from independent ranking: {col}")
    print(
        f"Verified medians, candidate counts and every retained rank: {len(data):,} parents, {len(summary)} conditions."
    )


if __name__ == "__main__":
    main()
