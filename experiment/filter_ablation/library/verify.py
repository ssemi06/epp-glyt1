"""Independently check first-failure decisions and rescore the prefix covering every reported winner."""

import csv
import gzip
import hashlib
import io
import json
import sqlite3
import zlib
from collections import Counter

from rdkit import Chem

from gate_cache import CACHE, EXP, FULL, HERE, OUTSIDE, RESULTS, RULE, SELECTION, descriptors, sha

PRECEDENCE = ["failed_predicted_activity", "failed_bitopertin_dissimilarity",
              "failed_nearest_train_support", "failed_physicochemical"]
PASSING = {"lower_ranked_same_scaffold", "below_representative_cap", "selected"}


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    summary = json.loads((HERE / "manifest.json").read_text(encoding="utf-8"))
    if sha(CACHE) != summary["gate_cache_sha256"]:
        raise ValueError("Full-library gate cache changed")
    for name, expected in summary["outputs_sha256"].items():
        if sha(HERE / name) != expected:
            raise ValueError(f"Unexpected output checksum for {name}")
    expected_picks = rows(HERE / "top_three.csv") + rows(HERE / "order_top_three.csv")
    floor = min(float(r["predicted_pIC50"]) for r in expected_picks)
    decision = bytearray(8_000_000)
    with gzip.open(SELECTION / "id_decisions.csv.gz", "rt", newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            reason = row["decision"]
            if reason in PRECEDENCE or reason in PASSING:
                idx = int(row["molecule_id"][6:])
                decision[idx] = PRECEDENCE.index(reason) + 1 if reason in PRECEDENCE else 5
    source = json.loads((RESULTS / "score_manifest.json").read_text(encoding="utf-8"))
    reference = rows(EXP / "screening/reference.csv")[0]["scaffold"]
    checked_parents, sampled = 0, 0
    high = []
    patterns_seen = Counter()
    with sqlite3.connect(CACHE.resolve().as_uri() + "?mode=ro", uri=True) as db:
        for shard in source["shards"]:
            data = (RESULTS / shard["file"]).read_bytes()
            if hashlib.sha256(data).hexdigest() != shard["sha256"]:
                raise ValueError(f"RF file changed: {shard['file']}")
            flags = zlib.decompress(db.execute("select flags from shards where name=?", (shard["file"],)).fetchone()[0])
            it = csv.reader(io.StringIO(gzip.decompress(data).decode("utf-8"), newline=""))
            cols = next(it)
            ic, sm, sc, rf, ref, nn = [cols.index(x) for x in
                ("molecule_id", "smiles", "scaffold", "predicted_pIC50", "bitopertin_similarity", "nearest_train_similarity")]
            for row, gate in zip(it, flags, strict=True):
                idx = int(row[ic][6:])
                if gate == OUTSIDE:
                    if decision[idx]:
                        raise ValueError("Missing external parent")
                    continue
                tests = [bool(gate & (1 << i)) for i in range(4)]
                first = tests.index(False) + 1 if False in tests else 5
                if decision[idx] != first:
                    raise ValueError(f"First-failure mismatch at {row[ic]}")
                checked_parents += 1
                score = float(row[rf])
                prefix = score >= floor
                if not prefix and idx % 997 and patterns_seen[gate] >= 16:
                    continue
                ds = descriptors(Chem.MolFromSmiles(row[sm]))
                near = float(row[nn])
                independent = [score >= RULE["min_predicted_pIC50"],
                               float(row[ref]) <= RULE["max_bitopertin_similarity"] and row[sc] != reference,
                               near >= RULE["min_nearest_train_similarity"],
                               ds["mw_da"] <= RULE["max_mw_da"] and RULE["min_logP"] <= ds["logP"] <= RULE["max_logP"]
                               and ds["tpsa_A2"] <= RULE["max_tpsa_A2"] and ds["esol_logS"] >= RULE["min_esol_logS_mol_L"]]
                if independent != tests:
                    raise ValueError(f"Independently reconstructed gates differ at {row[ic]}")
                patterns_seen[gate] += 1
                if prefix:
                    high.append(((-score, -near, idx), row[ic], row[sc], independent))
                else:
                    sampled += 1
    report = {}
    high.sort(key=lambda r: r[0])
    for key in dict.fromkeys(r["scenario"] for r in expected_picks):
        chosen, seen = [], set()
        for _, compound, scaffold, tests in high:
            active, ref, near, prop = tests
            if key == "scaffold_first":
                eligible_now, needed_after = True, all(tests)
            elif key == "scaffold_before_properties":
                eligible_now, needed_after = active and ref and near, prop
            else:
                eligible_now = ((active or key == "no_activity") and (prop or key == "no_properties")
                                and (ref or key in {"no_reference", "no_similarity"})
                                and (near or key in {"no_train_support", "no_similarity"}))
                needed_after = True
            if not eligible_now:
                continue
            if key != "no_scaffold":
                if scaffold in seen:
                    continue
                seen.add(scaffold)
            if needed_after:
                chosen.append(compound)
                if len(chosen) == RULE["max_representatives"]:
                    break
        archived = [r["molecule_id"] for r in expected_picks if r["scenario"] == key]
        if chosen != archived:
            raise ValueError(f"Top-three order differs for {key}: {chosen} vs {archived}")
        report[key] = chosen
    if checked_parents != summary["external_parents"]:
        raise ValueError("Checked count differs from external parent count")
    result = {"frozen_first_failure_verified_parents": checked_parents, "top_prefix_floor_pIC50": floor,
              "independently_evaluated_inclusive_prefix_parents": len(high),
              "additional_lower_ranked_gate_checks": sampled, "verified_ordered_top3": report}
    (HERE / "verification.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"Replayed all {checked_parents:,} original first-failure memberships and all {len(report)} winner lists.")


if __name__ == "__main__":
    main()
