"""Replay full-library selection, filter omissions, and changes to scaffold selection order."""

import csv
import gzip
import hashlib
import io
import itertools
import json
import sqlite3
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem

from gate_cache import CACHE, EXP, FULL, HERE, OUTSIDE, RESULTS, RULE, SELECTION, descriptors, metadata, sha

BITS = {"activity": 1, "reference": 2, "train_support": 4, "properties": 8}
ALL = sum(BITS.values())
OMIT = {"frozen": 0, "no_activity": 1, "no_reference": 2, "no_train_support": 4,
        "no_properties": 8, "no_scaffold": 0, "no_similarity": 2 | 4}
EARLY = {"scaffold_first": 0, "scaffold_before_properties": 1 | 2 | 4}
BASELINE_LEADS = ["CHEMBL1314552", "CHEMBL1336897", "CHEMBL1317922"]


def score_rows(record):
    payload = (RESULTS / record["file"]).read_bytes()
    if hashlib.sha256(payload).hexdigest() != record["sha256"]:
        raise ValueError(f"Corrupt RF shard {record['file']}")
    return csv.reader(io.StringIO(gzip.decompress(payload).decode("utf-8"), newline=""))


def load_rows(records):
    audit = json.loads((SELECTION / "selection_audit.json").read_text(encoding="utf-8"))
    n = audit["unique_external_parents"]
    ids = np.empty(n, dtype=np.int32)
    scores, near = np.empty(n), np.empty(n)
    scaffolds = np.empty(n, dtype=np.int32)
    flags, shard_no = np.empty(n, dtype=np.uint8), np.empty(n, dtype=np.uint16)
    measured = np.zeros(n, dtype=bool)
    reviewed = pd.read_csv(EXP / "data_expansion/uptake_audit.csv")
    # Prospectively compare all reviewed human BI patent examples and independent PubChem
    # uptake records, including rows ineligible for training. Preserve original eligibility.
    measurements = reviewed[reviewed.source.isin(["BI_patent", "PubChem_publication"])]
    measured_keys = set(measurements.parent_connectivity)
    source_matches = []
    scaffold_names = {}
    source_rows = pos = errors = 0
    with sqlite3.connect(CACHE.resolve().as_uri() + "?mode=ro", uri=True) as db:
        if json.loads(db.execute("select signature from meta").fetchone()[0]) != metadata():
            raise ValueError("Incompatible gate cache")
        if db.execute("select count(*) from shards").fetchone()[0] != len(records):
            raise ValueError("Incomplete cache; run gate_cache.py")
        for shard, record in enumerate(records):
            stored_sha, gate_sha, blob, count, shard_errors = db.execute(
                "select score_sha,gate_sha,flags,parents,errors from shards where name=?", (record["file"],)
            ).fetchone()
            gates = zlib.decompress(blob)
            if (stored_sha != record["sha256"] or hashlib.sha256(gates).hexdigest() != gate_sha
                    or len(gates) != record["rows"]):
                raise ValueError("Gate cache differs from the source manifest")
            rows = score_rows(record)
            names = next(rows)
            id_col, scaf, pred, nn, parent = (names.index(k) for k in
                ["molecule_id", "scaffold", "predicted_pIC50", "nearest_train_similarity", "connectivity"])
            start = pos
            for gate, row in zip(gates, rows, strict=True):
                if gate == OUTSIDE:
                    continue
                if not 0 <= gate <= ALL:
                    raise ValueError("Invalid gate byte")
                ids[pos] = int(row[id_col][6:])
                scaffolds[pos] = scaffold_names.setdefault(row[scaf], len(scaffold_names))
                scores[pos], near[pos] = float(row[pred]), float(row[nn])
                measured[pos] = row[parent] in measured_keys
                if measured[pos]:
                    source_matches.append({"molecule_id": row[id_col], "parent_connectivity": row[parent],
                                           "scaffold": row[scaf], "predicted_pIC50": scores[pos],
                                           "nearest_train_similarity": near[pos], "gate_pattern": gate,
                                           "qualifying_scenarios": "|".join(key for key, omit in OMIT.items()
                                                                            if (gate & (ALL ^ omit)) == (ALL ^ omit))})
                flags[pos], shard_no[pos] = gate, shard
                pos += 1
            if pos - start != count:
                raise ValueError("Wrong number of external parents in shard")
            source_rows += len(gates)
            errors += shard_errors
    if (pos != n or source_rows != 2897819 or len(np.unique(ids)) != n
            or len(scaffold_names) != 843630 or not np.isfinite(scores).all() or not np.isfinite(near).all()):
        raise ValueError("Release scope or score annotations differ from the frozen inventory")
    columns = ["molecule_id", "parent_connectivity", "scaffold", "predicted_pIC50",
               "nearest_train_similarity", "gate_pattern", "qualifying_scenarios"]
    matched = pd.DataFrame(source_matches, columns=columns)
    source_columns = ["parent_connectivity", "source", "molecule_id", "record", "source_exclusion"]
    detail = matched.merge(measurements[source_columns].rename(columns={"molecule_id": "source_molecule_id"}),
                           on="parent_connectivity", how="left", validate="one_to_many")
    detail.sort_values(["molecule_id", "record"]).to_csv(HERE / "later_measurement_matches.csv", index=False)
    return ids, scores, near, scaffolds, flags, shard_no, measured, errors


def matches(info, mask):
    return (info & mask) == mask


def leaders(sorted_rows, scaffolds):
    # The input is already ordered by the exact frozen three-way key.
    _, first = np.unique(scaffolds[sorted_rows], return_index=True)
    return sorted_rows[np.sort(first)]


def names(ids):
    return [f"CHEMBL{x}" for x in ids]


def scored_winners(key, winners, ids, scores, near, shards, flags, measured):
    out = []
    for rank, i in enumerate(winners, 1):
        out.append({"scenario": key, "rank": rank, "molecule_id": f"CHEMBL{ids[i]}",
                    "predicted_pIC50": scores[i], "nearest_train_similarity": near[i],
                    "gate_pattern": int(flags[i]), "A5_BI_or_PubChem_uptake_parent": bool(measured[i]),
                    "shard": int(shards[i])})
    return out


def detail_winners(winners, records):
    rows = pd.DataFrame(winners)
    details = []
    for sid, subset in rows.groupby("shard"):
        wanted = set(subset.molecule_id)
        it = score_rows(records[sid])
        columns = next(it)
        id_col = columns.index("molecule_id")
        for row in it:
            if row[id_col] not in wanted:
                continue
            data = dict(zip(columns, row, strict=True))
            ds = descriptors(Chem.MolFromSmiles(data["smiles"]))
            failing = [name for name, passed in (
                ("mw_da", ds["mw_da"] <= RULE["max_mw_da"]),
                ("logP", RULE["min_logP"] <= ds["logP"] <= RULE["max_logP"]),
                ("tpsa_A2", ds["tpsa_A2"] <= RULE["max_tpsa_A2"]),
                ("esol_logS", ds["esol_logS"] >= RULE["min_esol_logS_mol_L"])) if not passed]
            details.append({k: data[k] for k in ("molecule_id", "smiles", "scaffold",
                                                   "bitopertin_similarity", "nearest_train_id")}
                           | {k: ds[k] for k in ("mw_da", "logP", "tpsa_A2", "esol_logS")}
                           | {"failed_property_rules": "|".join(failing)})
    joined = rows.drop(columns="shard").merge(pd.DataFrame(details), on="molecule_id", validate="many_to_one")
    if len(joined) != len(rows):
        raise ValueError("Missing winner source record")
    for row in joined.itertuples():
        if bool(row.gate_pattern & BITS["properties"]) != (row.failed_property_rules == ""):
            raise ValueError("Independent top-candidate property replay differs")
    return joined


def main():
    records = json.loads((RESULTS / "score_manifest.json").read_text(encoding="utf-8"))["shards"]
    ids, scores, near, scaf, flags, shard, measured, errors = load_rows(records)
    order = np.lexsort((ids, -near, -scores))
    baseline_ids = np.array([int(x[6:]) for x in BASELINE_LEADS])
    base_rows = np.flatnonzero(np.isin(ids, baseline_ids))
    expected_qual = pd.read_csv(SELECTION / "qualified.csv.gz", usecols=["molecule_id"])
    expected_leads = pd.read_csv(SELECTION / "representatives.csv").molecule_id.tolist()
    if len(base_rows) != 3 or expected_leads != BASELINE_LEADS:
        raise ValueError("Original three representatives changed")
    frozen_all = order[flags[order] == ALL]
    if names(ids[frozen_all]) != expected_qual.molecule_id.tolist():
        raise ValueError("All-predicates order differs from one or more of the original 24,962 parents")
    patterns = []
    for a, r, n, p in itertools.product((0, 1), repeat=4):
        mask = a | r << 1 | n << 2 | p << 3
        match = flags == mask
        patterns.append({"activity": a, "reference": r, "train_support": n, "properties": p,
                         "parents": int(match.sum()), "scaffolds_in_pattern": len(np.unique(scaf[match]))})
    pd.DataFrame(patterns).to_csv(HERE / "gate_patterns.csv", index=False)
    summary, picks, original_ranks = [], [], []
    for key, omit in OMIT.items():
        qualifying_rows = order[matches(flags[order], ALL ^ omit)]
        scaffold_leaders = leaders(qualifying_rows, scaf)
        rankable = qualifying_rows if key == "no_scaffold" else scaffold_leaders
        winners = rankable[:RULE["max_representatives"]]
        picked_ids = ids[winners]
        summary.append({"scenario": key, "qualified_parents": len(qualifying_rows),
                        "qualified_scaffolds": len(scaffold_leaders), "rankable_candidates": len(rankable),
                        "retained_original_top3": len(set(picked_ids) & set(baseline_ids)),
                        "distinct_top3_scaffolds": len(np.unique(scaf[winners])),
                        "A5_BI_or_PubChem_uptake_parents": int(measured[qualifying_rows].sum())})
        picks.extend(scored_winners(key, winners, ids, scores, near, shard, flags, measured))
        for row in base_rows:
            qrank = np.flatnonzero(qualifying_rows == row)
            rrank = np.flatnonzero(rankable == row)
            original_ranks.append({"scenario": key, "molecule_id": f"CHEMBL{ids[row]}",
                                   "rank_among_qualified_parents": 1 + int(qrank.item()) if len(qrank) else None,
                                   "rank_after_scaffold_rule": 1 + int(rrank.item()) if len(rrank) else None})
    if names(ids[leaders(frozen_all, scaf)[:3]]) != expected_leads:
        raise ValueError("Reference top three did not replay")
    if summary[0]["qualified_scaffolds"] != 11891:
        raise ValueError("Frozen number of qualifying scaffolds changed")
    pd.DataFrame(summary).to_csv(HERE / "summary.csv", index=False)
    ranks = pd.DataFrame(original_ranks)
    ranks["rank_after_scaffold_rule"] = ranks.rank_after_scaffold_rule.astype("Int64")
    ranks.to_csv(HERE / "original_lead_ranks.csv", index=False)
    order_rows, early_decisions, leader_profiles = [], [], []
    for key, before in EARLY.items():
        before_rows = order[matches(flags[order], before)]
        first = leaders(before_rows, scaf)
        qualified = first[matches(flags[first], ALL)]
        winners = qualified[:RULE["max_representatives"]]
        for row in base_rows:
            leader = first[scaf[first] == scaf[row]].item()
            failing = "|".join(g for g, b in BITS.items() if not flags[leader] & b)
            leader_profiles.extend(scored_winners(key, [leader], ids, scores, near, shard, flags, measured))
            early_decisions.append({"scenario": key, "original_candidate": f"CHEMBL{ids[row]}",
                                    "original_candidate_pIC50": scores[row], "scaffold_leader": f"CHEMBL{ids[leader]}",
                                    "scaffold_leader_pIC50": scores[leader], "leader_failed_gates": failing,
                                    "scaffold_survives": not failing})
        order_rows.append({"scenario": key, "parents_before_collapse": len(before_rows),
                           "scaffolds_before_remaining_gates": len(first),
                           "qualified_scaffold_leaders": len(qualified),
                           "retained_original_top3": len(set(ids[winners]) & set(baseline_ids))})
        picks.extend(scored_winners(key, winners, ids, scores, near, shard, flags, measured))
    pd.DataFrame(order_rows).to_csv(HERE / "order_summary.csv", index=False)
    leader_details = detail_winners(leader_profiles, records)[["scenario", "molecule_id", "esol_logS", "failed_property_rules"]]
    early_audit = pd.DataFrame(early_decisions).merge(
        leader_details.rename(columns={"molecule_id": "scaffold_leader", "esol_logS": "leader_esol_logS"}),
        on=["scenario", "scaffold_leader"], validate="one_to_one")
    early_audit.to_csv(HERE / "early_lead_decisions.csv", index=False)
    detailed = detail_winners(picks, records)
    detailed[detailed.scenario.isin(OMIT)].to_csv(HERE / "top_three.csv", index=False)
    detailed[detailed.scenario.isin(EARLY)].to_csv(HERE / "order_top_three.csv", index=False)
    out = {name: sha(HERE / name) for name in ["summary.csv", "top_three.csv", "original_lead_ranks.csv",
                                                "order_summary.csv", "order_top_three.csv", "gate_patterns.csv",
                                                "later_measurement_matches.csv", "early_lead_decisions.csv"]}
    source = metadata()
    for file in [HERE / "library.py", HERE.parent / "protocol.json", EXP / "data_expansion/uptake_audit.csv",
                 SELECTION / "representatives.csv", SELECTION / "qualified.csv.gz",
                 FULL / "source_manifest.json", FULL / "missing_smiles_ids.csv.gz"]:
        source["sha256"][file.relative_to(EXP).as_posix()] = sha(file)
    meta = {"release_ids": 2921148, "structured_archive_rows": sum(r["rows"] for r in records),
            "rf_scored": 2897798, "external_parents": len(ids), "external_scaffolds": len(np.unique(scaf)),
            "gate_descriptor_errors": errors, "single_gate_pass_parents":
            {g: int(matches(flags, bit).sum()) for g, bit in BITS.items()},
            "gate_cache_file": CACHE.name, "gate_cache_sha256": sha(CACHE), "sources": source, "outputs_sha256": out,
            "frozen_parent_order_matches_qualified_archive": True, "frozen_top3_matches_archive": True,
            "note": "Inputs keep original simulated screen exclusions. Later A-5 evidence is annotated by "
                    "achiral parent for the 161 BI and one independent PubChem uptake rows, including "
                    "examples excluded from model training, without changing the historical selection. "
                    "The standard count is before one-per-scaffold or cap. Scaffold-first variants keep the "
                    "single original score leader at the specified gate and never refill a failed leader."}
    (HERE / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(pd.DataFrame(summary).to_string(index=False), flush=True)
    print(pd.DataFrame(order_rows).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
