"""Replay the frozen FECH audit against the two locally archived providers."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import subprocess
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory

from rdkit import Chem, DataStructs, rdBase

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EXPERIMENT = ROOT / "experiment"
WORK = ROOT / ".work/fech_offtarget"
sys.path.insert(0, str(EXPERIMENT))
from chemistry import standardize_smiles
from full_library.select_features import MORGAN

FROZEN_SHA256 = "ff05b58bceebf2ecf8a2c2d24f253d63fb173db873329586c5381ce1606b5570"
GRADES = tuple("ABCDE")
RECORD_FIELDS = (
    "record_id", "matched_id", "smiles", "direct_grade", "outcome", "value", "units",
    "relation", "endpoint", "source", "confirmatory_inactive", "origin_file",
)
ANNOTATION = {
    "A": "FECH 위험 — 보류 권고", "B": "신호 있음 — 재시험 필요", "C": "시험 조건에서 비활성",
    "D": "간접 신호 — 참고용", "E": "근거 부족 · 측정 필요",
}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def checked_hash(path, expected):
    actual = digest(path)
    if actual != expected:
        raise ValueError(f"Checksum mismatch for {path}: {actual}")
    return actual


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def load_protocol():
    path = HERE / "decision_protocol.json"
    checked_hash(path, FROZEN_SHA256)
    if (HERE / "decision_protocol.sha256").read_text(encoding="ascii").split() != [
        FROZEN_SHA256, path.name
    ]:
        raise ValueError("The frozen protocol checksum file does not match.")
    plan = read_json(path)
    if rdBase.rdkitVersion != plan["structure"]["rdkit_version"]:
        raise ValueError(f"Expected RDKit {plan['structure']['rdkit_version']}, got {rdBase.rdkitVersion}.")
    for rel, expected in plan["inputs_sha256"].items():
        checked_hash(ROOT / rel, expected)
    return plan


def read_table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def unique_rows(rows):
    indexed = {r["molecule_id"]: r for r in rows}
    if len(indexed) != len(rows) or "" in indexed:
        raise ValueError("Duplicate or missing local ChEMBL ID.")
    return indexed


def candidate_sets(plan):
    finalist = unique_rows([r for r in read_table(ROOT / plan["sets"]["finalist"]["source"])
                            if r["scenario"] == "fixed"])
    qualified = unique_rows(read_table(ROOT / plan["sets"]["qualified"]["source"]))
    rf_pool = unique_rows(read_table(EXPERIMENT / "full_library/selection/qualified.csv.gz"))
    manifests = {}
    job_ids = set()
    for path in sorted(EXPERIMENT.glob("docking_8wfj*/**/gnina_runs.json")):
        manifests[path.relative_to(ROOT).as_posix()] = digest(path)
        job_ids.update(job["id"] for job in read_json(path)["jobs"])
    sets = {
        "finalist": sorted(finalist, key=lambda mid: int(finalist[mid]["panel_rank"])),
        "docked": sorted(job_ids.intersection(rf_pool)),
        "qualified": list(qualified),
    }
    if set(sets["finalist"]) != set(plan["sets"]["finalist"]["ids"]):
        raise ValueError("The finalist IDs differ from the protocol.")
    for name, ids in sets.items():
        actual = hashlib.sha256(("\n".join(sorted(ids)) + "\n").encode()).hexdigest()
        if actual != plan["sets"][name]["ids_sha256"] or len(ids) != plan["sets"][name]["n"]:
            raise ValueError(f"The {name} candidate denominator changed.")
    local_tables = {"finalist": finalist, "docked": rf_pool, "qualified": qualified}
    return sets, local_tables, manifests


def load_provider(name, freeze):
    directory = HERE / "source" / name
    path = directory / "manifest.json"
    manifest = read_json(path)
    if manifest.get("status") != "complete":
        raise ValueError(f"{name} records are incomplete; cannot assign exhaustive grades.")
    if manifest.get("protocol_sha256", manifest.get("decision_sha256")) != FROZEN_SHA256:
        raise ValueError(f"{name} source manifest refers to a different decision protocol.")
    raw_files = {}
    for entry in manifest["files"]:
        raw = (directory / entry["path"]).resolve()
        if not raw.is_relative_to(directory) or not entry["url"] or raw.stat().st_size != entry["bytes"]:
            raise ValueError(f"Invalid {name} manifest entry: {entry['path']}")
        received = datetime.fromisoformat(entry["retrieved_utc"].replace("Z", "+00:00"))
        if received < freeze:
            raise ValueError(f"{name} raw file predates the frozen protocol: {raw}")
        key = raw.relative_to(ROOT).as_posix()
        if key in raw_files:
            raise ValueError(f"Duplicate raw path in {name} manifest: {raw}")
        raw_files[key] = checked_hash(raw, entry["sha256"])
    if not raw_files:
        raise ValueError(f"Empty raw source manifest for {name}.")
    normalized = WORK / f"{name}.csv"
    if not normalized.exists():
        command = [sys.executable, "-B", str(HERE / f"{name}_source.py")]
        if name == "pubchem":
            command.append("--offline")
        subprocess.run(command, cwd=ROOT, check=True)
    norm_hash = checked_hash(normalized, manifest["normalized_sha256"])
    rows = read_table(normalized)
    if len(rows) != manifest["normalized_rows"]:
        raise ValueError(f"Wrong normalized row count for {name}.")
    for row in rows:
        if (not set(RECORD_FIELDS).issubset(row) or row["direct_grade"] not in {"A", "B", "C", "U"}
                or row["confirmatory_inactive"] not in {"0", "1"} or not row["record_id"] or not row["source"]):
            raise ValueError(f"Invalid normalized evidence record in {name}: {row}")
        if row["confirmatory_inactive"] == "1" and row["direct_grade"] != "C":
            raise ValueError(f"Confirmatory negative is not C: {row['record_id']}")
        if Path(row["origin_file"]).as_posix() not in raw_files:
            raise ValueError(f"Missing raw provenance for {row['record_id']}: {row['origin_file']}")
    evidence = {"manifest_sha256": digest(path), "raw_file_sha256": raw_files,
                "normalized_sha256": norm_hash, "normalized_rows": len(rows)}
    return rows, evidence


def parent_key(smiles):
    """Use the project's sanitized, uncharged fragment parent on both sides."""
    standardized = standardize_smiles(smiles)
    if not standardized:
        return None
    mol = Chem.MolFromSmiles(standardized)
    if mol is None or not mol.GetNumAtoms():
        return None
    Chem.RemoveStereochemistry(mol)
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False) or None


def all_parent_keys(smiles, workers):
    unique = sorted(set(smiles) - {""})
    with ProcessPoolExecutor(max_workers=workers) as pool:
        keys = dict(zip(unique, pool.map(parent_key, unique, chunksize=100)))
    keys[""] = None
    return keys


def evidence_priority(row):
    if row["direct_grade"] == "A":
        return 0
    if row["confirmatory_inactive"] == "1":
        return 1
    return {"B": 2, "C": 3, "U": 4}[row["direct_grade"]]


def references(by_provider, keys, source_evidence):
    families = defaultdict(list)
    for name, rows in by_provider.items():
        unmatchable, grades = [], Counter()
        for r in rows:
            grades[r["direct_grade"]] += 1
            key = keys[r["smiles"]]
            if key:
                families[key].append(r)
            else:
                unmatchable.append(r["record_id"])
        source_evidence[name].update(
            direct_record_counts={k: grades[k] for k in "ABCU"},
            matchable_structure_rows=len(rows)-len(unmatchable),
            unmatchable_structure_rows=len(unmatchable),
            unmatchable_structure_record_ids=unmatchable,
        )
    for records in families.values():
        records.sort(key=lambda r: (evidence_priority(r), r["source"], r["record_id"], r["matched_id"]))
    return families


def fingerprint(key):
    return MORGAN.GetFingerprint(Chem.MolFromSmiles(key))


def positive_neighbors(candidate_keys, families, rules):
    # Stable ordering makes the first equal similarity obey grade, then parent-key precedence.
    refs = sorted((key for key, rows in families.items() if rows[0]["direct_grade"] in {"A","B"}),
                  key=lambda key: (families[key][0]["direct_grade"], key))
    prints = [fingerprint(key) for key in refs]
    high, low = rules["D_min_inclusive"], rules["reference_only_min_inclusive"]
    if rules["reference_only_max_exclusive"] != high:
        raise ValueError("Unexpected frozen reference band.")
    neighbors = {}
    for key in sorted(set(candidate_keys)):
        strongest, supporting = (None, -1.), (None, -1.)
        scores = DataStructs.BulkTanimotoSimilarity(fingerprint(key), prints) if prints else []
        for ref, tc in zip(refs, scores):
            if ref == key or tc < low:
                continue
            if tc >= high and tc > strongest[1]:
                strongest = (ref, tc)
            elif tc < high and tc > supporting[1]:
                supporting = (ref, tc)
        neighbors[key] = strongest, supporting
    return neighbors


def record_columns(row):
    return {"matched_id": row["matched_id"], "fech_assay_outcome": row["outcome"],
            "fech_value": row["value"], "fech_units": row["units"], "source": row["source"],
            "fech_relation": row["relation"], "fech_endpoint": row["endpoint"],
            "reference_direct_grade": row["direct_grade"], "source_record_id": row["record_id"],
            "origin_file": row["origin_file"]}


def decide(key, families, neighbors):
    (best, high_score), (support, low_score) = neighbors[key]
    records = families.get(key, [])
    exact = bool(records)
    selected = key if exact else best
    result = {"fech_match_type": "none", "evidence_grade": "E", "tanimoto": "",
              "matched_parent_smiles": "", "exact_indeterminate": 0, "record_count": 0,
              "conflicting_evidence": 0, "all_matched_records_json": ""}
    if selected:
        rows = families[selected]
        chosen = rows[0]
        grade = chosen["direct_grade"]
        mixed = {r["direct_grade"] for r in rows}
        result.update(record_columns(chosen))
        result.update(fech_match_type="exact" if exact else "analog",
                      evidence_grade=("E" if grade == "U" else grade) if exact else "D",
                      tanimoto=1. if exact else high_score,
                      matched_parent_smiles=selected, exact_indeterminate=int(exact and grade == "U"),
                      record_count=len(rows), conflicting_evidence=int("C" in mixed and bool(mixed & {"A","B"})),
                      all_matched_records_json=json.dumps(
                          [{field: r[field] for field in RECORD_FIELDS} for r in rows],
                          ensure_ascii=False, separators=(",", ":")))
    if support:
        result.update({"reference_050_to_070_" + k: v
                       for k,v in record_columns(families[support][0]).items()})
        result["reference_050_to_070_tanimoto"] = low_score
        result["reference_050_to_070_parent_smiles"] = support
    result["annotation"] = ANNOTATION[result["evidence_grade"]]
    return result


def main(workers):
    plan = load_protocol()
    freeze = datetime.fromisoformat(plan["recorded_utc"].replace("Z","+00:00"))
    sets, local, manifests = candidate_sets(plan)
    by_provider, raw_info = {}, {}
    for name in ("pubchem", "chembl"):
        by_provider[name], raw_info[name] = load_provider(name, freeze)
    candidates = [(name, mid, local[name][mid]["smiles"]) for name, ids in sets.items() for mid in ids]
    smiles = [row["smiles"] for rows in by_provider.values() for row in rows] + [r[2] for r in candidates]
    print(f"Standardizing {len(set(smiles)):,} distinct input structures.", flush=True)
    keys = all_parent_keys(smiles, workers)
    own_keys = {}
    for _, mid, s in candidates:
        key = keys[s]
        if not key or own_keys.setdefault(mid, key) != key:
            raise ValueError(f"Could not verify the same parent for candidate {mid} in every set.")
    families = references(by_provider, keys, raw_info)
    neighbors = positive_neighbors(own_keys.values(), families, plan["structure"])
    by_key = {k: decide(k, families, neighbors) for k in set(own_keys.values())}
    ranks = [c for c in next(iter(local["qualified"].values())) if c.startswith("rank_")]
    fields = ["molecule_id", "set", "smiles", "fech_match_type", "matched_id", "tanimoto",
              "fech_assay_outcome", "fech_value", "fech_units", "evidence_grade", "source",
              "annotation", "original_fixed_finalist_panel_rank", "original_RF_qualified_rank",
              *["original_"+k for k in ranks], "original_RF_pIC50", "original_Chemprop_pIC50",
              "parent_smiles", "matched_parent_smiles", "fech_relation", "fech_endpoint",
              "reference_direct_grade", "source_record_id", "origin_file", "exact_indeterminate",
              "record_count", "conflicting_evidence", "all_matched_records_json",
              "reference_050_to_070_tanimoto", "reference_050_to_070_parent_smiles",
              *["reference_050_to_070_"+k for k in record_columns(dict.fromkeys(RECORD_FIELDS,""))]]
    summary = {
        "status": "complete", "protocol_frozen_utc": plan["recorded_utc"],
        "decision_protocol_sha256": FROZEN_SHA256, "rdkit_version": rdBase.rdkitVersion,
        "local_input_sha256": plan["inputs_sha256"], "docking_manifest_sha256": manifests,
        "provider_sources": raw_info, "unique_fech_parent_count": len(families),
        "unique_FECH_parent_counts_by_representative_direct_grade":
            {g: sum(v[0]["direct_grade"] == g for v in families.values()) for g in "ABCU"},
        "sets": {}, "candidate_evidence_rows": len(candidates), "unique_candidate_ids": len(own_keys),
    }
    sets_stats = {}
    for name in sets:
        sets_stats[name] = {"denominator": len(sets[name]), "grades": dict.fromkeys(GRADES,0),
                            "match_type": dict.fromkeys(("exact","analog","none"),0),
                            "exact_indeterminate": 0, "reference_only_band_present": 0,
                            "id_sha256": plan["sets"][name]["ids_sha256"]}
    with TemporaryDirectory(dir=HERE) as tmp:
        tmp = Path(tmp)
        table = tmp / "candidate_fech_evidence.csv"
        with table.open("w", newline="", encoding="utf-8-sig") as f:
            writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            for name, mid, s in candidates:
                key = own_keys[mid]
                evidence = by_key[key]
                parent = local["qualified"].get(mid, {})
                writer.writerow({
                    "molecule_id": mid, "set": name, "smiles": s, "parent_smiles": key, **evidence,
                    "original_fixed_finalist_panel_rank": local["finalist"].get(mid, {}).get("panel_rank",""),
                    "original_RF_qualified_rank": local["docked"].get(mid, {}).get("qualified_rank",""),
                    "original_RF_pIC50": parent.get("RF",""), "original_Chemprop_pIC50": parent.get("Chemprop",""),
                    **{"original_"+c: parent.get(c,"") for c in ranks},
                })
                stat = sets_stats[name]
                stat["grades"][evidence["evidence_grade"]] += 1
                stat["match_type"][evidence["fech_match_type"]] += 1
                stat["exact_indeterminate"] += evidence["exact_indeterminate"]
                stat["reference_only_band_present"] += int("reference_050_to_070_tanimoto" in evidence)
        summary["sets"] = sets_stats
        for stat in sets_stats.values():
            if sum(stat["grades"].values()) != stat["denominator"]:
                raise ValueError("Some input candidates were not classified.")
        summary["candidate_fech_evidence_sha256"] = digest(table)
        (tmp / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
                                           encoding="utf-8")
        table.replace(HERE / table.name)
        (tmp / "summary.json").replace(HERE / "summary.json")
    for name, stat in sets_stats.items():
        print(name, stat["grades"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1))
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    main(args.workers)
