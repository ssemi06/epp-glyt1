"""Inspect local structural support for the solubility gate in the archived AqSolDB."""
import argparse
import csv
import hashlib
import io
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, DataStructs, RDLogger, rdBase

HERE = Path(__file__).resolve().parent
EVIDENCE = HERE.parent
EXP = EVIDENCE.parent
sys.path.insert(0, str(EXP))
from chemistry import standardize_smiles
from full_library.select_features import MORGAN


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def csv_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def as_csv(rows):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def source_parents(path):
    parents = defaultdict(list)
    records = csv_rows(path)
    seen_ids = set()
    fallback = []
    for r in records:
        source_id = r["ID"]
        if source_id in seen_ids or not math.isfinite(float(r["Solubility"])):
            raise ValueError(f"Duplicate source ID or nonfinite logS at {source_id}")
        seen_ids.add(source_id)
        mol = Chem.MolFromSmiles(r["SMILES"])
        parent = standardize_smiles(r["SMILES"])
        if mol is None or parent is None:
            mol = Chem.MolFromInchi(r["InChI"])
            if mol is None:
                raise ValueError(f"Unresolved structure: {source_id}")
            parent = standardize_smiles(Chem.MolToSmiles(mol))
            fallback.append(source_id)
        if parent is None:
            raise ValueError(f"Unresolved parent: {source_id}")
        key = Chem.MolToSmiles(Chem.MolFromSmiles(parent), isomericSmiles=False)
        r["component_count"] = len(Chem.GetMolFrags(mol))
        r["source_net_charge"] = Chem.GetFormalCharge(mol)
        r["source_charged_atoms"] = sum(a.GetFormalCharge() != 0 for a in mol.GetAtoms())
        parents[key].append(r)
    return parents, fallback


def analyze():
    db = EVIDENCE / "source/aqsoldb_v1.csv"
    selected = EVIDENCE / "evidence.csv"
    manifest = json.loads((EVIDENCE / "summary.json").read_text(encoding="utf-8"))
    if digest(db) != manifest["source_sha256"]["source/aqsoldb_v1.csv"]:
        raise ValueError("Archived AqSolDB does not match the reviewed source")
    queries = csv_rows(selected)
    if len(queries) != 8 or len({q["molecule_id"] for q in queries}) != 8:
        raise ValueError("Unexpected query set")
    if sum(q["group"] == "fixed_finalist" for q in queries) != 3:
        raise ValueError("Expected three fixed finalists")
    parents, fallback = source_parents(db)
    all_keys = sorted(parents)
    all_fps = [MORGAN.GetFingerprint(Chem.MolFromSmiles(k)) for k in all_keys]
    single_neutral = {
        k: [r for r in rows if r["component_count"] == 1 and r["source_net_charge"] == 0]
        for k, rows in parents.items()
    }
    scopes = {"all_source_forms": parents,
              "single_component_net_neutral": {k: rs for k, rs in single_neutral.items() if rs}}
    counts = []
    closest = []
    for q in queries:
        mol = Chem.MolFromSmiles(q["parent_connectivity"])
        if mol is None or Chem.GetFormalCharge(mol) or len(Chem.GetMolFrags(mol)) != 1:
            raise ValueError(f"Unexpected query charge or fragment count: {q['molecule_id']}")
        tc = dict(zip(all_keys, DataStructs.BulkTanimotoSimilarity(MORGAN.GetFingerprint(mol), all_fps)))
        tags = {"molecule_id": q["molecule_id"], "group": q["group"]}
        for name, source in scopes.items():
            ranked = sorted(source, key=lambda k: (-tc[k], k))
            counts.append({**tags, "source_scope": name, "distinct_source_parents": len(source),
                           "exact_parent_matches": int(q["parent_connectivity"] in source),
                           "tc_ge_0_70": sum(tc[k] >= 0.70 for k in source),
                           "tc_ge_0_50": sum(tc[k] >= 0.50 for k in source),
                           "tc_0_50_to_lt_0_70": sum(0.50 <= tc[k] < 0.70 for k in source),
                           "best_tc": tc[ranked[0]],
                           "best_source_ids": "|".join(sorted(r["ID"] for r in source[ranked[0]]))})
            for rank, k in enumerate(ranked[:3], 1):
                for r in sorted(source[k], key=lambda v: v["ID"]):
                    closest.append({**tags, "source_scope": name, "parent_rank": rank,
                                    "tanimoto": tc[k], "source_parent_smiles": k,
                                    "source_id": r["ID"], "source_name": r["Name"],
                                    "source_SMILES": r["SMILES"], "source_InChIKey": r["InChIKey"],
                                    "source_components": r["component_count"],
                                    "source_net_charge": r["source_net_charge"],
                                    "source_charged_atoms": r["source_charged_atoms"],
                                    "source_logS_mol_L": r["Solubility"], "source_group": r["Group"],
                                    "source_SD": r["SD"], "source_occurrences": r["Ocurrences"]})
    scope_sizes = {n: {"source_rows": sum(map(len, src.values())), "distinct_parents": len(src)}
                   for n, src in scopes.items()}
    if (scope_sizes["all_source_forms"]["source_rows"] != manifest["aqsoldb_rows"]
            or any(row["exact_parent_matches"] for row in counts)):
        raise ValueError("Source coverage is inconsistent with the prior direct match review")
    summary = {"rdkit_version": rdBase.rdkitVersion,
               "inputs_sha256": {db.relative_to(EVIDENCE).as_posix(): digest(db), selected.name: digest(selected)},
               "scope_sizes": scope_sizes, "inchi_fallback_ids": fallback,
               "thresholds": [0.50, 0.70], "fingerprint": "Morgan radius 2; 2048 bits; achiral",
               "tie_order": "decreasing Tanimoto then canonical achiral parent SMILES lexicographic",
               "nearest_table": "Top three distinct parents per query and scope; all eligible source forms of each.",
               "coverage": counts}
    return {"candidate_coverage.csv": as_csv(counts), "nearest_sources.csv": as_csv(closest),
            "summary.json": json.dumps(summary, ensure_ascii=False, indent=2) + "\n"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify all published output bytes.")
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    for name, content in analyze().items():
        path = HERE / name
        if args.check:
            if path.read_bytes() != content.encode("utf-8"):
                raise ValueError(f"Stored output differs: {name}")
        else:
            path.write_bytes(content.encode("utf-8"))
        print(name)
