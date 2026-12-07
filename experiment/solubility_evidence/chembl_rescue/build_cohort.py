"""Recover the frozen RF population that failed ESOL alone, retaining its scored input structures."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import version
from pathlib import Path

from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
FULL = EXP / "full_library"
DECISIONS = FULL / "selection/id_decisions.csv.gz"
BASELINE = FULL / "selection/qualified.csv.gz"
RF_MANIFEST = FULL / "results/score_manifest.json"
RO5 = EXP / "ro5_audit/id_ro5.csv.gz"
OMISSION = EXP / "filter_ablation/esol_summary.json"
sys.path.insert(0, str(EXP))
from screen import RULE, connectivity, descriptors


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def rows(path):
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as source:
        yield from csv.DictReader(source)


def rf_matches(shard, ids):
    path = RF_MANIFEST.parent / shard["file"]
    if digest(path) != shard["sha256"]:
        raise ValueError(f"RF score shard checksum differs: {path.name}")
    with gzip.open(path, "rt", encoding="utf-8", newline="") as source:
        reader = csv.reader(source)
        fields = next(reader)
        if fields[0] != "molecule_id":
            raise ValueError(f"Unexpected RF schema: {path.name}")
        return [dict(zip(fields, row, strict=True)) for row in reader if row[0] in ids]


def evaluate():
    manifest = json.loads(RF_MANIFEST.read_text(encoding="utf-8"))
    previous = json.loads(OMISSION.read_text(encoding="utf-8"))
    if version("rdkit") != manifest["signature"]["software_versions"]["rdkit"]:
        raise ValueError("Use the RDKit version from the original RF screen to recompute descriptors")
    targets = [r["molecule_id"] for r in rows(DECISIONS)
               if r["decision"] == "failed_physicochemical" and r["failed_property_rules"] == "esol_logS"]
    ids = set(targets)
    if len(ids) != len(targets) or len(ids) != previous["additional_parents"] or len(ids) != 16888:
        raise ValueError("Decision ledger disagrees with the previous conditional gate count")
    with ThreadPoolExecutor(max_workers=4) as pool:
        matched = [r for block in pool.map(lambda shard: rf_matches(shard, ids), manifest["shards"]) for r in block]
    if len(matched) != len(ids) or {r["molecule_id"] for r in matched} != ids:
        raise ValueError("The RF archives do not cover every target ID exactly once")
    ro5_rows = [r for r in rows(RO5) if r["molecule_id"] in ids]
    ro5 = {r["molecule_id"]: r for r in ro5_rows}
    if len(ro5_rows) != len(ids) or ro5.keys() != ids:
        raise ValueError("Unmatched ID in the original Ro5 audit")
    result = []
    for r in sorted(matched, key=lambda row: int(row["molecule_id"][6:])):
        mid = r["molecule_id"]
        lipinski = ro5[mid]
        mol = Chem.MolFromSmiles(r["smiles"])
        if mol is None or r["score_status"] != "scored" or r["chemical_scope"] != "in_scope" or r["annotation_issue"]:
            raise ValueError(f"Invalid archived RF input for {mid}")
        props = descriptors(mol)
        if (connectivity(mol) != r["connectivity"] or lipinski["ro5_status"] != "pass"
                or props["esol_logS"] >= RULE["min_esol_logS_mol_L"] or props["mw_da"] > RULE["max_mw_da"]
                or props["tpsa_A2"] > RULE["max_tpsa_A2"] or not RULE["min_logP"] <= props["logP"] <= RULE["max_logP"]):
            raise ValueError(f"Structure or conditional gate mismatch for {mid}")
        if not math.isclose(float(lipinski["mw_da"]), props["mw_da"], abs_tol=.001) or not math.isclose(
                float(lipinski["logP"]), props["logP"], abs_tol=.0001):
            raise ValueError(f"Recomputed MW or logP differs from the Ro5 ledger for {mid}")
        result.append(dict(molecule_id=mid, smiles=r["smiles"], scaffold=r["scaffold"],
                           predicted_pIC50=r["predicted_pIC50"], nearest_train_similarity=r["nearest_train_similarity"],
                           esol_logS=props["esol_logS"], parent_connectivity=r["connectivity"],
                           nearest_train_id=r["nearest_train_id"], bitopertin_similarity=r["bitopertin_similarity"],
                           mw_da=props["mw_da"], logP=props["logP"], tpsa_A2=props["tpsa_A2"],
                           hba=lipinski["hba"], hbd=lipinski["hbd"], ro5_violations=lipinski["violation_count"],
                           ro5_status=lipinski["ro5_status"]))
    baseline = list(rows(BASELINE))
    base_keys = {connectivity(Chem.MolFromSmiles(r["smiles"])) for r in baseline}
    new_keys = {r["parent_connectivity"] for r in result}
    if (len(baseline) != previous["before"] or len(base_keys) != len(baseline) or len(new_keys) != len(ids)
            or not ids.isdisjoint({r["molecule_id"] for r in baseline}) or not new_keys.isdisjoint(base_keys)):
        raise ValueError("Overlapping or duplicate structures in the baseline or rescue cohort")
    text = io.StringIO(newline="")
    writer = csv.DictWriter(text, fieldnames=list(result[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
    compressed = io.BytesIO()
    with gzip.GzipFile(fileobj=compressed, mode="wb", filename="", mtime=0) as stream:
        stream.write(text.getvalue().encode("utf-8"))
    payload = compressed.getvalue()
    sources = [DECISIONS, RF_MANIFEST, RO5, BASELINE, OMISSION, EXP / "screen.py", EXP / "screening/protocol.json"]
    meta = dict(scope="ChEMBL 37 RF path, sole failed physicochemical criterion ESOL, all Ro5 pass",
                order="numeric ChEMBL ID ascending", rdkit=rdBase.rdkitVersion,
                rf_shards_verified=len(manifest["shards"]), rf_run_signature=manifest["run_signature"],
                rescue_parents=len(ids), baseline_parents=len(base_keys), parent_union=len(new_keys | base_keys),
                shared_parent_connectivities=0, shared_ids=0,
                rescue_scaffolds=len({r["scaffold"] for r in result}),
                rescue_ro5_violation_counts=dict(sorted(Counter(r["ro5_violations"] for r in result).items())),
                inputs_sha256={f.relative_to(EXP).as_posix(): digest(f) for f in sources},
                cohort_csv_gz_sha256=hashlib.sha256(payload).hexdigest())
    return {"cohort.csv.gz": payload, "cohort_manifest.json": (json.dumps(meta, indent=2) + "\n").encode()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify stored files against a full recomputation")
    args = parser.parse_args()
    for name, content in evaluate().items():
        output = HERE / name
        if args.check:
            if output.read_bytes() != content:
                raise ValueError(f"Stored file differs: {name}")
        else:
            tmp = output.with_name(output.name + ".tmp")
            tmp.write_bytes(content)
            tmp.replace(output)
    print("Verified 16,888 unique ESOL-only excluded parents and their original structures", flush=True)
