"""Audit measured human GlyT1 uptake for the proposed pair and replay the same-assay test-set comparison."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import re
from statistics import median
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[2]
sys.path.insert(0, str(EXP))
from glyt2_selectivity.lead_measurements.check import SOURCES, load_rows, parent_key  # noqa: E402

TARGET = "CHEMBL2337"
CANDIDATES = {"a": "CHEMBL4575765", "b": "CHEMBL4545680"}
SNAPSHOT = HERE / "public_sources_2026-12-03.json.gz"
CONTROL = "CHEMBL213394"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def inspect_sources(sources, candidates):
    controls = {r["molecule_id"]: r for r in load_rows(EXP / "model_results/predictions.csv")}
    control_key = parent_key(controls[CONTROL]["smiles"])
    keys = {name: candidate["parent_inchikey"] for name, candidate in candidates.items()}
    local_counts, positive = [], {}
    public = sources["bdb_target"]["data"]
    if not public or {r["query"] for r in public} != {"Sodium- and chloride-dependent glycine transporter 1"}:
        raise ValueError("Unexpected target in the BindingDB response")
    tables = [(source, field, load_rows(EXP / source)) for source, _, field in SOURCES]
    tables.append(("BindingDB_P48067", "smile", public))
    id_fields = (
        "molecule_id",
        "molecule_chembl_id",
        "parent_molecule_chembl_id",
        "glyt1_molecule_ids",
        "glyt2_molecule_ids",
        "cid",
    )
    for source, field, records in tables:
        counts = {name: Counter(exact_parent=0, same_connectivity=0, id_matches=0) for name in candidates}
        structures = Counter()
        for row in records:
            key = parent_key(row.get(field) or "")
            structures[key] += 1
            ids = {token for f in id_fields for token in re.split(r"[|,;\s]+", str(row.get(f) or ""))}
            for name, expected in keys.items():
                counts[name]["exact_parent"] += key == expected
                counts[name]["same_connectivity"] += bool(key and key[:14] == expected[:14])
                counts[name]["id_matches"] += bool(ids & {name, str(candidates[name]["pubchem_cid"])})
        positive[source] = structures[control_key]
        local_counts.append(
            {
                "source": source,
                "rows": len(records),
                "readable_structures": len(records) - structures[None],
                "by_candidate": counts,
            }
        )
    if not positive["data/raw/glyt1_activities.json.gz"] or not positive["BindingDB_P48067"]:
        raise ValueError("Known GlyT1 compound was not recovered by the structure search")
    return local_counts, {
        "molecule_id": CONTROL,
        "parent_inchikey": control_key,
        "structure_matches": positive,
    }


def public_records():
    with gzip.open(SNAPSHOT, "rt", encoding="utf-8") as f:
        snapshot = json.load(f)
    sources = snapshot["sources"]
    ranked = {
        r["molecule_id"]: r
        for r in load_rows(HERE.parent / "parents.csv.gz")
        if r["molecule_id"] in CANDIDATES.values()
    }
    candidates, assays = {}, []
    for code, mid in CANDIDATES.items():

        def data(suffix):
            return sources[code + "_" + suffix]["data"]

        mol = data("ch_mol")
        (prop,) = data("pc_identity")["PropertyTable"]["Properties"]
        score = ranked[mid]
        key = parent_key(score["smiles"])
        if (
            mol["id"] != mid
            or mol["hierarchy"]["parent_chembl_id"] != mid
            or not key
            == mol["structure"]["standard_inchi_key"]
            == prop["InChIKey"]
            == parent_key(prop["SMILES"])
            or data("ch_connect") != [{"id": mid, "key": key}]
            or data("ch_exact") != data("ch_connect")
            or data("ch_child") != [{"id": mid, "parent": mid}]
        ):
            raise ValueError(f"Resolve compound identity or related ChEMBL structures for {mid}")
        cid = prop["CID"]
        related = []
        for other in data("pc_related")["IdentifierList"]["CID"]:
            if other == cid:
                continue
            (props,) = sources[f"s{other}_pc_id"]["data"]["PropertyTable"]["Properties"]
            record = sources[f"s{other}_pc_assay"]["data"]
            if (
                props["InChIKey"][:14] != key[:14]
                or props["InChIKey"] == key
                or not isinstance(record, dict)
                or record.get("Fault", {}).get("Code") != "PUGREST.NotFound"
            ):
                raise ValueError("Review related stereochemical or assay records")
            related.append(
                {
                    "cid": other,
                    "name": props["IUPACName"],
                    "inchikey": props["InChIKey"],
                    "pubchem_assay_count": 0,
                }
            )
        chembl = data("ch_activity")
        if chembl != data("ch_parent_activity") or chembl["total"] != len(chembl["rows"]):
            raise ValueError("The parent and direct ChEMBL activity records must be reviewed together")
        pc = data("pc_assays")
        assigned = set()
        for row in chembl["rows"]:
            (match,) = [a for a in pc if a["title_sha256"] == row["title_sha256"]]
            fields = match["fields"]
            if row["molecule_chembl_id"] != mid or str(cid) != fields["CID"] or fields["AID"] in assigned:
                raise ValueError("Ambiguous compound or assay cross-reference")
            if (
                row["target_chembl_id"] == TARGET
                or row["target_mention"]
                or match["target_mention"]
                or fields["Target Accession"] == "P48067"
                or fields["Target GeneID"] == "6536"
            ):
                raise ValueError(
                    f"Review potential target record {row['activity_id']} before assigning a concentration"
                )
            assigned.add(fields["AID"])
            assays.append(
                {
                    "candidate": mid,
                    "chembl_activity_id": row["activity_id"],
                    "chembl_assay_id": row["assay_chembl_id"],
                    "pubchem_aid": fields["AID"],
                    "document": row["document_chembl_id"],
                    "target_id": row["target_chembl_id"],
                    "target_name": row["target_pref_name"],
                    "endpoint": row["standard_type"],
                    "relation": row["standard_relation"],
                    "value": row["standard_value"],
                    "units": row["standard_units"],
                    "text": row["standard_text_value"],
                }
            )
        if len(assigned) != len(pc):
            raise ValueError("Review remaining PubChem assay records")
        candidates[mid] = {
            "pubchem_cid": cid,
            "parent_inchikey": key,
            "smiles": score["smiles"],
            "RF_pIC50": float(score["RF"]),
            "Chemprop_pIC50": float(score["Chemprop"]),
            "reported_human_GlyT1_uptake_IC50_nM": None,
            "undefined_atom_stereocenters": prop["UndefinedAtomStereoCount"],
            "related_structures": related,
            "distinct_compound_assays": len(assigned),
            "bindingdb_compound_hits": int(data("bdb")["bdb.hit"]),
            "europe_pmc_target_alias_hits": data("epmc")["hitCount"],
        }
    local, control = inspect_sources(sources, candidates)
    if any(any(counts.values()) for s in local for counts in s["by_candidate"].values()) or any(
        c["bindingdb_compound_hits"] or c["europe_pmc_target_alias_hits"] for c in candidates.values()
    ):
        raise ValueError("Review newly matched sources before reporting a missing measurement")
    return {
        "date": snapshot["date"],
        "release": sources["ch_status"]["data"]["chembl_db_version"],
        "candidates": candidates,
        "public_assays": assays,
        "sources_checked_by_structure": local,
        "positive_lookup_control": control,
        "patent_table": sources["patent_C10"]["data"],
    }, candidates


def direction(delta):
    if abs(delta) < 1e-9:
        return 0
    return 1 if delta > 0 else -1


def same_assay_comparison(candidates):
    audited = {r["assay_chembl_id"]: r for r in load_rows(EXP / "data/assay_audit.csv")}
    measurements = {str(r["activity_id"]): r for r in load_rows(EXP / "data/raw/glyt1_activities.json.gz")}
    curated = {r["smiles"]: r for r in load_rows(EXP / "data/curated.csv")}
    test = [r for r in load_rows(EXP / "model_results/predictions.csv") if r["split"] == "test"]
    if len({r["smiles"] for r in test}) != len(test):
        raise ValueError("Repeated structure in the scaffold test set")
    groups = defaultdict(list)
    for r in test:
        lab = curated[r["smiles"]]
        aid = lab["assay_id"]
        meta = audited[aid]
        if (
            meta["review"] != "accepted_direct_human_uptake"
            or meta["document_chembl_id"] != lab["document_id"]
        ):
            raise ValueError("Expected a reviewed human GlyT1 uptake assay")
        rows = [measurements[i] for i in lab["activity_ids"].split("|")]
        if any(
            a["target_chembl_id"] != TARGET
            or a["assay_chembl_id"] != aid
            or a["document_chembl_id"] != lab["document_id"]
            or parent_key(a["canonical_smiles"]) != parent_key(r["smiles"])
            or (a["standard_type"], a["standard_relation"], a["standard_units"]) != ("IC50", "=", "nM")
            for a in rows
        ):
            raise ValueError("Incompatible raw IC50 record in the comparator")
        observed = median(9 - math.log10(float(a["standard_value"])) for a in rows)
        if (
            not math.isclose(observed, float(r["pIC50"]), rel_tol=0, abs_tol=6e-10)
            or lab["molecule_id"] != r["molecule_id"]
        ):
            raise ValueError("Raw activity does not reproduce the test label")
        groups[aid].append(
            {
                **r,
                "observed": observed,
                "activity_ids": lab["activity_ids"],
                "nM_records": "|".join(str(a["standard_value"]) for a in rows),
            }
        )
    first, second = [candidates[x] for x in CANDIDATES.values()]
    margins = {m: abs(first[m + "_pIC50"] - second[m + "_pIC50"]) for m in ("RF", "Chemprop")}
    pairs, counts = [], []
    for aid, items in sorted(groups.items()):
        tally = Counter(
            pairs=0,
            discordant=0,
            rf_correct=0,
            chemprop_correct=0,
            measured_tie_if_discordant=0,
            both_margins_if_discordant=0,
        )
        for a, b in combinations(sorted(items, key=lambda x: int(x["molecule_id"][6:])), 2):
            diff = {k: float(a[k]) - float(b[k]) for k in ("RandomForest", "Chemprop", "observed")}
            rf, cp, obs = (direction(diff[k]) for k in ("RandomForest", "Chemprop", "observed"))
            discordant = rf * cp == -1
            as_large = (
                discordant
                and abs(diff["RandomForest"]) >= margins["RF"]
                and abs(diff["Chemprop"]) >= margins["Chemprop"]
            )
            tally["pairs"] += 1
            if discordant:
                tally["discordant"] += 1
                tally["rf_correct"] += rf == obs
                tally["chemprop_correct"] += cp == obs
                tally["measured_tie_if_discordant"] += obs == 0
                tally["both_margins_if_discordant"] += int(as_large)
            pairs.append(
                {
                    "assay_id": aid,
                    "document_id": audited[aid]["document_chembl_id"],
                    "molecule_a": a["molecule_id"],
                    "molecule_b": b["molecule_id"],
                    "activity_ids_a": a["activity_ids"],
                    "activity_ids_b": b["activity_ids"],
                    "raw_IC50_nM_a": a["nM_records"],
                    "raw_IC50_nM_b": b["nM_records"],
                    "observed_delta_pIC50": diff["observed"],
                    "RF_delta_pIC50": diff["RandomForest"],
                    "Chemprop_delta_pIC50": diff["Chemprop"],
                    "models_disagree": discordant,
                    "correct_if_discordant": (
                        "RF" if rf == obs else "Chemprop" if cp == obs else "measured_tie"
                    )
                    if discordant
                    else "",
                    "both_differences_at_least_candidate_pair": as_large,
                }
            )
        counts.append({"assay_id": aid, "molecules": len(items), **tally})
    totals = {k: sum(r[k] for r in counts) for k in tally}
    return {
        "test_molecules": len(test),
        "assays": len(groups),
        "assays_with_pairs": sum(r["pairs"] > 0 for r in counts),
        "candidate_abs_differences_pIC50": margins,
        "overall": totals,
        "per_assay": counts,
    }, pairs


def main(output):
    report, candidates = public_records()
    comparison, pairs = same_assay_comparison(candidates)
    report["same_assay_test"] = comparison
    source_paths = [EXP / p for p, _, _ in SOURCES] + [
        EXP / "model_results/predictions.csv",
        EXP / "data/assay_audit.csv",
        EXP / "data/curated.csv",
        HERE.parent / "parents.csv.gz",
        SNAPSHOT,
    ]
    report["input_sha256"] = {p.relative_to(EXP).as_posix(): digest(p) for p in source_paths}
    (output / "measurement_review.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    with (output / "same_assay_pairs.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(pairs[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(pairs)
    print(comparison["overall"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="Recompute the two outputs and verify their hashes"
    )
    args = parser.parse_args()
    with TemporaryDirectory(dir=HERE) as temp:
        output = Path(temp)
        main(output)
        for path in output.iterdir():
            if args.check:
                if digest(path) != digest(HERE / path.name):
                    raise ValueError(f"Changed result: {path.name}")
            else:
                path.replace(HERE / path.name)
    if args.check:
        print("Verified the measured-source review and every same-assay comparison.")
