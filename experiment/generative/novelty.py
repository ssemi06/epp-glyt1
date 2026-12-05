"""Compare REINVENT4 samples with the structures and scaffolds in the ChEMBL 37 screen."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, rdBase

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
FULL = EXP / "full_library"
sys.path.insert(0, str(EXP))
from chemistry import scaffold_smiles, standardize_smiles
from screen import connectivity, fingerprint

KEYS = ("smiles", "connectivity", "scaffold")
NAMES = {"smiles": "isomeric", "connectivity": "connectivity", "scaffold": "scaffold"}


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def generated_variants():
    draws = pd.read_csv(OUT / "draws.csv", keep_default_na=False)
    audit = pd.read_csv(OUT / "draw_audit.csv", keep_default_na=False)
    by_draw = draws[["draw_id", "smiles"]].rename(columns={"smiles": "original"}).merge(
        audit, on="draw_id", validate="one_to_one")
    if len(by_draw) != len(draws) or len(by_draw) != len(audit) or not by_draw.original.eq(by_draw.raw_smiles).all():
        raise ValueError("Generation strings and draw audit differ")
    with rdBase.BlockLogs():
        parents = by_draw.original.map(standardize_smiles).fillna("")
    if not parents.eq(by_draw.smiles).all():
        raise ValueError("Independent standardization did not reproduce the draw audit")
    valid = by_draw.loc[parents.ne("")].sort_values("draw_id")
    variants = valid.drop_duplicates("smiles")[["draw_id", "molecule_id", *KEYS]].copy()
    variants["draw_count"] = variants.smiles.map(valid.smiles.value_counts())
    conn = variants.smiles.map(lambda s: connectivity(Chem.MolFromSmiles(s)))
    if (not conn.eq(variants.connectivity).all() or not variants.smiles.map(scaffold_smiles).eq(variants.scaffold).all()
            or variants.groupby("connectivity").molecule_id.nunique().max() != 1
            or variants.groupby("molecule_id").connectivity.nunique().max() != 1):
        raise ValueError("Generated compound identities and draw-to-parent assignments differ")
    return variants


def release_lookup(variants):
    manifest = json.loads((FULL / "results/score_manifest.json").read_text(encoding="utf8"))
    inventory = json.loads((FULL / "source_manifest.json").read_text(encoding="utf8"))
    controls = pd.read_csv(FULL / "selection/representatives_all_models.csv")
    controls["connectivity"] = controls.smiles.map(lambda s: connectivity(Chem.MolFromSmiles(s)))
    expected = dict(zip(controls.molecule_id, controls[list(KEYS)].itertuples(index=False, name=None), strict=True))
    controls_seen = set()
    keys = {key: set(variants[key]) | set(controls[key]) for key in KEYS}
    counts = {key: Counter() for key in KEYS}
    first = {key: {} for key in KEYS}
    n_rows = n_comparable = 0
    if (manifest["release"] != inventory["release"] or version("rdkit") != manifest["signature"]["software_versions"]["rdkit"]
            or manifest["signature"]["chemreps_sha256"] != inventory["structure_archive"]["sha256"]):
        raise ValueError("Release, RDKit version, or input structure snapshot differs from the screening archive")
    for shard in manifest["shards"]:
        path = FULL / "results" / shard["file"]
        if digest(path) != shard["sha256"]:
            raise ValueError(f"ChEMBL shard checksum mismatch for {path.name}")
        with gzip.open(path, "rt", encoding="utf8", newline="") as handle:
            reader = csv.reader(handle)
            header = next(reader)
            id_col, smi_col, conn_col, scaf_col, status_col = map(header.index, ["molecule_id", *KEYS, "score_status"])
            row_count = 0
            for row in reader:
                row_count += 1
                if row[status_col] != "scored":
                    continue
                fields = row[smi_col], row[conn_col], row[scaf_col]
                if not all(fields):
                    raise ValueError("Missing identity for a scored ChEMBL compound")
                n_comparable += 1
                cid = row[id_col]
                if cid in expected:
                    if fields != expected[cid] or cid in controls_seen:
                        raise ValueError("ChEMBL control structure mismatch or duplicate")
                    controls_seen.add(cid)
                for key, value in zip(KEYS, fields):
                    if value in keys[key]:
                        counts[key][value] += 1
                        numeric = int(cid[6:])
                        first[key][value] = min(first[key].get(value, numeric), numeric)
        if row_count != shard["rows"]:
            raise ValueError("Release shard row count differs")
        n_rows += row_count
    if (n_comparable != manifest["scored"] or n_rows != inventory["ids_with_canonical_smiles"]
            or n_rows != manifest["source_rows"] or controls_seen != set(expected)):
        raise ValueError("ChEMBL release reconciliation or known positive controls failed")
    for key, name in NAMES.items():
        variants[f"release_{name}_id_count"] = variants[key].map(lambda v: counts[key][v])
        variants[f"release_{name}_example_id"] = variants[key].map(lambda v: f"CHEMBL{first[key][v]}" if v in first[key] else "")
    if ((variants.release_isomeric_id_count > variants.release_connectivity_id_count).any()
            or (variants.release_connectivity_id_count > variants.release_scaffold_id_count).any()):
        raise ValueError("Inconsistent match counts across levels")
    return {"release": inventory["release"], "total_release_ids": inventory["distinct_compound_ids"],
            "canonical_smiles_ids": n_rows, "comparable_ids": n_comparable,
            "missing_smiles_ids": inventory["ids_without_canonical_smiles"], "processing_failures": n_rows-n_comparable,
            "shards_verified_by_sha256": len(manifest["shards"]), "positive_control_ids": sorted(controls_seen),
            "score_manifest_sha256": digest(FULL / "results/score_manifest.json"),
            "archive_sha256": manifest["signature"]["chemreps_sha256"], "rdkit_version": rdBase.rdkitVersion,
            "source_url": inventory["structure_archive"]["url"]}


def nearest_qualified(parents):
    qualified = pd.read_csv(FULL / "selection/qualified.csv.gz", usecols=["molecule_id", "smiles", "scaffold", "qualified_rank"])
    qualified = qualified.sort_values("qualified_rank").reset_index(drop=True)
    original = json.loads((FULL / "selection/selection_audit.json").read_text(encoding="utf8"))
    if (len(qualified) != original["passed_all_filters"] or not qualified.molecule_id.is_unique
            or qualified.qualified_rank.tolist() != list(range(1, len(qualified)+1))):
        raise ValueError("Incomplete reference panel")
    refs = [fingerprint(s) for s in qualified.smiles]
    neighbors = []
    for s in parents.smiles:
        similarities = np.array(DataStructs.BulkTanimotoSimilarity(fingerprint(s), refs))
        i = int(similarities.argmax())
        neighbors.append((qualified.at[i, "molecule_id"], similarities[i], int((similarities == similarities[i]).sum())))
    cols = ["nearest_qualified_id", "nearest_qualified_tanimoto", "nearest_qualified_tied_count"]
    parents[cols] = pd.DataFrame(neighbors, index=parents.index, columns=cols)
    train = pd.read_csv(EXP / "model_results/splits.csv").query("split == 'train'")
    parents["scaffold_in_qualified"] = parents.scaffold.isin(qualified.scaffold)
    parents["scaffold_in_training"] = parents.scaffold.isin(train.scaffold)
    return len(qualified)


def match():
    variants = generated_variants()
    audit = release_lookup(variants)
    parents = variants.drop_duplicates("connectivity").copy()
    parents["distinct_generated_isomeric_parents"] = parents.connectivity.map(variants.connectivity.value_counts())
    parents["draw_count"] = parents.connectivity.map(variants.groupby("connectivity").draw_count.sum())
    n_refs = nearest_qualified(parents)
    variants.to_csv(OUT / "novelty_variants.csv", index=False)
    parents.to_csv(OUT / "novelty.csv", index=False)
    audit.update({
        "draws_sha256": digest(OUT / "draws.csv"), "draw_audit_sha256": digest(OUT / "draw_audit.csv"),
        "match_rule": "Compare every generated standardized isomeric parent, stereo/isotope-blind connectivity, and achiral Murcko scaffold to the corresponding fields of every comparable ChEMBL 37 ID, including known actives and structures excluded by screening filters. Acyclic parents share ACYCLIC. Matching IDs count ChEMBL records before deduplication. Example is the lowest numeric ChEMBL ID.",
        "nearest_qualified_definition": f"Exact maximum achiral binary Morgan radius-2/2048-bit Tanimoto over the {n_refs} qualified ChEMBL parents. Equal maxima use the smallest qualified_rank. These are not nearest neighbors over the full release.",
        "generated_isomeric_parents": len(variants), "isomeric_parents_absent_from_release": int(variants.release_isomeric_id_count.eq(0).sum()),
        "generated_connectivities": len(parents), "connectivities_absent_from_release": int(parents.release_connectivity_id_count.eq(0).sum()),
        "qualified_panel_sha256": digest(FULL / "selection/qualified.csv.gz"), "training_splits_sha256": digest(EXP / "model_results/splits.csv"),
    })
    (OUT / "novelty_audit.json").write_text(json.dumps(audit, indent=2, allow_nan=False)+"\n", encoding="utf-8")


def summarize():
    matches = pd.read_csv(OUT / "novelty.csv", keep_default_na=False)
    scores = pd.read_csv(OUT / "scores.csv", keep_default_na=False)
    fields = ["molecule_id", *KEYS, "qualified", "representative"]
    both = matches.merge(scores[fields], on=["molecule_id", *KEYS], validate="one_to_one")
    if len(both) != len(scores) or len(both) != len(matches):
        raise ValueError("Generated score/novelty tables are not aligned")
    reference = pd.read_csv(FULL / "selection/qualified.csv.gz", usecols=["qualified_rank", "scaffold"]).sort_values("qualified_rank")
    reference_scaffolds = pd.factorize(reference.scaffold)[0]
    seed = json.loads((EXP / "model_protocol.json").read_text(encoding="utf8"))["seed"]
    repeats = 200
    rows, diversity = [], []
    for stage, frame in [("unique_generated_parents", both), ("qualified", both[both.qualified]), ("representative", both[both.representative])]:
        scaffold = frame.drop_duplicates("scaffold")
        similarities = frame.nearest_qualified_tanimoto
        rows.append({"stage": stage, "parents": len(frame), "scaffolds": len(scaffold),
                     "parents_absent_from_release": int(frame.release_connectivity_id_count.eq(0).sum()),
                     "scaffolds_absent_from_release": int(scaffold.release_scaffold_id_count.eq(0).sum()),
                     "parents_on_scaffolds_absent_from_release": int(frame.release_scaffold_id_count.eq(0).sum()),
                     "scaffolds_absent_from_qualified": int((~scaffold.scaffold_in_qualified).sum()),
                     "scaffolds_absent_from_training": int((~scaffold.scaffold_in_training).sum()),
                     "nearest_qualified_tanimoto_min": similarities.min(), "nearest_qualified_tanimoto_median": similarities.median(),
                     "nearest_qualified_tanimoto_max": similarities.max()})
        if stage == "representative" or len(frame) == 0:
            continue
        rng = np.random.default_rng(seed)
        counts = [len(np.unique(rng.choice(reference_scaffolds, size=len(frame), replace=False))) for _ in range(repeats)]
        diversity.append({"generated_stage": stage, "sampled_parents_per_group": len(frame), "generated_scaffolds": len(scaffold),
                          "reference": "ChEMBL37 qualified parents sampled uniformly without replacement",
                          "reference_population": len(reference), "repeats": repeats, "seed": seed,
                          "reference_scaffolds_min": min(counts), "reference_scaffolds_p025": np.quantile(counts, .025),
                          "reference_scaffolds_median": np.median(counts), "reference_scaffolds_p975": np.quantile(counts, .975),
                          "reference_scaffolds_max": max(counts)})
    pd.DataFrame(rows).to_csv(OUT / "novelty_by_stage.csv", index=False)
    pd.DataFrame(diversity).to_csv(OUT / "diversity_equal_n.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["match", "summarize", "all"], default="all", nargs="?")
    stage = parser.parse_args().stage
    if stage in ("match", "all"):
        match()
    if stage in ("summarize", "all"):
        summarize()
