"""Compare scaffold caps on the qualified parent population of the ChEMBL 37 screen."""

import argparse
import gzip
import json
import os
import sys
from itertools import combinations
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

import pandas as pd
from rdkit import Chem, DataStructs

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
ARCHIVE = EXP / "full_library/selection"
sys.path.insert(0, str(EXP / "full_library"))
from select_features import MORGAN


def load_parents():
    audit = json.loads((ARCHIVE / "selection_audit.json").read_text(encoding="utf-8"))
    pool = pd.read_csv(ARCHIVE / "qualified.csv.gz", index_col="molecule_id",
                       converters={"predicted_pIC50": float, "nearest_train_similarity": float})
    if (not pool.index.is_unique or len(pool) != audit["passed_all_filters"]
            or pool.scaffold.nunique() != audit["distinct_qualifying_scaffolds"]):
        raise ValueError("Qualified parent or scaffold counts disagree with the source audit")
    pool["numeric_id"] = pool.index.str.removeprefix("CHEMBL").astype(int)
    pool = pool.sort_values(["predicted_pIC50", "nearest_train_similarity", "numeric_id"],
                            ascending=[False, False, True])
    expected_order = list(range(1, len(pool) + 1))
    if pool.qualified_rank.tolist() != expected_order:
        raise ValueError("The replayed RF and nearest-train ranking differs from the archive")
    if not pool.within_scaffold_rank.equals(pool.groupby("scaffold").cumcount() + 1):
        raise ValueError("The replayed within-scaffold order differs from the archive")

    ro5 = pd.read_csv(EXP / "ro5_audit/qualified.csv.gz", index_col="molecule_id",
                      usecols=["molecule_id", "violation_count", "ro5_status"])
    if not ro5.index.is_unique or not pool.index.symmetric_difference(ro5.index).empty:
        raise ValueError("Ro5 and qualified parent ID sets differ")
    if (not ro5.violation_count.isin(range(5)).all()
            or not ro5.ro5_status.isin(["pass", "exclude"]).all()
            or not ro5.violation_count.le(1).equals(ro5.ro5_status.eq("pass"))):
        raise ValueError("Ro5 status must match the rule of at most one violation")
    pool = pool.join(ro5, validate="one_to_one")
    motif, = pd.read_csv(EXP / "full_library/figures/structure_features.csv").candidate_motif_smiles.dropna().unique()
    query = Chem.MolFromSmiles(motif)
    pool["common_motif_present"] = [Chem.MolFromSmiles(s).HasSubstructMatch(query) for s in pool.smiles]
    return pool, audit


SCENARIOS = [
    ("archived_cap1", False, 1), ("cap_only_2", False, 2), ("cap_only_3", False, 3),
    ("ro5_cap1", True, 1), ("ro5_cap2", True, 2), ("ro5_cap3", True, 3),
]


def evaluate(pool, audit):
    limit = json.loads((EXP / "screening/protocol.json").read_text(encoding="utf-8"))["max_representatives"]
    decisions = pool[["qualified_rank", "scaffold", "within_scaffold_rank", "seen_training_scaffold",
                      "common_motif_present", "violation_count", "ro5_status"]].copy()
    ro5_pass = pool.loc[pool.ro5_status == "pass"]
    after_ro5_rank = ro5_pass.groupby("scaffold").cumcount() + 1
    decisions["within_scaffold_rank_after_ro5"] = after_ro5_rank.reindex(pool.index).astype("Int64")
    counts, representatives, pairs = [], [], []

    for scenario, use_ro5, cap in SCENARIOS:
        eligible = ro5_pass if use_ro5 else pool
        within = after_ro5_rank if use_ro5 else pool.within_scaffold_rank
        retained = eligible.loc[within <= cap]
        selected = retained.head(limit)
        status_column = "primary_cap3_status" if scenario == "ro5_cap3" else scenario + "_status"
        decisions[status_column] = "excluded_ro5"
        decisions.loc[eligible.index, status_column] = "excluded_scaffold_cap"
        decisions.loc[retained.index, status_column] = "retained"
        decisions.loc[selected.index, status_column] = "selected"

        retained_counts = retained.groupby("scaffold").size()
        if not retained_counts.equals(eligible.groupby("scaffold").size().clip(upper=cap)):
            raise ValueError(f"Unexpected representatives-per-scaffold in {scenario}")
        if scenario == "archived_cap1" and selected.index.tolist() != audit["selected_ids"]:
            raise ValueError("Replayed cap-one leaders do not match published candidates")
        top = selected[["qualified_rank", "scaffold", "predicted_pIC50", "nearest_train_similarity",
                        "violation_count", "common_motif_present"]].copy()
        top.insert(0, "panel_rank", range(1, len(top) + 1))
        top.insert(0, "scenario", scenario)
        representatives.append(top.reset_index())
        fps = {idx: MORGAN.GetFingerprint(Chem.MolFromSmiles(smiles))
               for idx, smiles in selected.smiles.items()}
        similarities = []
        for (a, fp_a), (b, fp_b) in combinations(fps.items(), 2):
            sim = DataStructs.TanimotoSimilarity(fp_a, fp_b)
            similarities.append(sim)
            pairs.append({"scenario": scenario, "molecule_a": a, "molecule_b": b, "morgan_tanimoto": sim})
        counts.append({
            "scenario": scenario, "require_ro5": use_ro5, "cap_per_scaffold": cap,
            "qualified_parents": len(pool), "excluded_ro5": len(pool) - len(eligible),
            "input_parents": len(eligible), "input_scaffolds": eligible.scaffold.nunique(),
            "excluded_scaffold_cap": len(eligible) - len(retained),
            "retained_parents": len(retained), "retained_scaffolds": len(retained_counts),
            "retained_novel_scaffolds": retained.loc[~retained.seen_training_scaffold, "scaffold"].nunique(),
            "scaffolds_with_1_retained": int((retained_counts == 1).sum()),
            "scaffolds_with_2_retained": int((retained_counts == 2).sum()),
            "scaffolds_with_3_retained": int((retained_counts == 3).sum()),
            "retained_with_common_motif": int(retained.common_motif_present.sum()),
            "top3_scaffolds": selected.scaffold.nunique(),
            "top3_with_common_motif": int(selected.common_motif_present.sum()),
            "mean_top3_tanimoto": mean(similarities), "min_top3_tanimoto": min(similarities),
            "max_top3_tanimoto": max(similarities),
        })
    return {"counts.csv": pd.DataFrame(counts), "representatives.csv": pd.concat(representatives),
            "pairwise.csv": pd.DataFrame(pairs), "parent_decisions.csv.gz": decisions.reset_index()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Recompute in a temporary folder and compare artifacts")
    args = parser.parse_args()
    tables = evaluate(*load_parents())
    with TemporaryDirectory(dir=OUT) as staging:
        for name, data in tables.items():
            gzipped = name.endswith(".gz")
            compression = {"method": "gzip", "mtime": 0} if gzipped else None
            dst = Path(staging) / name
            data.to_csv(dst, index=False, compression=compression, lineterminator="\n")
            if args.check:
                if gzipped:
                    with gzip.open(dst, "rb") as actual, gzip.open(OUT / name, "rb") as saved:
                        same = actual.read() == saved.read()
                else:
                    same = dst.read_bytes() == (OUT / name).read_bytes()
                if not same:
                    raise ValueError(f"Saved output differs from replay: {name}")
        if not args.check:
            for name in tables:
                os.replace(Path(staging) / name, OUT / name)
    print(tables["counts.csv"][["scenario", "input_parents", "retained_parents", "retained_scaffolds"]].to_string(index=False))


if __name__ == "__main__":
    main()
