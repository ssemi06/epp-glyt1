"""Generate the frozen scaffold holdouts and characterize their coverage of the curated dataset."""

import hashlib
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
import model


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sample_scaffolds(frame, plan, seed):
    sizes = frame.groupby("scaffold", sort=True).size()
    names, weights = sizes.index.to_numpy(), sizes.to_numpy()
    rng = np.random.default_rng(seed)
    nval = plan["scaffold_counts"]["validation"]
    ntest = plan["scaffold_counts"]["test"]
    for draw in range(1, 1_000_001):
        order = rng.permutation(len(names))
        val = order[:nval]
        test = order[nval:nval + ntest]
        if (weights[val].sum() == plan["split_counts"]["validation"]
                and weights[test].sum() == plan["split_counts"]["test"]):
            assignments = pd.Series("train", index=sizes.index)
            assignments.loc[names[val]] = "validation"
            assignments.loc[names[test]] = "test"
            return frame.scaffold.map(assignments), draw
    raise RuntimeError(f"No size-matched partition within one million draws for seed {seed}")


def main():
    plan = json.loads((HERE / "protocol.json").read_bytes())
    for name, expected in plan["sources_sha256"].items():
        if digest(EXP / name) != expected:
            raise ValueError(f"Frozen source file changed: {name}")
    source = pd.read_csv(EXP / "data/curated.csv", keep_default_na=False).sort_values("smiles").reset_index(drop=True)
    original = pd.read_csv(EXP / "model_results/splits.csv", keep_default_na=False)
    meta = ["molecule_id", "smiles", "scaffold", "pIC50"]
    pd.testing.assert_frame_equal(original[meta], source[meta], check_exact=True)
    if source.molecule_id.duplicated().any() or source.smiles.duplicated().any() or source.scaffold.eq("").any():
        raise ValueError("Missing scaffold or duplicate molecule in curated data")
    original_assign = model.split_by_scaffold(source)
    if not np.array_equal(original.split, original_assign):
        raise ValueError("Original split function does not reproduce the archived assignments")

    frames, context, attempts, old_tests = [], [], {}, []
    panel = {}
    def register(seed, assigned):
        panel[seed] = source.loc[assigned.eq("test"), ["molecule_id", "scaffold"]]
        for split in plan["split_counts"]:
            part, train = source[assigned.eq(split)], source[assigned.eq("train")]
            if (len(part) != plan["split_counts"][split]
                    or part.scaffold.nunique() != plan["scaffold_counts"][split]):
                raise ValueError(f"Unexpected molecules or scaffolds: {seed}, {split}")
            context.append({"split_seed": seed, "split": split, "n": len(part), "n_scaffolds": part.scaffold.nunique(),
                            "n_active": part.pIC50.ge(plan["active_cutoff_pIC50"]).sum(),
                            "largest_scaffold_n": part.scaffold.value_counts().max(),
                            "n_documents": part.document_id.nunique(),
                            "documents_shared_with_train": len(set(part.document_id) & set(train.document_id)),
                            "n_assays": part.assay_id.nunique(),
                            "assays_shared_with_train": len(set(part.assay_id) & set(train.assay_id))})

    register(plan["reference_seed"], original_assign)
    for seed in plan["split_seeds"]:
        assigned, attempts[seed] = sample_scaffolds(source[["scaffold"]], plan, seed)
        data = source[meta].assign(split_seed=seed, split=assigned)
        if data.groupby("scaffold").split.nunique().max() != 1 or assigned.isna().any():
            raise ValueError(f"Split leakage: {seed}")
        frames.append(data[["split_seed", *meta, "split"]])
        register(seed, assigned)
        # The historical allocator exposes its RNG seed only as a module global.
        previous = model.SEED
        try:
            model.SEED = seed
            old = model.split_by_scaffold(source)
        finally:
            model.SEED = previous
        old_tests.append(set(source.loc[old.eq("test"), "molecule_id"]))

    out = pd.concat(frames, ignore_index=True)
    coverage = pd.crosstab([out.molecule_id, out.scaffold], out.split).reset_index()
    if not coverage[["train", "validation", "test"]].sum(axis=1).eq(len(plan["split_seeds"])).all():
        raise ValueError("Incomplete assignments")
    overlap = []
    for a, b in combinations(panel, 2):
        row = {"seed_a": a, "seed_b": b, "includes_reference": plan["reference_seed"] in (a, b)}
        for field in ["molecule_id", "scaffold"]:
            left, right = set(panel[a][field]), set(panel[b][field])
            row[field + "_intersection"] = len(left & right)
            row[field + "_jaccard"] = len(left & right) / len(left | right)
        overlap.append(row)
    overlaps = pd.DataFrame(overlap)
    if overlaps.molecule_id_jaccard.eq(1).any():
        raise ValueError("Duplicate held-out set")
    covered = coverage.test.gt(0)
    old_union = set.union(*old_tests)
    old_common = set.intersection(*old_tests)
    audit = {"protocol_sha256": digest(HERE / "protocol.json"), "seeds": plan["split_seeds"],
             "accepted_draw_index": attempts, "reference_seed": plan["reference_seed"],
             "distinct_molecules": len(coverage), "distinct_scaffolds": coverage.scaffold.nunique(),
             "distinct_test_molecules": int(covered.sum()), "distinct_test_scaffolds": coverage[covered].scaffold.nunique(),
             "test_molecules_in_every_repeat": int(coverage.test.eq(len(frames)).sum()),
             "historical_allocator_on_same_seeds": {"distinct_test_molecules": len(old_union),
                 "test_molecules_in_every_repeat": len(old_common),
                 "unique_test_sets": len({frozenset(x) for x in old_tests})}}
    for name, frame in [("split_context.csv", pd.DataFrame(context)), ("split_overlap.csv", overlaps),
                        ("split_coverage.csv", coverage), ("splits.csv", out)]:
        tmp = HERE / (name + ".tmp")
        frame.to_csv(tmp, index=False)
        tmp.replace(HERE / name)
    audit["splits_sha256"] = digest(HERE / "splits.csv")
    (HERE / "split_audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
