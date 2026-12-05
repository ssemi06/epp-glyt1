"""Find the first 50%, 75% and 80% structural-coverage crossings without docking."""

import numpy as np
import pandas as pd

from coverage import HERE, load_inputs, neighborhoods


def main():
    _, pool, selected, fingerprints = load_inputs()
    graph = neighborhoods(fingerprints)
    scaffold, names = pd.factorize(pool.scaffold, sort=False)
    used_scaffold = np.zeros(len(names), dtype=bool)
    used_scaffold[scaffold[selected]] = True
    uncovered = np.asarray(graph[selected].getnnz(axis=0)).ravel() == 0
    gains = graph @ uncovered.astype(np.int32)
    seen = len(pool) - int(uncovered.sum())
    initial = int(selected.sum())
    archived = pd.read_csv(HERE / "policy_picks.csv").query(
        "policy == 'max_coverage_new_scaffold'").set_index("total_after_addition").sort_index()
    targets = [50, 75, 80]
    rows = []
    for size in range(initial + 1, len(pool) + 1):
        available = np.flatnonzero(~used_scaffold[scaffold])
        if not len(available):
            break
        index = available[np.argmax(gains[available])]
        neighbors = graph.indices[graph.indptr[index]:graph.indptr[index + 1]]
        new = neighbors[uncovered[neighbors]]
        if gains[index] != len(new):
            raise ValueError("Sparse neighbor count and incremental gain disagree.")
        if not len(new):
            # A zero-gain step can only reduce the fraction covered among unselected parents.
            break
        before = seen - (size - 1)
        seen += len(new)
        gains -= np.asarray(graph[new].sum(axis=0, dtype=np.int32)).ravel()
        uncovered[new] = False
        used_scaffold[scaffold[index]] = True
        covered_remaining = seen - size
        remaining = len(pool) - size
        if size in archived.index:
            reference = archived.loc[size]
            if pool.molecule_id.iat[index] != reference.molecule_id or seen != reference.covered_all_t0_5:
                raise ValueError(f"Mismatch against saved greedy path at panel size {size}.")
        if targets and 100 * covered_remaining >= targets[0] * remaining:
            target = targets.pop(0)
            if 100 * before >= target * (remaining + 1):
                raise ValueError(f"Coverage target {target}% already met at prior panel size.")
            rows.append({"target_pct": target, "total_panel": size, "new_docks": size - initial,
                         "distinct_scaffolds": int(used_scaffold.sum()), "covered_remaining": covered_remaining,
                         "remaining_parents": remaining, "coverage_pct_remaining": 100 * covered_remaining / remaining,
                         "previous_pct_remaining": 100 * before / (remaining + 1)})
        if not targets and size >= archived.index.max():
            break
    if size < archived.index.max():
        raise ValueError("Failed to reproduce the entire saved greedy path.")
    if targets:
        raise RuntimeError(f"Unreachable targets {targets}, last panel {size - 1} with {seen} covered parents.")
    output = pd.DataFrame(rows)
    output.to_csv(HERE / "stronger_coverage_targets.csv", index=False)
    print(output.to_string(index=False))


if __name__ == "__main__":
    main()
