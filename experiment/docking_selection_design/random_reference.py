"""Uniform random additions at matched panel sizes; summarize variability over 20 fixed seeds."""
import numpy as np
import pandas as pd
from rdkit import DataStructs

from coverage import BUDGETS, CUTOFFS, HERE, load_inputs


def main():
    _, frame, initial, fps = load_inputs()
    initial_best = np.zeros(len(frame))
    for i in np.flatnonzero(initial):
        np.maximum(initial_best, DataStructs.BulkTanimotoSimilarity(fps[i], fps), out=initial_best)
    candidate = np.flatnonzero(~initial)
    trials = []
    for seed in range(20261122, 20261142):
        order = np.random.default_rng(seed).choice(candidate, max(BUDGETS) - initial.sum(), replace=False)
        best, selected = initial_best.copy(), initial.copy()
        for size, i in enumerate(order, int(initial.sum()) + 1):
            np.maximum(best, DataStructs.BulkTanimotoSimilarity(fps[i], fps), out=best)
            selected[i] = True
            if size in BUDGETS:
                row = {"seed": seed, "total_docked_proposed": size,
                       "unique_murcko_scaffolds": frame.loc[selected, "scaffold"].nunique()}
                for cutoff in CUTOFFS:
                    suffix = f"{cutoff:.1f}".replace(".", "_")
                    hits = best >= cutoff
                    row[f"coverage_pct_all_t{suffix}"] = 100 * hits.mean()
                    row[f"coverage_pct_undocked_t{suffix}"] = 100 * hits[~selected].mean()
                trials.append(row)
        print(f"Completed random-reference seed {seed}", flush=True)
    pd.DataFrame(trials).to_csv(HERE / "random_reference.csv", index=False)


if __name__ == "__main__":
    main()
