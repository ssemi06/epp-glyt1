"""Compare all methods at the first greedy prefix representing half of held-out parents."""
import numpy as np
import pandas as pd
from rdkit import DataStructs

from coverage import BUDGETS, HERE, load_inputs, summary_row


def main():
    _, frame, initial, fps = load_inputs()
    paths = pd.read_csv(HERE / "policy_picks.csv")
    greedy = paths.loc[paths.policy.eq("max_coverage_new_scaffold")]
    represented = greedy.covered_all_t0_5 - greedy.total_after_addition
    remaining = len(frame) - greedy.total_after_addition
    budget = int(greedy.loc[2 * represented >= remaining, "total_after_addition"].iloc[0])
    base = np.zeros(len(frame))
    for i in np.flatnonzero(initial):
        np.maximum(base, DataStructs.BulkTanimotoSimilarity(fps[i], fps), out=base)
    cohort = pd.Index(frame.molecule_id)
    orders = {policy: cohort.get_indexer(p.molecule_id)
              for policy, p in paths.loc[paths.total_after_addition <= budget].groupby("policy", sort=False)}
    for seed in range(20261122, 20261142):
        order = np.random.default_rng(seed).choice(np.flatnonzero(~initial), max(BUDGETS) - initial.sum(),
                                                   replace=False)
        orders[f"random_{seed}"] = order[:budget - initial.sum()]
    results = []
    for policy, picks in orders.items():
        selected, best = initial.copy(), base.copy()
        if np.any(picks < 0) or len(set(picks)) != budget - initial.sum() or initial[picks].any():
            raise ValueError(f"Unexpected picks for {policy}")
        selected[picks] = True
        for i in picks:
            np.maximum(best, DataStructs.BulkTanimotoSimilarity(fps[i], fps), out=best)
        results.append(summary_row(policy, selected, picks, best, frame))
    pd.DataFrame(results).to_csv(HERE / "matched_budget.csv", index=False)
    print(f"Verified all five policies and 20 random sets at a common total of {budget} ligands.")


if __name__ == "__main__":
    main()
