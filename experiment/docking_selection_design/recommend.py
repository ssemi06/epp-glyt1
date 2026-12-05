"""Export the first greedy panel covering half of the unselected parents at Tanimoto >= 0.50."""

import numpy as np
import pandas as pd
from rdkit import DataStructs

from coverage import HERE, load_inputs


def main():
    _, pool, original, fingerprints = load_inputs()
    order = pd.read_csv(HERE / "policy_picks.csv").query("policy == 'max_coverage_new_scaffold'")
    size = order.total_after_addition
    meets_target = 2 * (order.covered_all_t0_5 - size) >= len(pool) - size
    selected_size = int(size.loc[meets_target].iloc[0])
    extra = order.loc[size <= selected_size]
    indices = pool.index[original].tolist()
    original_size = len(indices)
    index_by_id = pd.Series(pool.index, index=pool.molecule_id)
    indices.extend(index_by_id.loc[extra.molecule_id].tolist())
    if len(set(indices)) != selected_size:
        raise ValueError("Panel IDs are duplicated or missing.")

    best = np.full(len(pool), -1.0)
    nearest = np.full(len(pool), -1, dtype=int)
    role = np.full(len(pool), "deferred_unrepresented", dtype=object)
    gains = []
    previously_covered = 0
    for position, idx in enumerate(indices, start=1):
        sim = np.asarray(DataStructs.BulkTanimotoSimilarity(fingerprints[idx], fingerprints))
        improved = sim > best
        best[improved] = sim[improved]
        nearest[improved] = idx
        covered = int(np.sum(best >= 0.50))
        gains.append(covered - previously_covered)
        previously_covered = covered
        if position > original_size and covered != extra.covered_all_t0_5.iloc[position - original_size - 1]:
            raise ValueError(f"Direct and sparse counts differ at position {position}")
    role[best >= 0.50] = "deferred_represented"
    role[indices] = "proposed_new"
    role[original] = "already_docked"
    nearest[indices] = indices
    assignment = pool[["molecule_id", "qualified_rank"]].assign(
        decision=role, nearest_panel_id=pool.molecule_id.to_numpy()[nearest],
        nearest_tanimoto=best, meets_tanimoto_0_50=best >= 0.50)
    selected = pool.iloc[indices].copy()
    selected.insert(0, "panel_position", np.arange(1, len(selected) + 1))
    selected.insert(1, "docking_status", role[indices])
    selected["newly_represented_at_0_50"] = gains
    if (selected.scaffold.nunique() != pool[original].scaffold.nunique() + len(extra)
            or (role == "deferred_represented").sum() * 2 < len(pool) - len(selected)):
        raise ValueError("Selected panel differs from the scaffold or coverage rules.")
    selected.to_csv(HERE / "recommended_panel.csv", index=False)
    assignment.to_csv(HERE / "pool_decisions.csv.gz", index=False,
                      compression={"method": "gzip", "mtime": 0})
    print(f"{len(selected)} selected; {int((role == 'deferred_represented').sum())} represented "
          f"and {int((role == 'deferred_unrepresented').sum())} unrepresented among the remainder.")


if __name__ == "__main__":
    main()
