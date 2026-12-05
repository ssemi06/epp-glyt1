"""Compare docking-panel design rules using the frozen qualified pool, without docking."""

import hashlib
import json
import math
from array import array
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
QUALIFIED = EXP / "full_library/selection/qualified.csv.gz"
DOCKED = EXP / "docking_8wfj_67/candidates.csv"
BUDGETS = (67, 134, 200, 300, 500, 1000)
CUTOFFS = (0.4, 0.5, 0.6)
POLICIES = ("rf_rank", "new_scaffold_rf", "maxmin", "alternating_new_scaffold", "max_coverage_new_scaffold")


def neighborhoods(fps):
    """Sparse symmetric threshold graph; calculate one triangle without a dense distance matrix."""
    indices = array("i")
    ptr = [0]
    for i, fp in enumerate(fps):
        row = np.asarray(DataStructs.BulkTanimotoSimilarity(fp, fps[: i + 1]))
        indices.frombytes(np.flatnonzero(row >= 0.5).astype(np.int32).tobytes())
        ptr.append(len(indices))
    lower = csr_matrix((np.ones(len(indices), dtype=bool), np.asarray(indices, dtype=np.int32),
                        np.asarray(ptr, dtype=np.int32)), shape=(len(fps), len(fps)))
    return lower.maximum(lower.T).tocsr()


def summary_row(policy, selected, additions, best, frame):
    remaining = ~selected
    panel = frame.loc[selected]
    tested = frame.iloc[additions]
    row = {
        "policy": policy, "total_docked_proposed": len(panel), "new_proposed": len(tested),
        "unique_murcko_scaffolds": panel.scaffold.nunique(), "undocked_parents": int(remaining.sum()),
        "mean_nearest_tanimoto_undocked": best[remaining].mean(),
        "median_nearest_tanimoto_undocked": np.median(best[remaining]),
        "mean_nearest_tanimoto_all": best.mean(),
        "new_rf_rank_min": tested.qualified_rank.min(),
        "new_rf_rank_median": tested.qualified_rank.median(),
        "new_rf_rank_max": tested.qualified_rank.max(),
        "new_rf_pic50_min": tested.predicted_pIC50.min(),
        "new_rf_pic50_median": tested.predicted_pIC50.median(),
        "new_rf_pic50_max": tested.predicted_pIC50.max(),
        "new_within_threefold_best_rf": int((tested.predicted_pIC50 >=
            frame.predicted_pIC50.max() - math.log10(3)).sum()),
    }
    for t in CUTOFFS:
        close = best >= t
        suffix = f"{t:.1f}".replace(".", "_")
        row[f"covered_all_t{suffix}"] = int(close.sum())
        row[f"coverage_pct_all_t{suffix}"] = 100 * close.mean()
        row[f"covered_undocked_t{suffix}"] = int(close[remaining].sum())
        row[f"coverage_pct_undocked_t{suffix}"] = 100 * close[remaining].mean()
    return row


def compare_policy(policy, initial, initial_best, similarities, frame, graph=None):
    selected = initial.copy()
    best = initial_best.copy()
    scaffold_codes, scaffolds = pd.factorize(frame.scaffold, sort=False)
    used_scaffolds = np.zeros(len(scaffolds), dtype=bool)
    used_scaffolds[scaffold_codes[selected]] = True
    additions, picks, metrics = [], [], []
    if graph is not None:
        uncovered = best < 0.5
        gains = graph @ uncovered.astype(np.int32)
    for size in range(int(selected.sum()) + 1, max(BUDGETS) + 1):
        available = ~selected
        if policy in ("new_scaffold_rf", "alternating_new_scaffold", "max_coverage_new_scaffold"):
            available &= ~used_scaffolds[scaffold_codes]
        eligible = np.flatnonzero(available)
        if not len(eligible):
            raise RuntimeError(f"Ran out of candidates for {policy} at {size}.")
        if graph is not None:
            index = int(eligible[np.argmax(gains[eligible])])
            step = "max_coverage"
            neighbors = graph.indices[graph.indptr[index]:graph.indptr[index + 1]]
            new = neighbors[uncovered[neighbors]]
            if len(new) != gains[index]:
                raise ValueError("Sparse neighborhood counts differ from recomputed gains.")
            if len(new):
                gains -= np.asarray(graph[new].sum(axis=0, dtype=np.int32)).ravel()
                uncovered[new] = False
        elif policy == "maxmin" or (policy == "alternating_new_scaffold" and len(additions) % 2 == 1):
            index, step = int(eligible[np.argmin(best[eligible])]), "maxmin"
        else:
            index, step = int(eligible[0]), "rf_rank"
        picks.append({
            "policy": policy, "total_after_addition": size, "molecule_id": frame.molecule_id.iat[index],
            "qualified_rank": frame.qualified_rank.iat[index], "rf_pic50": frame.predicted_pIC50.iat[index],
            "nearest_tanimoto_before_addition": best[index],
            "step": step,
        })
        additions.append(index)
        selected[index] = True
        used_scaffolds[scaffold_codes[index]] = True
        np.maximum(best, similarities(index), out=best)
        picks[-1]["covered_all_t0_5"] = int(np.count_nonzero(best >= 0.5))
        if size in BUDGETS:
            if graph is not None and np.any(uncovered != (best < 0.5)):
                raise ValueError("Sparse-graph coverage differs from exact Tanimoto values.")
            metrics.append(summary_row(policy, selected, additions, best, frame))
    return metrics, picks


def load_inputs():
    version = json.loads((EXP / "week1_diversity/summary.json").read_text(encoding="utf-8"))["rdkit_version"]
    if rdBase.rdkitVersion != version:
        raise ValueError(f"Reproduce with RDKit {version} (current {rdBase.rdkitVersion}).")
    cols = ["molecule_id", "qualified_rank", "predicted_pIC50", "smiles", "scaffold"]
    frame = pd.read_csv(QUALIFIED, usecols=cols, converters={"predicted_pIC50": float}).sort_values("qualified_rank")
    frame = frame.reset_index(drop=True)
    old = pd.read_csv(DOCKED)
    initial = frame.molecule_id.isin(old.molecule_id).to_numpy()
    if (not frame.qualified_rank.equals(pd.Series(np.arange(1, len(frame) + 1)))
            or len(frame) != 24962 or not frame.molecule_id.is_unique
            or set(frame.loc[initial, "molecule_id"]) != set(old.molecule_id) or initial.sum() != 67
            or frame.loc[initial, "scaffold"].nunique() != 24):
        raise ValueError("Candidate rank, population or fixed 67-ligand panel differs.")
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)
    fps = [generator.GetFingerprint(Chem.MolFromSmiles(s)) for s in frame.smiles]
    return version, frame, initial, fps


def main():
    version, frame, initial, fps = load_inputs()

    def similarities(i):
        return np.asarray(DataStructs.BulkTanimotoSimilarity(fps[i], fps), dtype=np.float64)

    base_best = np.zeros(len(frame))
    for i in np.flatnonzero(initial):
        np.maximum(base_best, similarities(i), out=base_best)
    metrics = [summary_row("original_67", initial, [], base_best, frame)]
    all_picks = []
    for policy in POLICIES:
        graph = neighborhoods(fps) if policy == "max_coverage_new_scaffold" else None
        result, additions = compare_policy(policy, initial, base_best, similarities, frame, graph)
        metrics.extend(result)
        all_picks.extend(additions)
        print(f"{policy}: compared panel sizes through {max(BUDGETS)}", flush=True)
    pd.DataFrame(metrics).to_csv(HERE / "coverage.csv", index=False)
    pd.DataFrame(all_picks).to_csv(HERE / "policy_picks.csv", index=False)
    protocol = {
        "rdkit_version": version, "pool": len(frame), "pool_scaffolds": int(frame.scaffold.nunique()),
        "starting_panel": int(initial.sum()), "starting_scaffolds": int(frame.loc[initial,"scaffold"].nunique()),
        "qualified_csv_sha256": hashlib.sha256(QUALIFIED.read_bytes()).hexdigest(),
        "docked_candidates_csv_sha256": hashlib.sha256(DOCKED.read_bytes()).hexdigest(),
        "fingerprint": "Binary achiral Morgan, radius 2, 2048 bits; Tanimoto.",
        "budgets_total_including_original": BUDGETS, "coverage_thresholds": CUTOFFS,
        "coverage": "Fraction whose maximum Tanimoto to a panel member meets the threshold. "
                    "All-parent and remaining-undocked-parent denominators are reported separately. "
                    "Reference 0.50 is the previously used week1_diversity structural diagnostic; "
                    "0.40 and 0.60 test sensitivity. None is an activity threshold.",
        "policy_definitions": {
            "rf_rank": "Pick the next unused parent by frozen RF qualified_rank.",
            "new_scaffold_rf": "Pick the first unused parent by qualified_rank whose Murcko scaffold is absent.",
            "maxmin": "Pick the unused parent with lowest maximum Tanimoto to the entire accumulated panel.",
            "alternating_new_scaffold": "Exclude all Murcko scaffolds already present, then alternate "
               "picking by best qualified_rank (first) and lowest maximum Tanimoto (second).",
            "max_coverage_new_scaffold": "Pick a molecule from an unused Murcko scaffold that covers the most "
               "as-yet-uncovered qualified parents at Tanimoto >= 0.50. Ties use the best qualified_rank. "
               "All 24,962 parents can be covered by more than one scaffold; coverage is the set union.",
        },
        "tie_break": "Frozen qualified_rank ascending at every step. Panel size N is the prefix of the "
                     "same policy run through the largest budget.",
        "scope": "Computational selection comparison. Fingerprint coverage describes structural proximity, "
                 "not biological activity, pose quality, or docking-score recovery.",
    }
    (HERE / "coverage_protocol.json").write_text(json.dumps(protocol, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
