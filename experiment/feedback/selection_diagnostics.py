"""Evaluate the frozen screen's ranking, chemical diversity and training-neighbor support."""
import hashlib
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
FULL = EXP / "full_library"
sys.path.insert(0, str(FULL))
from select_features import MORGAN, RULES, make_reference_data, similarity_features

SIMILARITY_CUTOFFS = (0.40, 0.50, 0.60)
PRIMARY_CLUSTER_CUTOFF = 0.50
TRAIN_MINIMA = (RULES["min_nearest_train_similarity"], 0.40, 0.50)
BIN_EDGES = (0.00, 0.30, 0.40, 0.50, 0.70, np.nextafter(1., 2.))
BIN_NAMES = ("[0.00,0.30)", "[0.30,0.40)", "[0.40,0.50)", "[0.50,0.70)", "[0.70,1.00]")
MODELS = ("RandomForest", "Chemprop")


def read_table(path, **kwargs):
    return pd.read_csv(path, float_precision="round_trip", **kwargs)


def write_table(frame, name):
    path = OUT / ("selection_" + name)
    if path.suffix == ".gz":
        frame.to_csv(path, index=False, compression={"method": "gzip", "mtime": 0})
    else:
        frame.to_csv(path, index=False)


def load_candidates():
    full_selection = FULL / "selection"
    q = read_table(full_selection / "qualified.csv.gz").sort_values("qualified_rank").reset_index(drop=True)
    audit = json.loads((full_selection / "selection_audit.json").read_text(encoding="utf-8"))
    if not q.molecule_id.is_unique or len(q) != audit["passed_all_filters"]:
        raise ValueError("The qualified ID count differs from the frozen screen")
    if list(q.qualified_rank) != list(range(1, len(q) + 1)):
        raise ValueError("Incomplete RF order")
    wanted = set(q.molecule_id)
    deep_dir = FULL / "chemprop_results"
    manifest = json.loads((deep_dir / "chemprop_manifest.json").read_text(encoding="utf-8"))
    scores = []
    for shard in manifest["shards"]:
        path = deep_dir / shard["file"]
        with path.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != shard["sha256"]:
                raise ValueError(f"Chemprop shard checksum mismatch for {path.name}")
        chunk = read_table(path, usecols=["molecule_id", "chemprop_pIC50"])
        scores.append(chunk[chunk.molecule_id.isin(wanted)])
    q = q.merge(pd.concat(scores), how="left", on="molecule_id", validate="one_to_one")
    if not np.isfinite(q.chemprop_pIC50).all():
        raise ValueError("Missing a qualified Chemprop prediction")
    q["chemprop_rank"] = q.chemprop_pIC50.rank(ascending=False, method="min").astype(int)
    reps = q.loc[q.representative, "molecule_id"].tolist()
    if reps != audit["selected_ids"] or len(reps) != RULES["max_representatives"]:
        raise ValueError("Original representatives do not match the selection audit")
    recorded = read_table(full_selection / "representatives_all_models.csv").set_index("molecule_id")
    recomputed = q.set_index("molecule_id").loc[reps, "chemprop_pIC50"]
    if not np.allclose(recomputed, recorded.loc[reps, "chemprop_pIC50"], rtol=0, atol=1e-12):
        raise ValueError("Representative Chemprop scores differ from the archived shortlist")
    return q, reps


def leader_clusters(fps, cutoff):
    """Seed with the best remaining RF rank and claim all unassigned Tanimoto >= cutoff."""
    remaining = np.arange(len(fps))
    center = np.empty(len(fps), dtype=int)
    similarity = np.empty(len(fps))
    leaders = []
    while len(remaining):
        leader = remaining[0]
        leaders.append(leader)
        values = np.asarray(DataStructs.BulkTanimotoSimilarity(fps[leader], [fps[i] for i in remaining]))
        joins = values >= cutoff
        center[remaining[joins]] = leader
        similarity[remaining[joins]] = values[joins]
        remaining = remaining[~joins]
    return leaders, center, similarity


def groups_and_ranks(q, reps):
    fps = [MORGAN.GetFingerprint(Chem.MolFromSmiles(s)) for s in q.smiles]
    ids = q.molecule_id.to_numpy()
    original = np.flatnonzero(q.representative)
    memberships = q[["molecule_id", "qualified_rank", "predicted_pIC50", "chemprop_pIC50", "chemprop_rank"]].copy()
    cluster_summary, comparisons = [], []
    values_to_check = {("Murcko", None): original}
    size = RULES["max_representatives"]
    for cutoff in SIMILARITY_CUTOFFS:
        leaders, center, similarity = leader_clusters(fps, cutoff)
        if (center > np.arange(len(ids))).any() or (similarity < cutoff).any():
            raise ValueError("Invalid priority or similarity in fingerprint clusters")
        tag = str(round(cutoff * 100))
        memberships["center_T" + tag] = ids[center]
        memberships["similarity_to_center_T" + tag] = similarity
        group_sizes = np.bincount(center, minlength=len(ids))[leaders]
        cluster_summary.append({
            "leader_similarity_minimum": cutoff, "primary_comparison": cutoff == PRIMARY_CLUSTER_CUTOFF,
            "qualified_parents": len(q), "clusters": len(leaders),
            "singleton_clusters": (group_sizes == 1).sum(), "largest_cluster": group_sizes.max(),
            "top_three": "|".join(ids[leaders[:size]]),
            "overlap_original_top3": len(set(ids[leaders[:size]]) & set(reps)),
            "top_three_cluster_sizes": "|".join(str(n) for n in group_sizes[:size]),
        })
        values_to_check[("Morgan leader", cutoff)] = leaders[:size]
    for (method, threshold), picks in values_to_check.items():
        for a, b in combinations(picks, 2):
            comparisons.append({"grouping": method, "leader_similarity_minimum": threshold,
                                "molecule_a": ids[a], "molecule_b": ids[b],
                                "pair_tanimoto": DataStructs.TanimotoSimilarity(fps[a], fps[b])})
    write_table(memberships, "rank_and_cluster_memberships.csv.gz")
    write_table(pd.DataFrame(cluster_summary), "clusters.csv")
    write_table(pd.DataFrame(comparisons), "representative_pairs.csv")

    support, original_scaffolds = [], set(q.loc[q.representative, "scaffold"])
    for minimum in TRAIN_MINIMA:
        eligible = q[q.nearest_train_similarity >= minimum]
        picks = eligible.drop_duplicates("scaffold").head(size)
        support.append({
            "nearest_train_minimum": minimum, "qualified_parents": len(eligible),
            "scaffold_count": eligible.scaffold.nunique(), "top_three": "|".join(picks.molecule_id),
            "overlap_original_top3": len(set(picks.molecule_id) & set(reps)),
            "overlap_original_top3_scaffolds": len(set(picks.scaffold) & original_scaffolds),
        })
    write_table(pd.DataFrame(support), "support_thresholds.csv")
    write_table(q.loc[q.representative, ["molecule_id", "qualified_rank", "predicted_pIC50", "chemprop_pIC50",
                                          "chemprop_rank", "nearest_train_similarity"]], "original_ranks.csv")


def neighbor_diagnostics():
    train_reference = make_reference_data()
    checks = read_table(EXP / "model_results/predictions.csv")
    splits = read_table(EXP / "model_results/splits.csv")
    other = splits[splits.split.isin(["test", "validation"])]
    heldout_ids = set(zip(checks.molecule_id, checks.split))
    if heldout_ids != set(zip(other.molecule_id, other.split)) or not checks.molecule_id.is_unique:
        raise ValueError("The model predictions must cover every held-out molecule exactly once")
    values = [similarity_features(Chem.MolFromSmiles(s), train_reference) for s in checks.smiles]
    checks["nearest_train_id"] = [v[2] for v in values]
    checks["nearest_train_similarity"] = [v[1] for v in values]
    checks["similarity_bin"] = pd.cut(checks.nearest_train_similarity, bins=BIN_EDGES, labels=BIN_NAMES, right=False)
    if checks.similarity_bin.isna().any():
        raise ValueError("A held-out molecule is outside every similarity bin")
    write_table(checks[["split", "molecule_id", "nearest_train_id", "nearest_train_similarity",
                        "similarity_bin", "pIC50", *MODELS]], "heldout_neighbors.csv")
    binned, confusion = [], []
    activity = RULES["min_predicted_pIC50"]
    for split, subset in checks.groupby("split", sort=False):
        for name, group in subset.groupby("similarity_bin", observed=False):
            metrics = {"split": split, "nearest_train_similarity_bin": name, "n": len(group)}
            for model in MODELS:
                metrics[model + "_MAE"] = (group[model] - group.pIC50).abs().mean()
            binned.append(metrics)
        observed = subset.pIC50 >= activity
        for model in MODELS:
            predicted = subset[model] >= activity
            tp, fp = (observed & predicted).sum(), (~observed & predicted).sum()
            fn, tn = (observed & ~predicted).sum(), (~observed & ~predicted).sum()
            confusion.append({
                "split": split, "model": model, "pIC50_threshold": activity, "n": len(subset),
                "true_positive": tp, "false_positive": fp, "false_negative": fn, "true_negative": tn,
                "sensitivity": tp / (tp + fn), "specificity": tn / (tn + fp),
            })
    write_table(pd.DataFrame(binned), "similarity_bin_errors.csv")
    write_table(pd.DataFrame(confusion), "threshold_confusion.csv")


if __name__ == "__main__":
    neighbor_diagnostics()
    candidates, original_reps = load_candidates()
    groups_and_ranks(candidates, original_reps)
    print(f"Completed the dual-model and chemical diversity diagnostics for {len(candidates):,} qualifying parents.")
