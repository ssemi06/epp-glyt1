"""Re-evaluate archived out-of-document regression scores as rankings."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


OUT = Path(__file__).resolve().parent
EXPERIMENT = OUT.parent
INPUT = EXPERIMENT / "feedback/document_predictions.csv"
TOP3_RULE = EXPERIMENT / "followup/top3_protocol.json"
SPLITS = EXPERIMENT / "model_results/splits.csv"
MODELS = ("TrainMedian", "RandomForest", "Chemprop")
ALPHA = 20
BOOTSTRAPS = 10_000
SEED = 20261122


def load_predictions():
    frame = pd.read_csv(INPUT, float_precision="round_trip")
    cols = ["molecule_id", "split", "assay_id", "document_id", "pIC50", *MODELS]
    if frame[cols].isna().any().any() or frame.molecule_id.duplicated().any():
        raise ValueError("Missing inputs or duplicate molecule IDs")
    if not np.isfinite(frame[["pIC50", *MODELS]]).all().all():
        raise ValueError("Scores and measurements must be finite")
    splits = pd.read_csv(SPLITS)
    dev = splits[splits.split.isin(["train", "validation"])].set_index("molecule_id").sort_index()
    measured = frame.set_index("molecule_id").sort_index()
    if not measured.split.equals(dev.split) or not np.allclose(measured.pIC50, dev.pIC50, atol=1e-9, rtol=0):
        raise ValueError("Held-out predictions must match the original development molecules and labels")
    if frame.groupby("document_id").TrainMedian.nunique().ne(1).any():
        raise ValueError("The training median must be constant within each held-out document")
    return frame


def early_recognition(scores, active, budget):
    """Integrate top-k hits and BEDROC over uniformly random orders within score ties."""
    n = len(active)
    n_active = int(active.sum())
    order = np.argsort(-scores, kind="stable")
    ordered_scores = scores[order]
    ordered_active = active[order]
    starts = np.r_[0, np.flatnonzero(np.diff(ordered_scores)) + 1]
    sizes = np.diff(np.r_[starts, n])
    block_fractions = np.add.reduceat(ordered_active.astype(float), starts) / sizes
    activity_by_rank = np.repeat(block_fractions, sizes)
    hits = activity_by_rank[:budget].sum()
    random_hits = budget * n_active / n

    # BEDROC rescales the exponentially weighted active sum from worst to best order.
    weights = np.exp(-ALPHA * np.arange(1, n + 1) / n)
    worst, best = weights[-n_active:].sum(), weights[:n_active].sum()
    expected_bedroc = (weights.sum() * (n_active / n) - worst) / (best - worst)
    bedroc = (weights @ activity_by_rank - worst) / (best - worst)
    if len(starts) == 1:
        hits, bedroc = random_hits, expected_bedroc
    return {"top_hits": hits, "random_hits": random_hits, "ef_at_k": hits / random_hits,
            "bedroc_20": bedroc, "random_bedroc_20": expected_bedroc}


def measure_groups(pred, rule):
    rows = []
    for scope, keys in [("document", ["document_id"]), ("assay", ["document_id", "assay_id"])]:
        for _, group in pred.groupby(keys, sort=True):
            observed = group.pIC50.to_numpy()
            active = observed >= rule["active_at_or_above_pIC50"]
            n, n_active = len(active), int(active.sum())
            large = n >= rule["min_unique_molecules"]
            for model in MODELS:
                scores = group[model].to_numpy()
                rho = np.nan
                if len(np.unique(scores)) > 1 and len(np.unique(observed)) > 1:
                    rho = spearmanr(scores, observed).statistic
                early_eligible = scope == "assay" and large and 0 < n_active < n
                row = {"scope": scope, "document_id": group.document_id.iloc[0],
                       "assay_id": group.assay_id.iloc[0] if scope == "assay" else "",
                       "model": model, "n_molecules": n, "n_active": n_active,
                       "spearman_primary_group": large and len(np.unique(observed)) > 1,
                       "early_recognition_group": early_eligible, "spearman_rho": rho}
                if early_eligible:
                    row.update(early_recognition(scores, active, rule["picks_per_group"]))
                rows.append(row)
    return pd.DataFrame(rows)


def aggregate(groups, metric, observed, null, weights):
    """Bootstrap paired model and null statistics by resampling whole held-out documents."""
    pairs = pd.DataFrame({"document_id": groups.document_id, "observed": observed,
                          "null": null, "weight": weights})
    totals = pairs.groupby("document_id", sort=True)[["observed", "null", "weight"]].sum().to_numpy()
    values = totals.sum(axis=0)
    estimate, baseline = values[:2] / values[2]
    defined = groups.spearman_rho.notna().any() if metric == "spearman_rho" else True
    if defined:
        rng = np.random.default_rng(SEED)
        n = len(totals)
        draws = totals[rng.integers(n, size=(BOOTSTRAPS, n))].sum(axis=1)
        delta_ci = np.quantile((draws[:, 0] - draws[:, 1]) / draws[:, 2], [.025, .975])
    else:
        estimate, delta_ci = np.nan, (np.nan, np.nan)
    return {"scope": groups.scope.iloc[0], "model": groups.model.iloc[0], "metric": metric,
            "estimate": estimate, "random_expected": baseline, "delta": estimate - baseline,
            "delta_ci_low": delta_ci[0], "delta_ci_high": delta_ci[1],
            "n_groups": len(groups), "n_defined": len(groups) if defined else 0,
            "n_documents": len(totals), "n_molecules": int(groups.n_molecules.sum())}


def summarize(results, budget):
    rows = []
    for (scope, _), groups in results.groupby(["scope", "model"], sort=False):
        ranked = groups[groups.spearman_primary_group]
        # A constant prediction has no Spearman coefficient. If only some folds
        # are constant, compute the observed macro on the evaluable folds.
        if ranked.spearman_rho.notna().any():
            ranked = ranked.dropna(subset=["spearman_rho"])
        rows.append(aggregate(ranked, "spearman_rho", ranked.spearman_rho, 0.0, 1.0))
        if scope == "assay":
            early = groups[groups.early_recognition_group]
            rows.append(aggregate(early, f"ef_at_{budget}", early.top_hits, early.random_hits, early.random_hits))
            rows.append(aggregate(early, "bedroc_20", early.bedroc_20, early.random_bedroc_20, 1.0))
    return pd.DataFrame(rows)


def main():
    pred = load_predictions()
    rule = json.loads(TOP3_RULE.read_text(encoding="utf-8"))
    groups = measure_groups(pred, rule)
    summary = summarize(groups, rule["picks_per_group"])
    groups.to_csv(OUT / "ranking_groups.csv", index=False)
    summary.to_csv(OUT / "ranking_summary.csv", index=False)
    protocol = {
        "scope": "Post-hoc evaluation of archived development-set regression scores; one document held out per fold.",
        "files_sha256": {str(p.relative_to(EXPERIMENT).as_posix()): hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in [INPUT, SPLITS, TOP3_RULE]},
        "input_molecules": len(pred), "input_documents": pred.document_id.nunique(),
        "input_document_assays": len(pred.groupby(["document_id", "assay_id"])),
        "activity_threshold_pIC50": rule["active_at_or_above_pIC50"],
        "minimum_group_size_for_summary": rule["min_unique_molecules"],
        "spearman": "Average ranks for equal values. Unweighted group mean across evaluable groups meeting minimum size. Small groups with calculable coefficients retained only in ranking_groups.csv. A constant prediction has undefined rho; 0 is the expected rho of a uniformly random ranking with nonconstant observations.",
        "early_group": "Use the original top-3 minimum size and both-class rules within each document and assay.",
        "picks_per_assay": rule["picks_per_group"],
        "ties": "Average over every possible order of exact score ties for top-k hits and BEDROC. The fully tied training median has random expected early performance.",
        "aggregate_ef": "Ratio of summed observed top-k hits to summed k times the active fraction across eligible assays.",
        "bedroc": "Mean of assay-level BEDROC. The weighted active sum (exponential decay with 1-based rank/N) is scaled between worst and best rankings in that assay. The random expected weighted sum is the active fraction times the sum of all rank weights.",
        "bedroc_alpha": ALPHA, "bedroc_source": "https://doi.org/10.1021/ci600426e",
        "uncertainty": "Percentile interval for observed minus random expectation, sampling held-out documents with replacement while keeping their assays, labels and model predictions paired. Descriptive variation across documents conditional on the fitted models; no refits, permutation test, or multiplicity correction.",
        "bootstrap_draws": BOOTSTRAPS, "bootstrap_seed": SEED,
    }
    (OUT / "ranking_protocol.json").write_text(json.dumps(protocol, indent=2) + "\n", encoding="utf-8")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
