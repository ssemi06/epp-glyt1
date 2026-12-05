"""Simulate a three-compound validation budget within each held-out document/assay."""
import hashlib
import json
from math import comb
from pathlib import Path
import sys

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
EXPERIMENT = OUT.parent
sys.path.insert(0, str(EXPERIMENT))
from figures import BLUE, INK, OCHRE, TEAL, finish, plt, style

PROTOCOL = OUT / "top3_protocol.json"
INPUT = EXPERIMENT / "feedback/document_predictions.csv"


def calculate(predictions, rule):
    models = rule["models"]
    group_keys = rule["group_keys"]
    budget = rule["picks_per_group"]
    group_rows, results, picks = [], [], []
    random_total = np.array([1.0])
    for (doc, assay), group in predictions.groupby(group_keys, sort=True):
        info = {"document_id": doc, "assay_id": assay}
        n = len(group)
        active = group.pIC50.ge(rule["active_at_or_above_pIC50"])
        n_active = int(active.sum())
        reasons = []
        if n < rule["min_unique_molecules"]:
            reasons.append("fewer_than_minimum")
        if rule["require_both_activity_classes"] and n_active in (0, n):
            reasons.append("one_activity_class")
        group_rows.append({**info, "n_molecules": n, "n_active": n_active, "included": not reasons,
                           "exclusion_reasons": "|".join(reasons)})
        if reasons:
            continue
        random_mean = budget * n_active / n
        random_pmf = [comb(n_active, i) * comb(n - n_active, budget - i) / comb(n, budget)
                      for i in range(budget + 1)]
        random_total = np.convolve(random_total, random_pmf)
        ranked = group.set_index("molecule_id").copy()
        ranked["id_number"] = ranked.index.str.removeprefix("CHEMBL").astype(int)
        for model in models:
            order = ranked.sort_values([model, "id_number"], ascending=[False, True]).index
            ranked.loc[order, model + "_rank"] = range(1, n + 1)
        ranked["consensus_mean_rank"] = ranked[[model + "_rank" for model in models]].mean(axis=1)
        for method in [*models, "Consensus"]:
            sort_col = "consensus_mean_rank" if method == "Consensus" else method + "_rank"
            chosen = ranked.sort_values([sort_col, "id_number"]).head(budget)
            hit_count = int(chosen.pIC50.ge(rule["active_at_or_above_pIC50"]).sum())
            results.append({**info, "method": method, "n_molecules": n, "n_active": n_active,
                            "n_selected": budget, "hits": hit_count, "random_expected_hits": random_mean,
                            "excess_hits": hit_count - random_mean})
            for pos, (mol_id, row) in enumerate(chosen.iterrows(), 1):
                picks.append({**info, "method": method, "pick": pos, "molecule_id": mol_id,
                              "measured_pIC50": row.pIC50, "is_hit": row.pIC50 >= rule["active_at_or_above_pIC50"],
                              **{m: row[m] for m in models},
                              **{m + "_rank": int(row[m + "_rank"]) for m in models},
                              "consensus_mean_rank": row.consensus_mean_rank})
    return pd.DataFrame(group_rows), pd.DataFrame(results), pd.DataFrame(picks), random_total


def plot_assays(results):
    labels = results.drop_duplicates(["document_id", "assay_id"])
    labels = labels.set_index(["document_id", "assay_id"])
    y = np.arange(len(labels))
    style()
    fig, ax = plt.subplots(figsize=(9.1, 5.8), layout="constrained")
    ax.axvline(0, color=INK, linewidth=1.2, zorder=1)
    ax.grid(axis="x", color="#dbe2e8", linewidth=.7)
    ax.set_axisbelow(True)
    legend_labels = {"RandomForest": "Random forest", "Chemprop": "Chemprop", "Consensus": "Mean rank"}
    for i, (method, color, marker) in enumerate([("RandomForest", TEAL, "o"), ("Chemprop", BLUE, "s"),
                                                 ("Consensus", OCHRE, "^")]):
        method_results = results[results.method.eq(method)].set_index(["document_id", "assay_id"])
        ax.scatter(method_results.loc[labels.index, "excess_hits"], y + (i - 1) * .22,
                   color=color, marker=marker, s=40, linewidths=0, label=legend_labels[method], zorder=3)
    ax.set_yticks(y, [f"{assay}   ({row.n_active}/{row.n_molecules})"
                      for (_, assay), row in labels.iterrows()])
    ax.invert_yaxis()
    ax.tick_params(axis="y", length=0)
    ax.set_ylabel("Held-out assay (measured active / assayed)")
    ax.set_xlabel("Hits among three selections minus random expected hits")
    ax.set_title("Three-compound selection within each held-out assay", loc="left", fontweight="bold", pad=12)
    ax.legend(loc="upper left", bbox_to_anchor=(0, -.13), ncol=3)
    finish(fig, "top3_enrichment.png", OUT)


def main():
    rule = json.loads(PROTOCOL.read_text(encoding="utf-8"))
    pred = pd.read_csv(INPUT, usecols=[*rule["group_keys"], "molecule_id", "split", "pIC50", *rule["models"]])
    splits = pd.read_csv(EXPERIMENT / "model_results/splits.csv", usecols=["molecule_id", "split"])
    dev = splits[splits.split.isin(["train", "validation"])]
    if pred.isna().any().any() or pred.molecule_id.duplicated().any():
        raise ValueError("Incomplete predictions or duplicate molecule IDs")
    if set(zip(pred.molecule_id, pred.split)) != set(zip(dev.molecule_id, dev.split)):
        raise ValueError("Predictions must contain precisely the original development molecules and split labels")
    if not np.isfinite(pred[["pIC50", *rule["models"]]]).all().all():
        raise ValueError("Nonfinite assay measurement or prediction")
    groups, results, picks, null_pmf = calculate(pred, rule)
    stats = []
    for method, rows in results.groupby("method", sort=False):
        excess = rows.excess_hits
        stats.append({"method": method, "selected": int(rows.n_selected.sum()), "total_hits": int(rows.hits.sum()),
                      "total_excess_hits": excess.sum(), "mean_excess_hits_per_assay": excess.mean(),
                      "above_random_expectation": int((excess > 0).sum()),
                      "at_random_expectation": int((excess == 0).sum()),
                      "below_random_expectation": int((excess < 0).sum())})
    included = groups.loc[groups.included]
    random_expected = rule["picks_per_group"] * (included.n_active / included.n_molecules).sum()
    if not np.isclose(null_pmf.sum(), 1) or not np.isclose(np.dot(np.arange(len(null_pmf)), null_pmf), random_expected):
        raise ValueError("Exact random hit distribution disagrees with the analytic expectation")
    summary = {
        "input_sha256": hashlib.sha256(INPUT.read_bytes()).hexdigest(),
        "protocol_sha256": hashlib.sha256(PROTOCOL.read_bytes()).hexdigest(),
        "input_groups": len(groups), "input_molecules": len(pred), "eligible_groups": len(included),
        "eligible_molecules": int(included.n_molecules.sum()), "eligible_active_molecules": int(included.n_active.sum()),
        "random_total_expected_hits": random_expected,
        "random_central_95_percent_integer_interval": np.searchsorted(np.cumsum(null_pmf), [.025, .975]).tolist(),
        "random_total_pmf_starting_at_zero": null_pmf.tolist(), "models": stats}
    groups.to_csv(OUT / "top3_groups.csv", index=False)
    results.to_csv(OUT / "top3_results.csv", index=False)
    picks.to_csv(OUT / "top3_picks.csv", index=False)
    (OUT / "top3_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    plot_assays(results)
    print(pd.DataFrame(stats).to_string(index=False))


if __name__ == "__main__":
    main()
