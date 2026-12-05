"""Evaluate held-out active retrieval among sampled, unlabeled ChEMBL backgrounds."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from metrics_ranking.ranking import ALPHA, early_recognition

INPUT = HERE / "replay_scores.csv.gz"
METHODS = ("rf_score", "chemprop_score", "filtered_rf", "scaffold_rf")
FRACTIONS = (1, 5)


def subset(panel, active_ids):
    active = panel.is_active & panel.molecule_id.isin(active_ids)
    background = ~panel.is_active
    if panel.panel.iloc[0] == "matched":
        background &= panel.matched_to.isin(active_ids)
    return panel[active | background]


def rank_blocks(scores, active):
    """Return cumulative expected hits, averaging the labels in every exact tie block."""
    order = np.argsort(-scores, kind="stable")
    change = np.r_[0, np.flatnonzero(np.diff(scores[order])) + 1]
    sizes = np.diff(np.r_[change, len(order)])
    positive_fraction = np.add.reduceat(active[order].astype(float), change) / sizes
    return np.r_[0., np.cumsum(np.repeat(positive_fraction, sizes))]


def evaluate(panel, cohort, record_detail):
    panel_id = panel.panel.iloc[0]
    # Apply the original chemistry rank tiebreakers and choose distinct scaffold representatives.
    rf = panel.sort_values(["rf_pic50", "nearest_train_similarity", "id_number"],
                           ascending=[False, False, True], kind="stable").reset_index(drop=True)
    passes = rf.passes_cascade.to_numpy(dtype=bool)
    reps = np.zeros(len(rf), dtype=bool)
    if rf.loc[passes, "scaffold"].isna().any():
        raise ValueError("A qualifying molecule lacks a scaffold group")
    reps[rf.index[passes]] = ~rf.loc[passes, "scaffold"].duplicated().to_numpy()
    if cohort == "all" and not np.array_equal(reps, rf.is_scaffold_rep.to_numpy()):
        raise ValueError(f"Scaffold representatives differ from the primary panel replay ({panel_id})")
    active = rf.is_active.to_numpy(dtype=bool)
    n, positives = len(active), int(active.sum())
    if not 0 < positives < n:
        raise ValueError(f"Need both reference classes ({panel_id}, {cohort})")
    all_rows = np.ones(n, dtype=bool)
    summaries, operations, curves = [], [], []
    for method, eligible in zip(METHODS, [all_rows, all_rows, passes, reps], strict=True):
        score_key = "chemprop_pic50" if method == "chemprop_score" else "rf_pic50"
        scores = rf[score_key].to_numpy(copy=True)
        scores[~eligible] = np.nextafter(scores.min(), -np.inf)
        info = {"panel": panel_id, "cohort": cohort, "method": method,
                "n_total": n, "n_active": positives, "n_background": n-positives,
                "n_eligible": int(eligible.sum()), "eligible_active": int(active[eligible].sum())}
        budgets = {f"top_{pct}pct": (pct*n + 99)//100 for pct in FRACTIONS}
        ordered = rf.loc[eligible]
        if method == "chemprop_score":
            ordered = ordered.sort_values(["chemprop_pic50", "nearest_train_similarity", "id_number"],
                                          ascending=[False, False, True], kind="stable")
        operating_hits = np.r_[0, np.cumsum(ordered.is_active.to_numpy(dtype=int))]
        cum_hits = rank_blocks(scores, active)
        rank_info = {**info, "AUROC": roc_auc_score(active, scores), "random_AUROC": .5}
        for pct in FRACTIONS:
            k = budgets[f"top_{pct}pct"]
            # This shared implementation also treats the fully tied median as a random ranking.
            measures = early_recognition(scores, active, k)
            if not np.isclose(measures["top_hits"], cum_hits[k], atol=1e-7, rtol=1e-8):
                raise ValueError("Independent cumulative hit calculation disagrees with top-k evaluation")
            rank_info.update({"BEDROC20": measures["bedroc_20"],
                              "random_BEDROC20": measures["random_bedroc_20"],
                              f"k_{pct}pct": k, f"hits_{pct}pct": measures["top_hits"],
                              f"expected_hits_{pct}pct": measures["random_hits"],
                              f"EF_{pct}pct": measures["ef_at_k"]})
            low, high = hypergeom.interval(.95, n, positives, k)
            rank_info[f"random_hits_{pct}pct_lo95"] = int(low)
            rank_info[f"random_hits_{pct}pct_hi95"] = int(high)
        summaries.append(rank_info)
        if not record_detail:
            continue
        for label, k in {**budgets, "top3": min(n, 3)}.items():
            taken = min(k, len(ordered))
            hits = int(operating_hits[taken])
            expected = positives * taken/n
            bottom_fraction = (positives-int(active[eligible].sum()))/(n-len(ordered)) if len(ordered) < n else 0
            operations.append({**info, "budget": label, "requested": k, "selected": taken, "active_hits": hits,
                               "unfilled_budget": k-taken, "expected_rank_hits_at_budget": cum_hits[k],
                               "bottom_tie_fill_expected_hits": (k-taken)*bottom_fraction,
                               "recall": hits/positives, "random_expected_at_budget": positives*k/n,
                               "random_expected_at_selected": expected,
                               "EF_at_budget": hits/(positives*k/n),
                               "EF_at_selected": hits/expected if expected else np.nan,
                               "top3_ids": "|".join(ordered.molecule_id.iloc[:taken]) if label=="top3" else ""})
        if cohort == "all":
            hit_ranks = np.flatnonzero(np.diff(operating_hits)) + 1
            increments = np.diff(cum_hits)
            block_ends = np.flatnonzero(~np.isclose(increments[1:], increments[:-1], atol=1e-12)) + 1
            grid = np.unique(np.r_[0, np.rint(np.geomspace(1, n, 250)).astype(int),
                                   hit_ranks-1, hit_ranks, block_ends,
                                   list(budgets.values()), min(3, n), len(ordered)])
            for k in grid:
                curves.append({**{key: info[key] for key in ("panel", "method")},
                               "k": k, "fraction_screened": k/n, "fraction_recovered": cum_hits[k]/positives,
                               "operational_fraction_recovered": operating_hits[min(k, len(ordered))]/positives})
    return summaries, operations, curves


def validate(frame):
    required = ["panel", "molecule_id", "source", "is_active", "rf_pic50", "chemprop_pic50",
                "passes_cascade", "is_scaffold_rep"]
    if frame[required].isna().any().any() or frame.duplicated(["panel", "molecule_id"]).any():
        raise ValueError("Missing replay data or repeated IDs within panel")
    if not np.isfinite(frame[["rf_pic50", "chemprop_pic50"]]).all().all():
        raise ValueError("Nonfinite replay score")
    if frame.loc[frame.passes_cascade, "nearest_train_similarity"].isna().any():
        raise ValueError("Passing structures need a finite nearest-training similarity")
    if set(frame.panel) != {"random", "matched"} or frame.is_active.dtype != bool:
        raise ValueError("Unexpected panel or active labels")
    if any(frame[key].dtype != bool for key in ["passes_cascade", "is_scaffold_rep"]):
        raise ValueError("Gate flags must be boolean")
    if frame.loc[frame.is_active, "document_id"].isna().any() or frame.loc[~frame.is_active, "document_id"].notna().any():
        raise ValueError("Only verified positive spikes should have a document identifier")
    active_ids = {panel: set(rows.loc[rows.is_active, "molecule_id"]) for panel, rows in frame.groupby("panel")}
    if active_ids["random"] != active_ids["matched"]:
        raise ValueError("Panel comparisons require identical active spike sets")
    matched = frame[frame.panel.eq("matched") & ~frame.is_active]
    if set(matched.matched_to) != active_ids["matched"]:
        raise ValueError("Each active spike must have an identified set of matched decoys")
    frame["id_number"] = frame.molecule_id.str.removeprefix("CHEMBL").astype(int)


def main():
    frame = pd.read_csv(INPUT, dtype={"document_id": "string", "matched_to": "string"},
                        converters={name: float for name in ("rf_pic50", "chemprop_pic50", "nearest_train_similarity")})
    validate(frame)
    summaries, operations, curves, sensitivities = [], [], [], []
    for _, panel in frame.groupby("panel", sort=True):
        positive = panel[panel.is_active]
        populations = [("all", panel)]
        for source, rows in positive.groupby("source", sort=True):
            populations.append((source, subset(panel, rows.molecule_id)))
        for name, population in populations:
            result, ops, lines = evaluate(population, name, True)
            summaries.extend(result)
            operations.extend(ops)
            curves.extend(lines)
        for doc in sorted(positive.document_id.unique()):
            retained = positive.loc[positive.document_id.ne(doc), "molecule_id"]
            result, _, _ = evaluate(subset(panel, retained), "leave_one_document_out", False)
            for row in result:
                sensitivities.append({**row, "omitted_document": doc})
    for name, records in (("summary", summaries), ("operational", operations),
                          ("curves", curves), ("document_sensitivity", sensitivities)):
        pd.DataFrame(records).to_csv(HERE/f"metrics_{name}.csv", index=False)
    protocol = {
        "classes": "Known held-out active versus unknown-activity ChEMBL background. AUROC and EF describe benchmark retrieval.",
        "budgets": "ceil(1% or 5% of the full evaluation panel); random expected hits=k*actives/N. The 95% null hit ranges use the finite-population hypergeometric distribution for a uniformly random ordering.",
        "rank_statistics": "Unweighted AUROC with half credit for ties. EF and BEDROC average over uniform orders inside equal score blocks. All ineligible records form a single bottom tie. BEDROC (alpha=20) uses exact normalized exponential weights and a prevalence-specific random mean.",
        "operational": "Select only passing molecules, then stop at the budget or at exhaustion. Scores descending, then nearest training similarity descending and numeric ChEMBL ID ascending. The scaffold method enforces one passing molecule per scaffold. The actual final screen uses at most three of its representatives.",
        "methods": {"rf_score": "RF potency score", "chemprop_score": "Chemprop potency score",
                    "filtered_rf": "All frozen property, activity and similarity gates, then RF",
                    "scaffold_rf": "Passing RF group leaders, one per frozen scaffold definition"},
        "sensitivity": "Delete an active-source publication at a time. Retain the random background; in the matched panel retain only decoys matched to surviving positives. Rebuild scaffold representatives and budgets for every subset. Descriptive range conditional on one background draw and the frozen models.",
        "subgroups": "Source-specific panels use the same rule for retaining decoys as the document deletions.",
        "bedroc_alpha": ALPHA, "bedroc_source": "https://doi.org/10.1021/ci600426e",
        "input": INPUT.name, "input_sha256": hashlib.sha256(INPUT.read_bytes()).hexdigest(),
    }
    (HERE/"metrics_protocol.json").write_text(json.dumps(protocol, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
