"""Compare four GlyT1 regression models on the original molecular scaffold split."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from figures import BLUE, INK, OCHRE, TEAL, finish, plt, style
from followup.top3 import calculate


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def csv(path):
    return pd.read_csv(path, float_precision="round_trip")


def load_predictions(plan):
    for relative, expected in plan["frozen_files_sha256"].items():
        if digest(EXP / relative) != expected:
            raise ValueError(f"Frozen input differs: {relative}")
    splits = csv(EXP / "model_results/splits.csv").set_index("molecule_id", verify_integrity=True)
    if splits.split.value_counts().to_dict() != plan["split_counts"]:
        raise ValueError("The original split sizes differ")
    if splits.groupby("scaffold", dropna=False).split.nunique().max() != 1:
        raise ValueError("A scaffold occurs in multiple splits")
    observed = splits.loc[splits.split.isin(plan["splits"])].copy()
    baseline = csv(EXP / "model_results/predictions.csv").set_index("molecule_id", verify_integrity=True)
    if set(observed.index) != set(baseline.index):
        raise ValueError("Original model predictions do not cover the required evaluation IDs")
    observed = observed.loc[baseline.index]
    meta = ["smiles", "scaffold", "split", "pIC50"]
    pd.testing.assert_frame_equal(observed[meta], baseline.loc[observed.index, meta], check_exact=True)
    observed = observed.join(baseline[["TrainMedian", "RandomForest", "Chemprop"]])
    curated = csv(EXP / "data/curated.csv").set_index("molecule_id", verify_integrity=True)
    observed = observed.join(curated[["document_id", "assay_id"]], validate="one_to_one")
    for model, relative in plan["prediction_files"].items():
        new = csv(HERE / relative).set_index("molecule_id", verify_integrity=True)
        if set(new.index) != set(observed.index) and set(new.index) != set(splits.index):
            raise ValueError(f"{model}: expected the complete held-out panel or all original IDs")
        pd.testing.assert_frame_equal(splits.loc[new.index, meta], new[meta], check_exact=True)
        observed[model] = new.loc[observed.index, "predicted_pIC50"]
    if (observed.isna().any().any()
            or not np.isfinite(observed[["pIC50", *plan["models"]]].to_numpy()).all()):
        raise ValueError("Missing or non-finite observations or scores")
    return observed.reset_index()


def error_metrics(predictions, models, settings):
    rows, contrasts = [], []
    reference = settings["reference"]
    for split, group in predictions.groupby("split", sort=False):
        error = group[models].sub(group.pIC50, axis="index")
        absolute = error.abs()
        means = absolute.mean()
        for model in models:
            rho = (spearmanr(group[model], group.pIC50).statistic
                   if group[model].nunique() > 1 else np.nan)
            rows.append({"split": split, "model": model, "n": len(group),
                         "scaffolds": group.scaffold.nunique(), "MAE": means[model],
                         "RMSE": np.sqrt(error[model].pow(2).mean()), "spearman_rho": rho})

        diffs = absolute.sub(absolute[reference], axis="index")
        by_scaffold = diffs.groupby(group.scaffold, sort=True)
        totals = by_scaffold.sum()
        sizes = by_scaffold.size()
        count = len(totals)
        rng = np.random.default_rng(settings["seed"])
        draws = rng.integers(count, size=(settings["resamples"], count))
        errors_by_draw = totals.to_numpy()[draws].sum(axis=1) / sizes.to_numpy()[draws].sum(axis=1)[:, None]
        lower, upper = np.quantile(errors_by_draw, [0.025, 0.975], axis=0)
        for i, model in enumerate(models):
            contrasts.append({"split": split, "model": model, "reference": reference, "n": len(group),
                              "scaffolds": count, "delta_mae": means[model] - means[reference],
                              "ci_low": lower[i], "ci_high": upper[i]})
    return pd.DataFrame(rows), pd.DataFrame(contrasts)


def verify_original_metrics(metrics):
    original = csv(EXP / "model_results/metrics.csv").set_index(["split", "model"])
    repeat = metrics.set_index(["split", "model"]).loc[original.index]
    np.testing.assert_allclose(repeat[["n", "MAE", "RMSE"]], original[["n", "MAE", "RMSE"]],
                               rtol=0, atol=1e-12)


def within_assay(predictions, plan):
    # Reuse the project's exact pick, threshold and tie rules on each split separately.
    rule = json.loads((EXP / "followup/top3_protocol.json").read_text(encoding="utf-8"))
    rule["models"] = [m for m in plan["models"] if m != "TrainMedian"]
    results, picks = [], []
    for split, group in predictions.groupby("split", sort=False):
        _, hits, chosen, _ = calculate(group, rule)
        hits = hits.loc[hits.method.isin(rule["models"])].copy()
        chosen = chosen.loc[chosen.method.isin(rule["models"])].copy()
        hits["ef_at_3"] = hits.hits / hits.random_expected_hits
        hits.insert(0, "split", split)
        chosen.insert(0, "split", split)
        results.append(hits.rename(columns={"method": "model"}))
        picks.append(chosen.rename(columns={"method": "model"})[
            ["split", "document_id", "assay_id", "model", "pick", "molecule_id", "measured_pIC50", "is_hit"]
        ])
    return pd.concat(results, ignore_index=True), pd.concat(picks, ignore_index=True)


def plot(metrics, paired, models):
    style()
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.4, 3.8), sharey=True, layout="constrained")
    y = np.arange(len(models))
    for split, label, shift, color in [("validation", "Validation", -0.13, BLUE), ("test", "Test", 0.13, OCHRE)]:
        scores = metrics.loc[metrics.split.eq(split)].set_index("model").loc[models]
        left.scatter(scores.MAE, y + shift, label=label, color=color, s=48, zorder=3)
    left.set_yticks(y, [("Training median" if m == "TrainMedian" else m) for m in models])
    left.invert_yaxis()
    left.set_ylim(len(y)-0.45, -0.5)
    left.set_xlim(left=0)
    left.set_xlabel("MAE (pIC₅₀)")
    left.set_title("Absolute prediction error", loc="left", weight="bold")
    left.legend(loc="lower left", bbox_to_anchor=(0, 1.04), ncol=2, fontsize=9)
    test = paired.loc[paired.split.eq("test")].set_index("model").loc[models]
    right.axvline(0, color=INK, linestyle="--", linewidth=1, alpha=0.75)
    for i, row in enumerate(test.itertuples()):
        color = INK if row.Index == row.reference else TEAL
        right.plot([row.ci_low, row.ci_high], [i, i], linewidth=2.2, color=color)
        right.scatter(row.delta_mae, i, s=40, color=color, zorder=3)
    right.set_xlabel("Model MAE − random forest MAE (pIC₅₀)")
    right.set_title("Test error difference", loc="left", weight="bold")
    right.text(0, 1.13, "95% paired scaffold-bootstrap intervals", transform=right.transAxes, fontsize=9)
    for axis in (left, right):
        axis.grid(axis="x", alpha=0.18)
        axis.tick_params(axis="y", length=0)
    finish(fig, "comparison.png", HERE)


def main():
    path = HERE / "evaluation_protocol.json"
    plan = json.loads(path.read_text(encoding="utf-8"))
    variant = "ChemBERTa-2 atom-aware"
    files = {**plan["prediction_files"], variant: "b2/atom_aware/predictions.csv"}
    all_scores = load_predictions({**plan, "models": [*plan["models"], variant], "prediction_files": files})
    predictions = all_scores.drop(columns=variant)
    settings = plan["paired_uncertainty"]
    metrics, paired = error_metrics(predictions, plan["models"], settings)
    verify_original_metrics(metrics)
    sensitivity = []
    for reference in ["ChemBERTa-2", settings["reference"]]:
        scores, differences = error_metrics(all_scores, [variant, reference], {**settings, "reference": reference})
        by_split = scores.loc[scores.model.eq(variant)].merge(differences, on=["split", "model", "n", "scaffolds"],
                                                              validate="one_to_one")
        sensitivity.append(by_split)
    hits, picks = within_assay(predictions, plan)
    tables = {"heldout_predictions.csv": predictions, "metrics.csv": metrics, "paired_mae.csv": paired,
              "top3_results.csv": hits, "top3_picks.csv": picks,
              "tokenizer_sensitivity.csv": pd.concat(sensitivity, ignore_index=True)}
    for name, data in tables.items():
        data.to_csv(HERE / name, index=False)
    plot(metrics, paired, plan["models"])
    report = {"protocol_sha256": digest(path), "comparison_code_sha256": digest(Path(__file__)),
              "output_counts": {k: len(v) for k, v in tables.items()},
              "prediction_sha256": {k: digest(HERE / v) for k, v in files.items()},
              "tokenizer_protocol_sha256": digest(HERE / "b2/protocol.json"),
              "table_sha256": {k: digest(HERE / k) for k in tables}}
    (HERE / "evaluation_manifest.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(metrics.to_string(index=False))


if __name__ == "__main__":
    main()
