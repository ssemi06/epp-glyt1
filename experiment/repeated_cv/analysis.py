"""Summarize paired RF and Chemprop fits on repeated scaffold holdouts."""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
PRIMARY = HERE / "primary"
ARCHIVE = EXP / "model_results"
sys.path.insert(0, str(EXP))
from figures import BLUE, INK, OCHRE, TEAL, finish, plt, style

RF, CP, SELECTED = "RandomForest", "Chemprop", "ValidationSelected"
MODELS = ["TrainMedian", RF, CP, SELECTED]
METRICS = ["MAE", "RMSE", "AUROC"]


def read_csv(path):
    return pd.read_csv(path, keep_default_na=False)


def performance(predictions, choices, threshold):
    records = []
    for (seed, split), frame in predictions.groupby(["split_seed", "split"], sort=False):
        active = frame.pIC50 >= threshold
        count = int(active.sum())
        for model in MODELS:
            estimate = frame[choices.loc[seed] if model == SELECTED else model]
            error = estimate - frame.pIC50
            records.append({
                "split_seed": seed, "split": split, "model": model, "n": len(frame),
                "n_scaffolds": frame.scaffold.nunique(), "n_active": count, "n_below": len(frame) - count,
                "MAE": error.abs().mean(), "RMSE": np.sqrt(error.pow(2).mean()),
                "AUROC": roc_auc_score(active, estimate) if 0 < count < len(frame) else np.nan,
            })
    return pd.DataFrame(records)


def benchmark(threshold):
    archived = read_csv(ARCHIVE / "predictions.csv")
    selection = json.loads((ARCHIVE / "selection.json").read_bytes())
    seed = selection["seed"]
    archived["split_seed"] = seed
    metrics = performance(archived, pd.Series({seed: selection["selected_model"]}), threshold)
    original = read_csv(ARCHIVE / "metrics.csv").set_index(["split", "model"])
    check = metrics.set_index(["split", "model"]).loc[original.index]
    np.testing.assert_allclose(original[["n", "MAE", "RMSE"]], check[["n", "MAE", "RMSE"]], rtol=0, atol=1e-12)
    return metrics


def validate_inputs(splits, predictions, decisions, leads):
    keys = ["split_seed", "molecule_id"]
    holdout = splits.loc[splits.split.isin(["validation", "test"])].set_index(keys)
    scored = predictions.set_index(keys)
    if not holdout.index.is_unique or not scored.index.is_unique:
        raise ValueError("Duplicate held-out molecule identifier within a repeated split")
    meta = ["split", "smiles", "scaffold", "pIC50"]
    pd.testing.assert_frame_equal(holdout[meta].sort_index(), scored[meta].sort_index(), check_exact=True)
    if not np.isfinite(predictions[["pIC50", "TrainMedian", RF, CP]].to_numpy()).all():
        raise ValueError("Non-finite primary prediction or measured value")
    training_medians = splits.query("split == 'train'").groupby("split_seed").pIC50.median()
    np.testing.assert_allclose(predictions.TrainMedian, predictions.split_seed.map(training_medians),
                               rtol=0, atol=1e-12)
    if set(decisions.index) != set(splits.split_seed):
        raise ValueError("Selection decisions do not cover all repeated partitions")
    frozen = read_csv(EXP / "full_library/selection/representatives_all_models.csv").set_index("molecule_id")
    expected = pd.MultiIndex.from_product([decisions.index, frozen.index], names=keys).sort_values()
    saved = leads.set_index(keys).sort_index()
    pd.testing.assert_index_equal(saved.index, expected)
    np.testing.assert_array_equal(leads.smiles, leads.molecule_id.map(frozen.smiles))
    np.testing.assert_array_equal(leads.selected_model, leads.split_seed.map(decisions.selected_model))
    if not np.isfinite(leads[[RF, CP, "selected_pIC50"]].to_numpy()).all():
        raise ValueError("Non-finite score on an original representative")
    np.testing.assert_allclose(leads.selected_pIC50, np.where(leads.selected_model.eq(RF), leads[RF], leads[CP]),
                               rtol=0, atol=1e-12)


def comparisons(metrics, decisions):
    values = metrics.loc[metrics.model.isin([RF, CP])].pivot(index=["split_seed", "split"], columns="model",
                                                             values=["MAE", "AUROC"])
    paired = pd.DataFrame(index=values.index)
    for key in ["MAE", "AUROC"]:
        difference = values[key][CP] - values[key][RF]
        paired["Chemprop_minus_RF_" + key] = difference
        advantage = -difference if key == "MAE" else difference
        paired[key + "_winner"] = np.select([advantage > 0, advantage < 0, advantage == 0],
                                            [CP, RF, "tie"], default="undefined")
    validation = values.xs("validation", level="split")["MAE"]
    selected = validation[[RF, CP]].idxmin(axis=1)  # original exact-tie rule favors RF
    np.testing.assert_array_equal(selected, decisions.loc[selected.index, "selected_model"])
    np.testing.assert_allclose(validation[[RF, CP]], decisions.loc[selected.index,
                               ["RF_validation_MAE", "Chemprop_validation_MAE"]], atol=1e-12, rtol=0)
    paired["validation_selected"] = paired.index.get_level_values("split_seed").map(selected)
    return paired.reset_index()


def distribution(values, by):
    grouped = values.groupby(by, sort=False, dropna=False).value
    return grouped.agg(n_defined="count", median="median", q1=lambda x: x.quantile(0.25),
                       q3=lambda x: x.quantile(0.75), minimum="min", maximum="max").reset_index()


def metric_summary(metrics, paired):
    raw = metrics.melt(id_vars=["split", "model"], value_vars=METRICS, var_name="metric")
    delta = paired.rename(columns={"Chemprop_minus_RF_" + key: key for key in ["MAE", "AUROC"]})
    delta = delta.melt(id_vars="split", value_vars=["MAE", "AUROC"], var_name="metric")
    delta["model"] = "Chemprop_minus_RF"
    return distribution(pd.concat([raw, delta], ignore_index=True), ["split", "model", "metric"])


def summarize_leads(lead_scores):
    leads = lead_scores.rename(columns={"selected_pIC50": SELECTED}).melt(
        id_vars=["split_seed", "molecule_id"], value_vars=[RF, CP, SELECTED],
        var_name="model", value_name="value")
    groups = leads.groupby(["split_seed", "model"]).value
    leads["rank_within_three"] = groups.rank(ascending=False, method="min").astype(int)
    leads["rank_tie"] = leads.duplicated(["split_seed", "model", "value"], keep=False)
    keys = ["model", "molecule_id"]
    summary = distribution(leads, keys)
    ranks = leads.groupby(keys).rank_within_three.value_counts().unstack(fill_value=0)
    ranks = ranks.reindex(columns=[1, 2, 3], fill_value=0).set_axis(["rank1", "rank2", "rank3"], axis=1)
    summary = summary.join(ranks, on=keys, validate="one_to_one")
    shared = leads.loc[leads.rank_within_three.eq(1) & leads.rank_tie].groupby(keys).size()
    summary["shared_top"] = summary.set_index(keys).index.map(shared).fillna(0).astype(int)
    return leads.rename(columns={"value": "predicted_pIC50"}), summary


def plot(metrics, reference):
    style()
    fig, axes = plt.subplots(2, 2, figsize=(8.6, 6.3), sharey="col", layout="constrained")
    for row, split in enumerate(["validation", "test"]):
        panel = metrics.loc[metrics.split.eq(split) & metrics.model.isin([RF, CP])]
        old = reference.loc[reference.split.eq(split)].set_index("model")
        for col, measure in enumerate(["MAE", "AUROC"]):
            ax = axes[row, col]
            scores = panel.pivot(index="split_seed", columns="model", values=measure)[[RF, CP]]
            # Give each seed an identical horizontal offset for its two paired scores.
            for offset, pair in zip(np.linspace(-0.065, 0.065, len(scores)), scores.to_numpy()):
                ax.plot(np.array([0, 1]) + offset, pair, color="#9aa7af", alpha=0.75, lw=0.85, zorder=1)
                ax.scatter(np.array([0, 1]) + offset, pair, c=[BLUE, TEAL], s=18, zorder=3)
            boxes = ax.boxplot([scores[m].dropna() for m in [RF, CP]], positions=[0, 1], widths=0.32,
                               whis=(0, 100), showfliers=False, patch_artist=True, manage_ticks=False,
                               medianprops={"color": INK, "linewidth": 2}, zorder=2)
            for box, color in zip(boxes["boxes"], [BLUE, TEAL]):
                box.set(facecolor=color, edgecolor=color, alpha=0.22)
            ax.scatter([0, 1], old.loc[[RF, CP], measure], marker="D", s=54,
                       facecolors="white", edgecolors=OCHRE, linewidths=1.8, zorder=4)
            ax.set(xlim=(-0.36, 1.36), xticks=[0, 1], xticklabels=["Random forest", "Chemprop"])
            if row == 0:
                ax.set_title("Absolute error" if col == 0 else "Active-compound ranking",
                             loc="left", fontweight="bold", fontsize=13)
            ax.set_ylabel(f"{split.title()} MAE (pIC₅₀)" if col == 0 else f"{split.title()} AUROC")
            if col == 1:
                ax.axhline(0.5, color="#89969D", ls=":", lw=1)
            ax.grid(axis="y", alpha=0.19)
    handles = [Line2D([], [], color="#9aa7af", marker="o", markersize=4, lw=1, label="Same repeated split"),
               Line2D([], [], color=OCHRE, marker="D", markerfacecolor="white", ls="none", label="Original split")]
    fig.legend(handles=handles, loc="outside lower center", ncols=2, frameon=False)
    finish(fig, "repeated_performance.png", HERE)


def main():
    protocol = json.loads((HERE / "protocol.json").read_bytes())
    splits = read_csv(HERE / "splits.csv")
    predictions = read_csv(PRIMARY / "predictions.csv")
    leads = read_csv(PRIMARY / "lead_predictions.csv")
    choices = read_csv(PRIMARY / "decisions.csv").set_index("split_seed")
    if sorted(choices.index) != sorted(protocol["split_seeds"]):
        raise ValueError("Primary seeds differ from the predefined list")
    validate_inputs(splits, predictions, choices, leads)
    threshold = protocol["active_cutoff_pIC50"]
    if threshold != json.loads((EXP / "screening/protocol.json").read_bytes())["min_predicted_pIC50"]:
        raise ValueError("Activity threshold differs from the original screen")
    metrics = performance(predictions, choices.selected_model, threshold)
    paired = comparisons(metrics, choices)
    lead_rows, lead_summary = summarize_leads(leads)
    reference = benchmark(threshold)
    tables = {"metrics.csv": metrics, "paired_differences.csv": paired,
              "metric_summary.csv": metric_summary(metrics, paired), "reference_metrics.csv": reference,
              "lead_ranks.csv": lead_rows, "lead_summary.csv": lead_summary}
    for filename, tabular in tables.items():
        tabular.to_csv(HERE / filename, index=False)
    plot(metrics, reference)
    print(f"Evaluated {choices.shape[0]} paired refits and {leads.molecule_id.nunique()} original representatives.")


if __name__ == "__main__":
    main()
