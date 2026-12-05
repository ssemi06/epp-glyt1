"""Audit frozen-model interval coverage and plot the three finalists in the original screen."""

import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
sys.path.insert(0, str(EXP / "feedback"))
from figures import BLUE, INK, OCHRE, TEAL, finish, style
from selection_diagnostics import BIN_EDGES, BIN_NAMES

MODELS = {"RandomForest": ("Random forest", BLUE), "Chemprop": ("Chemprop", TEAL)}
METHODS = ["absolute", "scaled", "scaffold_absolute"]


def load_intervals():
    data = pd.read_csv(HERE / "intervals.csv")
    points = pd.read_csv(HERE / "frozen_points.csv")
    keys = ["molecule_id", "model"]
    if (points.duplicated(keys).any() or len(data) != len(METHODS) * len(points)
            or set(data["method"]) != set(METHODS) or set(data.model) != set(MODELS)
            or set(data.split) != {"calibration", "test", "candidate"}):
        raise ValueError("Unexpected model, method, split, or row count")
    reference = points.set_index(keys).sort_index()
    cols = ["split", "scaffold", "nearest_train_similarity", "observed", "prediction"]
    for _, part in data.groupby("method"):
        pd.testing.assert_frame_equal(part.set_index(keys).sort_index()[cols], reference[cols])
    if data.scaffold.isna().any() or not np.isfinite(data[["lower", "prediction", "upper", "width"]]).all().all():
        raise ValueError("Missing scaffold or nonfinite frozen-model interval")
    np.testing.assert_allclose(data.upper - data.lower, data.width, atol=1e-12)
    if (data.lower > data.prediction).any() or (data.prediction > data.upper).any():
        raise ValueError("Interval excludes its own center")
    measured = data.split.ne("candidate")
    if data.loc[measured, "observed"].isna().any() or data.loc[~measured, "observed"].notna().any():
        raise ValueError("Unexpected missing or present measurement")
    data["hit"] = data.observed.between(data.lower, data.upper)
    if not np.array_equal(data.loc[measured, "hit"], data.loc[measured, "covered"]):
        raise ValueError("Recomputed coverage differs from the calibrated intervals")
    if data.loc[data.split.eq("calibration"), "scaffold"].isin(data.loc[data.split.eq("test"), "scaffold"]).any():
        raise ValueError("Calibration and evaluation share scaffolds")
    data["similarity_bin"] = pd.cut(data.nearest_train_similarity, bins=BIN_EDGES,
                                    labels=BIN_NAMES, right=False)
    if data.similarity_bin.isna().any():
        raise ValueError("Some similarities are outside the screening bins")
    return data


def coverage(group):
    scaffold_hits = group.groupby("scaffold").hit
    return {
        "n_test_molecules": len(group), "n_test_molecules_covered": int(group.hit.sum()),
        "test_molecule_coverage": group.hit.mean(), "n_test_scaffolds": group.scaffold.nunique(),
        "n_test_scaffolds_all_tested_molecules_covered": int(scaffold_hits.all().sum()),
        "test_all_molecules_within_scaffold_coverage": scaffold_hits.all().mean(),
        "test_scaffold_mean_molecule_coverage": scaffold_hits.mean().mean(),
        "test_mean_width": group.width.mean(), "test_median_width": group.width.median(),
    }


def assess(data):
    summaries, by_scaffold, by_similarity = [], [], []
    for (model, method), frame in data.groupby(["model", "method"], sort=False):
        pair = {"model": model, "method": method}
        calibration = frame.loc[frame.split.eq("calibration")]
        test = frame.loc[frame.split.eq("test")]
        candidates = frame.loc[frame.split.eq("candidate")]
        summaries.append({**pair, "n_calibration_molecules": len(calibration),
                          "n_calibration_scaffolds": calibration.scaffold.nunique(), **coverage(test)})
        for scaffold, molecules in test.groupby("scaffold"):
            by_scaffold.append({**pair, "scaffold": scaffold, "n_test_molecules": len(molecules),
                                "n_test_molecules_covered": int(molecules.hit.sum()),
                                "all_test_molecules_covered": molecules.hit.all(),
                                "test_molecule_coverage": molecules.hit.mean(),
                                "test_median_width": molecules.width.median()})
        for name in BIN_NAMES:
            cal = calibration.loc[calibration.similarity_bin.eq(name)]
            eval_bin = test.loc[test.similarity_bin.eq(name)]
            selected = candidates.loc[candidates.similarity_bin.eq(name)]
            by_similarity.append({**pair, "similarity_bin": name, "n_calibration_molecules": len(cal),
                                  "n_calibration_scaffolds": cal.scaffold.nunique(),
                                  "n_candidate_molecules": len(selected), **coverage(eval_bin)})
    overall, per_scaffold, bins = map(pd.DataFrame, (summaries, by_scaffold, by_similarity))
    overall.to_csv(HERE / "coverage_summary.csv", index=False)
    per_scaffold.to_csv(HERE / "coverage_by_scaffold.csv", index=False)
    bins.to_csv(HERE / "coverage_by_similarity.csv", index=False)
    return overall, bins


def render(data, overall, bins):
    style()
    fig, (left, right) = plt.subplots(1, 2, figsize=(12.2, 5.5), gridspec_kw={"width_ratios": [.94, 1.06]})
    fig.subplots_adjust(left=.128, right=.975, top=.74, bottom=.23, wspace=.44)
    fig.suptitle("How precisely can GlyT1 activity be predicted?", x=.029, y=.975,
                 ha="left", fontsize=18, fontweight="bold")
    baseline = overall.loc[overall.method.eq("absolute")].iloc[0]
    fig.text(.030, .886,
             f"Frozen screening models   ·   {baseline.n_calibration_scaffolds} calibration scaffolds"
             f" ({baseline.n_calibration_molecules} molecules)   ·   {baseline.n_test_scaffolds} evaluation scaffolds"
             f" ({baseline.n_test_molecules} molecules)", color="#495E6D", fontsize=10.5)
    representatives = pd.read_csv(EXP / "full_library/selection/representatives_all_models.csv").sort_values("qualified_rank")
    ids = representatives.molecule_id.tolist()
    points = data.loc[data.split.eq("candidate") & data.method.eq("absolute")]
    if set(ids) != set(points.molecule_id):
        raise ValueError("Finalists differ from the original screen")
    threshold = json.loads((EXP / "screening/protocol.json").read_text(encoding="utf8"))["min_predicted_pIC50"]
    left.axvline(threshold, color=OCHRE, lw=1.1, ls="--", zorder=1)
    y = np.arange(len(ids))
    for index, (model, (label, color)) in enumerate(MODELS.items()):
        rows = points.loc[points.model.eq(model)].set_index("molecule_id").loc[ids]
        left.errorbar(rows.prediction, y + (index-.5)*.26, xerr=np.array([rows.prediction-rows.lower,
                      rows.upper-rows.prediction]), fmt="o" if index == 0 else "s", ms=5.5, lw=2.1,
                      capsize=4, color=color, label=label, zorder=2)
    left.set_yticks(y, ids, fontsize=9.6)
    left.set(ylim=(len(ids)-.45, -.55), xlabel="GlyT1 inhibition (pIC₅₀)")
    left.set_title("Finalists  ·  nominal 90% intervals", loc="left", fontsize=12, fontweight="bold", pad=11)
    left.grid(axis="x", color="#D8DFE3", lw=.65, zorder=0)
    left.tick_params(axis="y", length=0)
    left.spines["left"].set_visible(False)
    left.legend(handles=[Line2D([], [], color=BLUE, marker="o", lw=1.8, label="Random forest"),
                         Line2D([], [], color=TEAL, marker="s", lw=1.8, label="Chemprop"),
                         Line2D([], [], color=OCHRE, ls="--", label=f"Cutoff {threshold:g}")],
                loc="upper left", bbox_to_anchor=(-.035, -.18), ncol=3, columnspacing=1.1,
                handlelength=1.6, fontsize=8.2)

    xs = np.arange(len(BIN_NAMES))
    for model_index, (model, (label, color)) in enumerate(MODELS.items()):
        for method, marker, line in (("absolute", "o", "--"), ("scaled", "D", "-")):
            rows = bins.loc[bins.model.eq(model) & bins.method.eq(method)].set_index("similarity_bin").loc[list(BIN_NAMES)]
            right.plot(xs + (model_index-.5)*.075, rows.test_median_width, marker=marker, linestyle=line,
                       linewidth=1.4, ms=5.5, color=color, markerfacecolor="white" if method=="absolute" else color)
    counts = bins.loc[bins.model.eq("RandomForest") & bins.method.eq("absolute")].set_index("similarity_bin")
    tick_labels = [f"{label}\n{int(counts.at[label,'n_calibration_molecules'])} / {int(counts.at[label,'n_test_molecules'])}"
                   for label in BIN_NAMES]
    right.set_xticks(xs, tick_labels, fontsize=8.0)
    right.set(xlim=(-.28, len(BIN_NAMES)-.72), ylabel="Median evaluation interval width (pIC₅₀ units)",
              xlabel="Nearest training similarity  ·  calibration / evaluation counts")
    right.set_ylim(bottom=0)
    right.set_title("Interval width by chemical similarity", loc="left", fontsize=12, fontweight="bold", pad=11)
    right.grid(axis="y", color="#D8DFE3", lw=.65)
    right.legend(handles=[Line2D([], [], color=INK, ls="--", marker="o", markerfacecolor="white", label="Absolute residual"),
                          Line2D([], [], color=INK, ls="-", marker="D", label="Spread-scaled residual")],
                 loc="upper left", bbox_to_anchor=(-.025, -.255), ncol=2,
                 columnspacing=1.2, handlelength=1.9, fontsize=8.2)
    fig.text(.030, .013, "Finalist bars use the molecule-level absolute-residual calibration. "
             "Empty evaluation bins have no width estimate. Activity in the finalists has yet to be measured.",
             fontsize=8.7, color="#465A68")
    finish(fig, "intervals.png", HERE)


if __name__ == "__main__":
    intervals = load_intervals()
    summary, similarity = assess(intervals)
    render(intervals, summary, similarity)
