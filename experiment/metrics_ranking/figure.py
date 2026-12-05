"""Draw the A-1 model comparisons from the two saved evaluation tables."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from figures import BLUE, INK, TEAL, finish, plt, style


def bars(ax, values, title, floor, ceiling):
    colors = ["#85929C", BLUE, TEAL]
    for position, (value, color) in enumerate(zip(values, colors, strict=True)):
        ax.bar(position, value, width=.65, color=color, zorder=2)
        ax.annotate(f"{value:.2f}", (position, value), xytext=(0, 4 if value >= 0 else -4),
                    textcoords="offset points", ha="center", va="bottom" if value >= 0 else "top",
                    fontsize=10, color=INK)
    ax.axhline(0, color="#697C88", linewidth=.75)
    ax.set(xlim=(-.65, 2.65), ylim=(floor, ceiling), xticks=[])
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
    ax.set_title(title, loc="left", fontweight="bold", fontsize=11)
    ax.grid(axis="y", color="#E4E9ED", linewidth=.7)
    ax.set_axisbelow(True)


def render():
    rankings = pd.read_csv(HERE / "ranking_summary.csv").query("scope == 'assay'")
    classifiers = pd.read_csv(HERE / "classification_metrics.csv").query(
        "scope == 'two_class_document_macro'").set_index("model")
    model_names = ["RandomForest", "Chemprop"]

    style()
    fig, axes = plt.subplots(2, 3, figsize=(9.3, 6.8))
    fig.subplots_adjust(left=.07, right=.98, bottom=.09, top=.74, hspace=.97, wspace=.27)
    fig.suptitle("Prioritizing GlyT1 actives in held-out publications", x=.07, y=.99,
                 ha="left", fontsize=17, fontweight="bold")
    handles = [Patch(color=color, label=label) for color, label in [
        ("#85929C", "Reference"), (BLUE, "Random forest"), (TEAL, "Chemprop")]]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.06, .945), ncol=3)
    fig.text(.07, .83, "Ranking  /  Regression scores evaluated within assays",
             fontsize=12, fontweight="bold")
    fig.text(.07, .42, "Classification  /  Each publication containing both classes has equal weight",
             fontsize=12, fontweight="bold")

    for ax, key, title in zip(axes[0], ["spearman_rho", "ef_at_3", "bedroc_20"],
                              ["Spearman correlation", "Top-3 enrichment (EF)", "BEDROC (α = 20)"],
                              strict=True):
        rows = rankings.loc[rankings.metric.eq(key)].set_index("model").loc[model_names]
        if not np.allclose(rows.random_expected, rows.random_expected.iloc[0]):
            raise ValueError(f"Models use inconsistent random references for {key}")
        values = [rows.random_expected.iloc[0], *rows.estimate]
        lower = min(0., min(values) - .12) if min(values) < 0 else 0.
        upper = max(1.05, max(values) * 1.22)
        bars(ax, values, title, lower, upper)
    for ax, key, title in zip(axes[1], ["AUROC", "AUPRC", "balanced_accuracy"],
                              ["AUROC", "Average precision (AUPRC)", "Balanced accuracy"], strict=True):
        bars(ax, classifiers.loc[["TrainPrevalence", *model_names], key], title, 0, 1.08)
    fig.text(.07, .025, "Ranking reference: random order within each assay.   "
             "Classification reference: training-fold active fraction.", fontsize=9)
    finish(fig, "ranking_classification.png", HERE)


if __name__ == "__main__":
    render()
