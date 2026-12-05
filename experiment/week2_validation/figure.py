"""Plot paired frozen-model predictions for the literature-derived validation cohort."""

import json
import math
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
import pandas as pd

HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parent
sys.path.insert(0, str(EXPERIMENT))
from figures import BLUE, INK, OCHRE, finish, style


def render(folder=HERE):
    folder = Path(folder)
    scores = pd.read_csv(folder / "predictions.csv")
    rules = json.loads((EXPERIMENT / "screening/protocol.json").read_text(encoding="utf-8"))
    cutoff = rules["min_predicted_pIC50"]
    models = scores[["rf_pic50", "chemprop_pic50"]]
    lower = math.floor((min(models.min().min(), cutoff) - 0.1) * 2) / 2
    upper = math.ceil((max(models.max().max(), cutoff) + 0.1) * 2) / 2
    groups = list(scores.groupby(["document_id", "assay_id"], sort=True))

    style()
    fig, panels = plt.subplots(1, len(groups), squeeze=False, figsize=(4.55 * len(groups), 5.2),
                               sharex=True, sharey=True)
    fig.subplots_adjust(left=.085, right=.985, bottom=.17, top=.72, wspace=.12)
    fig.suptitle("GlyT1 predictions in held-out patents", x=.075, y=.98,
                 ha="left", fontsize=17, fontweight="bold")
    fig.legend(handles=[
        Line2D([], [], linestyle="", marker="o", color=BLUE, label="Active by reported IC₅₀ bound"),
        Line2D([], [], linestyle="", marker="D", color=OCHRE, label="Below activity cutoff by reported IC₅₀ bound"),
    ], loc="upper left", bbox_to_anchor=(.07, .92), ncol=2, columnspacing=1.3,
               handletextpad=.35, fontsize=9)
    for ax, ((document, assay), group) in zip(panels.flat, groups):
        active = group.observed_active
        ax.axhline(cutoff, color=INK, lw=1, ls="--", zorder=1)
        ax.axvline(cutoff, color=INK, lw=1, ls="--", zorder=1)
        ax.grid(color="#E4E9ED", lw=.65, zorder=0)
        ax.set_axisbelow(True)
        for label, color, marker, size in [(True, BLUE, "o", 42), (False, OCHRE, "D", 54)]:
            part = group.loc[active.eq(label)]
            ax.scatter(part.rf_pic50, part.chemprop_pic50, s=size, marker=marker, c=color,
                       edgecolors="white", linewidths=.7, alpha=.82 if label else 1, zorder=2 if label else 3)
        patent, = group.patent_id.unique()
        ax.set_title(f"{patent}  ·  {document}", loc="left", fontsize=10.3, fontweight="bold", pad=25)
        ax.text(0, 1.025, f"{assay}    ·    Active {int(active.sum())}    Below cutoff {int((~active).sum())}",
                transform=ax.transAxes, color="#465E6D", fontsize=10, ha="left")
        ax.set(xlim=(lower, upper), ylim=(lower, upper), aspect="equal", xlabel="Random forest pIC₅₀")
        ax.xaxis.set_major_locator(MultipleLocator(.5))
        ax.yaxis.set_major_locator(MultipleLocator(.5))
    panels[0, 0].set_ylabel("Chemprop pIC₅₀")
    fig.text(.075, .035, f"Each marker is one molecule. Dashed lines indicate the frozen pIC₅₀ cutoff ({cutoff:g}) for both models.",
             fontsize=9.3)
    finish(fig, "validation.png", folder)


if __name__ == "__main__":
    render()
