"""Plot early retrieval with explicit no-backfill behavior and source-specific attrition."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from figures import BLUE, TEAL, OCHRE, finish, style


def render():
    curves = pd.read_csv(HERE / "metrics_curves.csv")
    summary = pd.read_csv(HERE / "metrics_summary.csv").query("cohort == 'all'")
    flow = pd.read_csv(HERE / "replay_flow.csv")
    style()
    fig = plt.figure(figsize=(10.4, 7.45))
    gs = fig.add_gridspec(2, 2, height_ratios=[2.05, 1.12], left=.098, right=.98, top=.83, bottom=.115,
                          wspace=.13, hspace=.57)
    fig.suptitle("Can the screen recover known human GlyT1 actives?", ha="left", x=.072, y=.975,
                 fontsize=17, fontweight="bold")
    fig.text(.072, .917, "A hit is a measured active. Each panel contains the same positive structures "
             "and a different unlabeled ChEMBL background.", fontsize=9.7)
    palette = [("rf_score", "RF score", BLUE), ("chemprop_score", "Chemprop score", TEAL),
               ("scaffold_rf", "Full screen, one per scaffold", OCHRE)]
    axes = []
    for j, (panel, title) in enumerate([("random", "A   Random background"), ("matched", "B   Property-matched background")]):
        ax = fig.add_subplot(gs[0, j], sharey=axes[0] if axes else None)
        axes.append(ax)
        data = curves[curves.panel.eq(panel)]
        meta = summary[(summary.panel == panel) & (summary.method == "scaffold_rf")].iloc[0]
        limit = meta.k_5pct / meta.n_total
        for key, label, color in palette:
            rows = data[data.method.eq(key) & data.fraction_screened.le(limit+1e-9)].sort_values("k")
            ax.step(100 * rows.fraction_screened, rows.operational_fraction_recovered * 100,
                    color=color, label=label, where="post", lw=2.1)
        ax.plot([0, 5], [0, 5], color="#687680", lw=1.1, ls="--", label="Random order, expected")
        ax.axvline(1, lw=.9, color="#B8C1C9", ls=":")
        ax.set(xlim=(0, limit*100+.015), xlabel="Screening budget (% of panel)")
        ax.set_title(title, loc="left", fontsize=12, fontweight="bold", pad=21)
        ax.text(0, 1.025, f"{int(meta.n_active):,} actives  +  {int(meta.n_background):,} background structures",
                transform=ax.transAxes, color="#526575", fontsize=9)
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
        ax.xaxis.set_major_locator(MaxNLocator(nbins=6, integer=True))
        ax.grid(axis="y", color="#DFE6E9", linewidth=.7)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("Measured actives recovered")
    axes[0].set_ylim(bottom=0)
    axes[1].tick_params(labelleft=False)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(.083, .402), ncol=4, fontsize=8.6,
               handlelength=2.4, columnspacing=1.3)

    ax = fig.add_subplot(gs[1, :])
    steps = ["input", "activity", "bitopertin_dissimilarity", "training_support", "physicochemical"]
    x = np.arange(len(steps))
    for source, name, color, dx in [("scaffold_test", "Scaffold test", BLUE, -.16),
                                     ("external_patent", "External patents", TEAL, .16)]:
        sub = flow[flow.source.eq(source)].set_index("panel")[steps]
        if not sub.loc["random"].equals(sub.loc["matched"]):
            raise ValueError("Active counts before scaffold competition must be panel-independent")
        values = sub.loc["random"].to_numpy()
        bars = ax.bar(x+dx, values, width=.29, color=color, label=name)
        ax.bar_label(bars, padding=1.5, fontsize=9)
    ax.set_title("C   Known actives retained by each frozen filter", loc="left", fontsize=12, fontweight="bold", pad=9)
    ax.set_xticks(x, ["Input", "RF activity", "Bitopertin distance\nand scaffold", "Training-neighbor\nsimilarity", "Physicochemical\nlimits"])
    ax.set_ylabel("Actives retained")
    ax.margins(y=.18)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=4))
    ax.grid(axis="y", color="#DFE6E9", linewidth=.7)
    ax.set_axisbelow(True)
    ax.legend(loc="upper right", ncol=2, fontsize=9)
    fig.text(.072, .025, "A–B use the available eligible structures at each budget. After eligible "
             "structures run out, the full-screen curve stays flat.", fontsize=9)
    finish(fig, "enrichment.png", HERE)


if __name__ == "__main__":
    render()
