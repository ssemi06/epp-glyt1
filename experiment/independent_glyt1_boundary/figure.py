"""Plot frozen-model errors and the composition of the two bins adjacent to Tc 0.30."""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from full_library.funnel_figure import korean_font


def main():
    with (HERE / "by_source_and_band.csv").open(encoding="utf-8", newline="") as handle:
        values = {(r["source"], r["band"]): r for r in csv.DictReader(handle)}
    sources = [("all", "보관 자료 전체"), ("BI_patent", "BI 특허 · SK-N-MC"),
               ("CHEMBL1211224", "Varnes 등 · CHO")]
    bands = ["[0.20,0.30)", "[0.30,0.40)"]
    colors = ["#376C97", "#B45326"]
    plt.rcParams.update({"font.family": korean_font(), "axes.unicode_minus": False, "font.size": 11})
    fig, axes = plt.subplots(1, 2, figsize=(9.1, 4.35), sharey=True)
    fig.subplots_adjust(left=.25, right=.97, top=.73, bottom=.25, wspace=.18)
    for ax, model in zip(axes, ["RF", "Chemprop"]):
        for i, (key, _) in enumerate(sources):
            records = [values[key, band] for band in bands]
            errors = [float(r[model + "_MAE"]) for r in records]
            y = 2 - i
            ax.plot(errors, [y+.10, y-.10], color="#AAB6BE", lw=1.2, zorder=1)
            for err, yy, color in zip(errors, [y+.10, y-.10], colors):
                ax.scatter(err, yy, s=42, color=color, zorder=3)
                ax.text(err + .05, yy, f"{err:.2f}", va="center", color=color, fontsize=9)
        ax.set_title(model, loc="left", weight="bold", pad=8)
        ax.set_xlim(.25, 1.37)
        ax.set_xticks([.3, .6, .9, 1.2])
        ax.set_ylim(-.48, 2.51)
        ax.grid(axis="x", alpha=.24)
        ax.tick_params(axis="both", length=0, pad=5)
        ax.spines[["top", "left", "right"]].set_visible(False)
        ax.set_xlabel(r"평균절대오차 (pIC$_{50}$)")
    axes[0].set_yticks([2, 1, 0], [f"{label}\n{values[key, bands[0]]['parents']}개 / {values[key, bands[1]]['parents']}개"
                                      for key, label in sources])
    fig.suptitle("학습 분자와의 유사도 0.30 양쪽에서 측정한 예측 오차", x=.03, y=.98,
                 ha="left", fontsize=16, weight="bold")
    fig.legend([Line2D([], [], marker="o", linestyle="none", color=c) for c in colors],
               ["0.20 이상 0.30 미만", "0.30 이상 0.40 미만"], loc="upper left",
               bbox_to_anchor=(.02, .91), ncol=2, frameon=False, fontsize=10)
    fig.text(.03, .05, "전체에는 한쪽 구간에만 자료가 있는 시험도 포함된다. 아래 두 행은 같은 시험에서 양쪽을 비교한 결과다.",
             fontsize=9, color="#475867")
    fig.savefig(HERE / "boundary_comparison.png", dpi=240, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
