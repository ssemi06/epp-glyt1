"""Plot the training additions and paired held-out performance changes."""

from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
BLUE, GREEN, GRAY, DARK = "#00718a", "#26795e", "#dce2e5", "#21343d"


def points(ax, data, value, title, xlabel):
    names = ["RandomForest", "Chemprop"]
    ax.axvline(0, color="#75838a", lw=1)
    for y, name in enumerate(names):
        rows = data[data.model.eq(name)]
        repeat = rows[rows.split_seed.ne(20261121)].sort_values("split_seed")[value].to_numpy()
        original = rows[rows.split_seed.eq(20261121)][value].item()
        if len(repeat) != 10:
            raise ValueError("Ten paired values required")
        ax.scatter(repeat, y + np.linspace(-0.16, 0.16, 10), s=32, c=BLUE, alpha=.69, zorder=3,
                   linewidths=.5, edgecolor="white")
        ax.plot(np.median(repeat), y, "|", ms=21, color=DARK, mew=2.3, zorder=4)
        ax.scatter(original, y+0.26, s=56, marker="D", facecolors="white", edgecolors=DARK, zorder=3)
    ax.set_yticks([0, 1], ["RF", "Chemprop"])
    ax.set_ylim(1.55, -.5)
    ax.set_title(title, loc="left", fontweight="bold", pad=10)
    ax.set_xlabel(xlabel)
    ax.grid(axis="x", color=GRAY, alpha=.7, lw=.7)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)


def main():
    korean = any(f.name == "Malgun Gothic" for f in font_manager.fontManager.ttflist)
    if korean:
        plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
    plt.rcParams.update({"axes.unicode_minus": False, "font.size": 10, "axes.labelcolor": DARK,
                         "text.color": DARK, "axes.titlesize": 12})
    use = lambda ko, en: ko if korean else en
    a2 = EXP / "censored_training"
    bounds = pd.concat(pd.read_csv(a2 / n) for n in ["original_deltas.csv", "repeated_deltas.csv"])
    bounds = bounds[bounds.split.eq("test") & bounds.scope.eq("all")]
    direct = pd.read_csv(OUT / "uptake_metrics.csv").query("split == 'test'").copy()
    direct["MAE_gain"] = -direct.MAE_delta
    audit = json.loads((OUT / "uptake_summary.json").read_text())
    bounded = json.loads((a2 / "curation_summary.json").read_text())
    aux = json.loads((OUT / "chembl/curation_summary.json").read_text())
    added = [bounded["added_parents"], audit["original_added"], aux["auxiliary_unique_isomeric_structures"]]
    fig = plt.figure(figsize=(11.4, 6.3), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[.92, 1.18], wspace=.13, hspace=.12)
    counts = fig.add_subplot(grid[0, :])
    fig.suptitle(use("학습 구조를 추가했을 때의 GlyT1 예측 성능", "GlyT1 predictions after adding training structures"),
                 fontsize=17, fontweight="bold")
    y = np.arange(3)
    counts.barh(y, [213]*3, color=GRAY, height=.56)
    counts.barh(y, added, left=213, color=[BLUE, BLUE, GREEN], height=.56)
    for i, n in enumerate(added):
        counts.text(213 + n + 6, i, f"{213+n:,}  (+{n:,})", va="center", fontsize=10)
        counts.text(8, i, "213", va="center", color=DARK, fontsize=9)
    counts.set_yticks(y, [use("부등호 분류", "Binary bounds"), use("정확한 흡수 IC₅₀ 회귀", "Exact uptake IC₅₀"),
                          use("EC₅₀·Ki 보조 학습", "Auxiliary EC₅₀ and Ki")])
    counts.invert_yaxis()
    counts.set_xlim(0, 585)
    counts.set_title(use("원래 분할에서 사용한 학습 구조 수", "Training structures in the original partition"), loc="left", fontweight="bold")
    counts.spines[:].set_visible(False)
    counts.tick_params(left=False, bottom=False, labelbottom=False)

    points(fig.add_subplot(grid[1, 0]), bounds, "AUROC", use("부등호 라벨 추가 후 시험 AUROC", "Test AUROC with binary bounds"),
           use("추가 후 − 추가 전  (양수이면 개선)", "After − before  (positive is better)"))
    points(fig.add_subplot(grid[1, 1]), direct, "MAE_gain", use("정확한 흡수 IC₅₀ 추가 후 시험 MAE", "Test MAE with exact uptake IC₅₀"),
           use("추가 전 − 추가 후  (pIC₅₀, 양수이면 개선)", "Before − after  (pIC₅₀, positive is better)"))
    legend = [Line2D([], [], marker=m, linestyle="", color=c, markerfacecolor=f, markersize=s, label=l)
              for m, c, f, s, l in [
                  ("o", BLUE, BLUE, 6, use("반복 골격 분할 10개", "Ten repeated scaffold splits")),
                  ("|", DARK, DARK, 15, use("반복 분할 중앙값", "Repeated median")),
                  ("D", DARK, "white", 6, use("원래 분할", "Original split"))]]
    fig.legend(handles=legend, loc="outside lower center", ncols=3, frameon=False)
    fig.savefig(OUT / "expansion_results.png", dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
