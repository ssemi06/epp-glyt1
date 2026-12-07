"""학습 자료를 줄였을 때 성능이 어떻게 변하는지, 분자 수와 골격 수 중 무엇이 가르는지 그린다."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from full_library.funnel_figure import BLUE, INK, MUTED, RULE, TEAL, korean_font

ROSE = "#9B3A5C"
ARMS = {"molecules": ("분자를 고르게 뽑았을 때", BLUE),
        "scaffolds": ("골격 그룹째로 뽑았을 때", ROSE)}


def mean_gap(summary, column):
    """두 갈래를 같은 x에서 견줬을 때 평균 세로 간격. 겹치는 구간에서만 잰다."""
    curves = {arm: summary[summary.arm.eq(arm)].sort_values(column) for arm in ARMS}
    lo = max(curve[column].min() for curve in curves.values())
    hi = min(curve[column].max() for curve in curves.values())
    grid = np.linspace(lo, hi, 60)
    values = [np.interp(grid, curve[column], curve.test_MAE_median) for curve in curves.values()]
    return float(np.abs(values[0] - values[1]).mean())


def main():
    summary = pd.read_csv(HERE / "curve_summary.csv")
    detail = pd.read_csv(HERE / "learning_curve.csv")
    facts = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    repeats = facts["repeats"]
    baseline = float(summary.test_median_MAE_median.median())
    spread = facts["label_reproducibility"]
    by_molecules, by_scaffolds = mean_gap(summary, "molecules"), mean_gap(summary, "scaffolds")

    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 10, "pdf.fonttype": 42})
    fig, (left, right) = plt.subplots(1, 2, figsize=(13.2, 6.9), sharey=True)
    fig.subplots_adjust(left=.068, right=.978, top=.715, bottom=.185, wspace=.11)
    fig.text(.020, .944, "자료가 더 필요한가 — 측정이 아니라 골격이 모자랐다",
             fontsize=15.4, weight="bold")
    fig.text(.020, .888,
             f"학습 213개를 20~100%로 줄여 가며 갈래마다 {repeats}번씩 다시 학습했다. "
             "선은 중앙값, 띠는 10~90백분위다.", fontsize=10.2, color=MUTED)
    fig.text(.020, .845,
             "두 갈래는 분자 수가 같고 뽑는 방법만 다르다. 왼쪽에서 벌어진 간격이 "
             "오른쪽에서 닫히면, 성능을 가른 것은 분자 수가 아니라 골격 수다.",
             fontsize=10.2, color=MUTED)

    for axis, column, label in ((left, "molecules", "학습에 쓴 분자 수"),
                                (right, "scaffolds", "학습에 쓴 고유 골격 수")):
        for arm, (name, color) in ARMS.items():
            curve = summary[summary.arm.eq(arm)].sort_values(column)
            axis.fill_between(curve[column], curve.test_MAE_p10, curve.test_MAE_p90,
                              color=color, alpha=.13, linewidth=0, zorder=2)
            axis.plot(curve[column], curve.test_MAE_median, color=color, lw=2.0, zorder=4,
                      marker="o", markersize=5.2, markeredgecolor="white", markeredgewidth=.9)
        axis.axhline(baseline, color=TEAL, lw=1.3, ls=(0, (4, 2.2)), zorder=3)
        axis.set_xlabel(label, labelpad=8)
        for spine in ("top", "right"):
            axis.spines[spine].set_visible(False)
        axis.spines["bottom"].set_color(RULE)
        axis.spines["left"].set_color(RULE)
        axis.tick_params(colors=MUTED, labelsize=9.4)

    left.set_ylabel("시험 MAE (pIC$_{50}$) · 낮을수록 좋다", labelpad=8)
    

    # 같은 분자 수에서 가장 크게 벌어진 지점을 표시한다.
    gaps = facts["diversity_gap_at_matched_fraction"]
    worst = max(gaps, key=lambda key: gaps[key]["gap"])
    row = gaps[worst]
    pair = summary[summary.fraction.eq(float(worst))].set_index("arm")
    x = float(pair.loc["molecules", "molecules"])
    low, high = row["molecules_arm_test_MAE"], row["scaffolds_arm_test_MAE"]
    left.annotate("", xy=(x, low), xytext=(x, high),
                  arrowprops=dict(arrowstyle="<->", color=INK, lw=1.3))
    left.text(x + 6, high + .055,
              f"분자 {int(x)}개로 같은데 골격 "
              f"{int(row['molecules_arm_scaffolds'])}개 대 "
              f"{int(row['scaffolds_arm_scaffolds'])}개 · 차이 {row['gap']:.3f}",
              fontsize=9.6, color=INK, va="bottom", weight="bold")

    right.set_xlim(8, 86)
    right.text(79, 0.981 - .030, "전체 학습 집합  ", fontsize=9.3, color=MUTED,
               ha="right", va="top")

    fig.legend(handles=[
        Line2D([], [], color=BLUE, lw=2.2, marker="o", markersize=5.6, markeredgecolor="white",
               label="분자를 고르게 뽑았을 때 — '측정이 더 많았다면'"),
        Line2D([], [], color=ROSE, lw=2.2, marker="o", markersize=5.6, markeredgecolor="white",
               label="골격 그룹째로 뽑았을 때 — '화학이 덜 다양했다면'"),
        Line2D([], [], color=TEAL, lw=1.4, ls=(0, (4, 2.2)), label="학습 중앙값만 쓴 기준선")],
        loc="lower center", bbox_to_anchor=(.5, .772), ncol=3, frameon=False, fontsize=9.6,
        handletextpad=.7, columnspacing=2.2)
    fig.text(.020, .086,
             f"같은 분자 수에서 두 갈래의 평균 간격은 {by_molecules:.3f}이고, 같은 골격 수에서는 "
             f"{by_scaffolds:.3f}로 줄어든다. 성능을 가른 변수는 골격 수다.",
             fontsize=9.8, color=INK)
    fig.text(.020, .055,
             "213개에서도 곡선이 아직 내려가고 있다 — 자료를 더 모으면 나아질 여지가 남아 있다는 "
             "뜻이며, 어디서 평평해지는지는 이 자료로 알 수 없다.", fontsize=9.8, color=INK)
    fig.text(.020, .022,
             f"참고로 같은 분자를 두 번 이상 잰 기록은 {spread['molecules']}개뿐이고 그 측정 범위의 "
             f"중앙값은 {spread['spread_median']:.2f} pIC$_{{50}}$다. 표본이 작아 잡음 바닥으로 "
             "쓰지 않는다.", fontsize=9.3, color=MUTED)
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"learning_curve.{suffix}", dpi=200)
    print(f"저장: {HERE / 'learning_curve.png'}")
    print(f"같은 분자 수 평균 간격 {by_molecules:.4f} · 같은 골격 수 {by_scaffolds:.4f}")


if __name__ == "__main__":
    main()
