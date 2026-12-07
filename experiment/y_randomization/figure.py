"""라벨을 섞은 모델 500개의 분포 안에서 우리 모델이 어디에 있는지 그린다."""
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
SAND = "#C9D4D6"
PANELS = (
    ("test_MAE", "시험 MAE · 낮을수록 좋다", "lower"),
    ("test_spearman", "시험 순위 상관 (Spearman)", "higher"),
    ("validation_MAE", "검증 MAE · 모델을 고른 잣대", "lower"),
    ("random_panel_AUROC", "회수 패널 AUROC · 선별 주장의 잣대", "higher"),
)


def main():
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    null = pd.read_csv(HERE / "null_distribution.csv")
    table = pd.read_csv(HERE / "null_comparison.csv").set_index("metric")
    permutations = summary["permutations"]
    baseline = summary["train_median_MAE"]

    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 10, "pdf.fonttype": 42})
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.2))
    fig.subplots_adjust(left=.062, right=.978, top=.745, bottom=.140, wspace=.20, hspace=.50)
    fig.text(.020, .953, "라벨을 섞어도 따라오는 숫자와, 따라오지 못하는 숫자",
             fontsize=15.4, weight="bold")
    fig.text(.020, .901,
             f"학습 213개의 pIC$_{{50}}$만 서로 섞어 같은 설정으로 {permutations}번 다시 학습했다. "
             "회색은 그 500개 모델이고, 빨간 선이 우리 모델이다.", fontsize=10.2, color=MUTED)
    fig.text(.020, .860,
             "섞어도 학습 중앙값은 그대로이므로, 우리 모델과 회색 분포의 차이는 오직 "
             "'구조를 읽는 부분'에서만 나온다.", fontsize=10.2, color=MUTED)

    for axis, (metric, label, better) in zip(axes.ravel(), PANELS):
        values = null[metric].to_numpy(dtype=float)
        seen = float(table.loc[metric, "observed"])
        extreme = int(table.loc[metric, "replicates_at_least_as_extreme"])
        p = float(table.loc[metric, "p_value"])
        decisive = p < 0.05
        lo = min(values.min(), seen)
        hi = max(values.max(), seen)
        pad = (hi - lo) * 0.09
        bins = np.linspace(lo - pad, hi + pad, 46)
        axis.hist(values, bins=bins, color=SAND, edgecolor="white", linewidth=.45, zorder=2)
        top = axis.get_ylim()[1]
        axis.axvline(seen, color=ROSE, lw=2.0, zorder=5)
        # 라벨은 귀무 분포의 반대쪽, 즉 막대가 없는 쪽에 두고 그만큼 축을 넓힌다.
        right_side = seen > np.median(values)
        room = (hi - lo) * 0.30
        axis.set_xlim(bins[0] - (0 if right_side else room), bins[-1] + (room if right_side else 0))
        axis.text(seen + (hi - lo) * (0.022 if right_side else -0.022), top * .86,
                  f"우리 모델 {seen:.3f}", fontsize=9.8, color=ROSE, weight="bold",
                  ha="left" if right_side else "right", va="top")
        if metric.endswith("MAE"):
            split = "test" if metric.startswith("test") else "validation"
            mark = baseline[split]
            if lo - pad <= mark <= hi + pad:
                axis.axvline(mark, color=TEAL, lw=1.3, ls=(0, (4, 2.2)), zorder=4)
                axis.text(mark, top * .50, "  학습 중앙값만 쓴 기준선", fontsize=9.0, color=TEAL,
                          va="center")
        verdict = (f"{permutations}개 중 {extreme}개가 따라왔다 · p = {p:.3f}"
                   if extreme else f"{permutations}개 중 하나도 따라오지 못했다 · p = {p:.3f}")
        axis.set_title(label, fontsize=11.6, weight="bold", loc="left", pad=22,
                       color=INK if decisive else MUTED)
        axis.text(0, 1.015, verdict, transform=axis.transAxes, fontsize=9.6,
                  color=ROSE if decisive else MUTED,
                  weight="bold" if decisive else "normal")
        if not decisive:
            axis.text(.985, .04, "섞은 라벨과 구분되지 않는다", transform=axis.transAxes,
                      fontsize=9.6, color=MUTED, ha="right", va="bottom", weight="bold")
        axis.set_ylabel("섞은 모델 수", labelpad=5, fontsize=9.6)
        for spine in ("top", "right"):
            axis.spines[spine].set_visible(False)
        axis.spines["bottom"].set_color(RULE)
        axis.spines["left"].set_color(RULE)
        axis.tick_params(colors=MUTED, labelsize=9.2)

    fig.legend(handles=[
        Line2D([], [], color=SAND, lw=8, label=f"라벨을 섞어 학습한 모델 {permutations}개"),
        Line2D([], [], color=ROSE, lw=2.2, label="우리 모델 (동결된 Random Forest)"),
        Line2D([], [], color=TEAL, lw=1.4, ls=(0, (4, 2.2)), label="학습 중앙값만 쓴 기준선")],
        loc="lower center", bbox_to_anchor=(.5, .062), ncol=3, frameon=False, fontsize=9.6,
        handletextpad=.7, columnspacing=2.4)
    fig.text(.020, .040,
             "구조를 읽는다는 것은 시험 집합에서 분명하다 — 시험 MAE와 순위 상관은 섞은 모델 "
             "500개가 하나도 따라오지 못했다.", fontsize=9.8, color=INK)
    fig.text(.020, .011,
             "그러나 모델을 고른 잣대(검증 MAE)와 선별 주장의 잣대(회수 AUROC)는 섞은 라벨이 "
             "각각 42번과 133번 따라왔다. 이 둘로는 아무것도 주장할 수 없다.",
             fontsize=9.8, color=ROSE)
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"y_randomization.{suffix}", dpi=200)
    print(f"저장: {HERE / 'y_randomization.png'}")


if __name__ == "__main__":
    main()
