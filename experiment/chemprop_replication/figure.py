"""같은 귀무 치환 500개를 RF와 Chemprop 두 모델에 돌린 결과를 한 장에 모은다.

보고서 본문 폭 174mm에 들어가는 인쇄용 그림이다. 캔버스를 본문 폭(480pt)으로
잡고 글씨 크기를 인쇄될 크기 그대로 적는다. 조판 지정이 width_mm 174이므로 세로 길이는 자유롭다.

이전 판은 13인치 화면용 캔버스였다. 그대로 본문에 넣으면 배율이 0.5가 되어
9.8pt 글씨가 5pt로 인쇄됐다. 본문이 11pt이므로 읽히지 않았다.
"""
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
from full_library.funnel_figure import BLUE, INK, MUTED, RULE, korean_font

ROSE = "#9B3A5C"
MODELS = {"RandomForest": ("Random Forest", BLUE), "Chemprop": ("Chemprop D-MPNN", ROSE)}
PAGE_WIDTH = 480          # 본문 폭(포인트). 배율 1.0으로 들어간다.
PAGE_HEIGHT = 384


def strip(axes, y, values, color, width=0.30):
    body = axes.violinplot([values], positions=[y], vert=False, widths=width * 2,
                           showextrema=False, showmedians=False)
    for part in body["bodies"]:
        part.set_facecolor(color)
        part.set_alpha(0.22)
        part.set_edgecolor(color)
        part.set_linewidth(0.8)
    axes.plot([np.median(values)], [y], marker="|", markersize=9, color=color, alpha=0.75)


def null_panel(axes, title, metric, rf_null, cp_null, rf_cmp, cp_cmp, limits, pstat_x=None, value_sides=None):
    # value_sides pushes an observed label away from a baseline that runs between the two models.
    rows = {"RandomForest": (1.0, rf_null[metric].to_numpy(float), rf_cmp),
            "Chemprop": (0.0, cp_null[metric].to_numpy(float), cp_cmp)}
    for key, (y, values, cmp) in rows.items():
        label, color = MODELS[key]
        strip(axes, y, values, color)
        axes.plot([cmp["observed"]], [y], marker="D", markersize=5.6, color=color,
                  markeredgecolor="white", markeredgewidth=0.9, zorder=5)
        side = (value_sides or {}).get(key, "center")
        shift = {"left": 5.0, "right": -5.0}.get(side, 0.0)
        axes.annotate(f"{cmp['observed']:.3f}", (cmp["observed"], y + 0.33), ha=side,
                      xytext=(shift, 0), textcoords="offset points",
                      fontsize=8.0, color=color, weight="bold")
        stat = (f"{int(cmp['replicates_at_least_as_extreme'])}/500 · "
                f"p = {cmp['p_value']:.3f}")
        if pstat_x is None:
            axes.annotate(stat, (cmp["observed"], y - 0.46), ha="center",
                          fontsize=7.0, color=MUTED)
        else:
            axes.annotate(stat, (pstat_x, y - 0.46), ha="left", fontsize=7.0, color=MUTED)
    axes.set_xlim(*limits)
    axes.set_yticks([0.0, 1.0])
    axes.set_yticklabels(["Chemprop", "Random Forest"], fontsize=7.8)
    axes.set_ylim(-0.86, 1.80)
    axes.set_title(title, fontsize=8.8, color=INK, loc="left", pad=5)
    for spine in ("top", "right", "left"):
        axes.spines[spine].set_visible(False)
    axes.spines["bottom"].set_color(RULE)
    axes.tick_params(axis="y", length=0)
    axes.tick_params(axis="x", labelsize=7.4)
    axes.grid(axis="x", color=RULE, alpha=0.45, linewidth=0.6)
    axes.set_axisbelow(True)


def main():
    rf_null = pd.read_csv(EXP / "y_randomization/null_distribution.csv")
    cp_null = pd.read_csv(HERE / "null_distribution.csv")
    rf_cmp = pd.read_csv(EXP / "y_randomization/null_comparison.csv").set_index("metric")
    cp_cmp = pd.read_csv(HERE / "null_comparison.csv").set_index("metric")
    rf_curve = pd.read_csv(EXP / "learning_curve/curve_summary.csv")
    cp_curve = pd.read_csv(HERE / "curve_summary.csv")
    post = json.loads((HERE / "posthoc_baselines.json").read_text(encoding="utf-8"))
    facts = json.loads((HERE / "y_randomization_summary.json").read_text(encoding="utf-8"))
    size_rho = post["trivial_baseline"]["scores"]["test"]["spearman"]
    size_mae = post["trivial_baseline"]["scores"]["test"]["MAE"]
    median_mae = facts["train_median_MAE"]["test"]

    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 7.8, "pdf.fonttype": 42})
    fig = plt.figure(figsize=(PAGE_WIDTH / 72, PAGE_HEIGHT / 72), facecolor="white")
    grid = fig.add_gridspec(2, 2, width_ratios=[1.06, 1.0])
    top = fig.add_subplot(grid[0, 0])
    bottom = fig.add_subplot(grid[1, 0])
    right = fig.add_subplot(grid[0, 1])
    lower = fig.add_subplot(grid[1, 1], sharex=right)
    fig.subplots_adjust(left=.142, right=.975, top=.800, bottom=.088, wspace=.30, hspace=.62)

    null_panel(top, "① 시험 MAE — 섞은 라벨 500개 대 우리 모델", "test_MAE",
               rf_null, cp_null, rf_cmp.loc["test_MAE"], cp_cmp.loc["test_MAE"], (0.72, 2.28))
    top.axvline(median_mae, color=MUTED, linestyle=":", linewidth=1.0)
    top.annotate(f"학습 중앙값 {median_mae:.3f}", (median_mae, 1.60), ha="right",
                 fontsize=7.0, color=MUTED, xytext=(-4, 0), textcoords="offset points")
    top.set_xlabel("시험 MAE (낮을수록 좋다)", fontsize=7.8, labelpad=2)

    null_panel(bottom, "② 시험 순위상관 — 같은 500개의 치환", "test_spearman",
               rf_null, cp_null, rf_cmp.loc["test_spearman"], cp_cmp.loc["test_spearman"],
               (-0.95, 1.22), pstat_x=-0.92,
               value_sides={"RandomForest": "left", "Chemprop": "right"})
    bottom.axvline(size_rho, color=INK, linestyle="--", linewidth=1.1)
    bottom.annotate(f"중원자수만 세면 {size_rho:.3f}", (size_rho, 1.60), ha="right",
                    fontsize=7.4, color=INK, weight="bold", xytext=(-4, 0),
                    textcoords="offset points")
    bottom.set_xlabel("시험 순위상관 (높을수록 좋다)", fontsize=7.8, labelpad=2)

    for axes, column in ((right, "test_MAE_median"), (lower, "test_spearman_median")):
        for key, frame in (("RandomForest", rf_curve), ("Chemprop", cp_curve)):
            color = MODELS[key][1]
            for arm, style, marker in (("molecules", "-", "o"), ("scaffolds", "--", "s")):
                part = frame[frame.arm.eq(arm)].sort_values("molecules")
                axes.plot(part.molecules, part[column], style, marker=marker,
                          markersize=3.4, color=color, linewidth=1.4, alpha=.95)
        for spine in ("top", "right"):
            axes.spines[spine].set_visible(False)
        for spine in ("bottom", "left"):
            axes.spines[spine].set_color(RULE)
        axes.grid(color=RULE, alpha=0.45, linewidth=0.6)
        axes.set_axisbelow(True)
        axes.tick_params(labelsize=7.4)

    right.axhline(median_mae, color=MUTED, linestyle=":", linewidth=1.0)
    right.annotate(f"학습 중앙값 {median_mae:.3f}", (44, median_mae), ha="left",
                   fontsize=7.0, color=MUTED, xytext=(0, -11), textcoords="offset points")
    right.axhline(size_mae, color=INK, linestyle="--", linewidth=0.9, alpha=.8)
    right.annotate(f"중원자수 1변수 {size_mae:.3f}", (213, size_mae), ha="right",
                   fontsize=7.0, color=INK, xytext=(0, 5), textcoords="offset points",
                   bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    right.set_ylabel("시험 MAE 중앙값", fontsize=7.8, labelpad=2)
    right.set_title("③ 자료를 줄여 가며 — 맞히는 정도", fontsize=8.8, color=INK, loc="left", pad=5)
    right.tick_params(axis="x", labelbottom=False)

    lower.axhline(size_rho, color=INK, linestyle="--", linewidth=1.1)
    lower.annotate(f"중원자수만 세면 {size_rho:.3f}", (44, size_rho), ha="left",
                   fontsize=7.4, color=INK, weight="bold", xytext=(0, 5),
                   textcoords="offset points",
                   bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    lower.set_xlabel("실제 학습 분자 수", fontsize=7.8, labelpad=2)
    lower.set_ylabel("시험 순위상관 중앙값", fontsize=7.8, labelpad=2)
    lower.set_title("④ 같은 실행에서 — 줄 세우는 정도", fontsize=8.8, color=INK, loc="left", pad=5)

    handles = [Line2D([], [], color=color, linewidth=1.8, label=label)
               for label, color in MODELS.values()]
    handles += [Line2D([], [], color=MUTED, linestyle="-", marker="o", markersize=3.4,
                       label="분자를 고르게 뽑았을 때"),
                Line2D([], [], color=MUTED, linestyle="--", marker="s", markersize=3.4,
                       label="골격 그룹째로 뽑았을 때")]
    fig.legend(handles=handles, loc="center", ncol=4, frameon=False, bbox_to_anchor=(.53, .852),
               fontsize=7.6, handlelength=2.0, handletextpad=.5, columnspacing=1.5)

    fig.suptitle("두 번째 모델에 같은 검정을 그대로 반복한다", fontsize=12.2, color=INK,
                 x=.028, y=.963, ha="left")
    fig.text(.028, .905,
             "같은 seed로 뽑은 치환 500개를 두 모델에 돌렸다. ①에서는 두 모델이 같고, "
             "②에서 갈린다.", fontsize=7.8, color=MUTED)

    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"chemprop_replication.{suffix}", dpi=300)
    print(f"저장: {HERE / 'chemprop_replication.png'}")


if __name__ == "__main__":
    main()
