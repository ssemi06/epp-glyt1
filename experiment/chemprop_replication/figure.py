"""같은 두 검정을 두 모델에 돌린 결과를 짝지어 그린다."""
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


def strip(axes, y, values, color, width=0.30):
    """귀무 500개를 바이올린 하나로 눕힌다."""
    body = axes.violinplot([values], positions=[y], vert=False, widths=width * 2,
                           showextrema=False, showmedians=False)
    for part in body["bodies"]:
        part.set_facecolor(color)
        part.set_alpha(0.22)
        part.set_edgecolor(color)
        part.set_linewidth(0.9)
    axes.plot([np.median(values)], [y], marker="|", markersize=13, color=color, alpha=0.75)


def null_panel(axes, title, metric, rf_null, cp_null, rf_cmp, cp_cmp, limits):
    rows = {"RandomForest": (1.0, rf_null[metric].to_numpy(float), rf_cmp),
            "Chemprop": (0.0, cp_null[metric].to_numpy(float), cp_cmp)}
    for key, (y, values, cmp) in rows.items():
        label, color = MODELS[key]
        strip(axes, y, values, color)
        axes.plot([cmp["observed"]], [y], marker="D", markersize=8.5, color=color,
                  markeredgecolor="white", markeredgewidth=1.3, zorder=5)
        axes.annotate(f"{cmp['observed']:.3f}", (cmp["observed"], y + 0.31),
                      ha="center", fontsize=10.2, color=color, weight="bold")
        axes.annotate(f"{int(cmp['replicates_at_least_as_extreme'])}/500 · "
                      f"p = {cmp['p_value']:.3f}", (cmp["observed"], y - 0.40),
                      ha="center", fontsize=9.2, color=MUTED)
    axes.set_xlim(*limits)
    axes.set_yticks([0.0, 1.0])
    axes.set_yticklabels([MODELS["Chemprop"][0], MODELS["RandomForest"][0]], fontsize=10)
    axes.set_ylim(-0.80, 1.86)
    axes.set_title(title, fontsize=11.4, color=INK, loc="left", pad=8)
    for spine in ("top", "right", "left"):
        axes.spines[spine].set_visible(False)
    axes.spines["bottom"].set_color(RULE)
    axes.tick_params(axis="y", length=0)
    axes.grid(axis="x", color=RULE, alpha=0.45, linewidth=0.7)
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
    gap = facts["pairing_max_abs_difference"]

    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 10, "pdf.fonttype": 42})
    fig = plt.figure(figsize=(13.4, 8.6))
    grid = fig.add_gridspec(2, 2, width_ratios=[1.04, 1.0])
    top = fig.add_subplot(grid[0, 0])
    bottom = fig.add_subplot(grid[1, 0])
    right = fig.add_subplot(grid[0, 1])
    lower = fig.add_subplot(grid[1, 1], sharex=right)
    fig.subplots_adjust(left=.112, right=.975, top=.745, bottom=.288, wspace=.28, hspace=.54)

    null_panel(top, "① 시험 MAE — 섞은 라벨 500개 대 우리 모델", "test_MAE",
               rf_null, cp_null, rf_cmp.loc["test_MAE"], cp_cmp.loc["test_MAE"], (0.76, 2.24))
    top.axvline(median_mae, color=MUTED, linestyle=":", linewidth=1.2)
    top.annotate(f"학습 중앙값만 쓰면 {median_mae:.3f}", (median_mae, 1.68), ha="right",
                 fontsize=9.2, color=MUTED, xytext=(-5, 0), textcoords="offset points")
    top.set_xlabel("시험 MAE (낮을수록 좋다)", fontsize=10)

    null_panel(bottom, "② 시험 순위상관 — 같은 500개의 치환", "test_spearman",
               rf_null, cp_null, rf_cmp.loc["test_spearman"], cp_cmp.loc["test_spearman"],
               (-0.92, 1.16))
    bottom.axvline(size_rho, color=INK, linestyle="--", linewidth=1.3)
    bottom.annotate(f"중원자수만 세면 {size_rho:.3f}", (size_rho, 1.68), ha="right",
                    fontsize=9.6, color=INK, weight="bold", xytext=(-6, 0),
                    textcoords="offset points")
    bottom.set_xlabel("시험 순위상관 (높을수록 좋다)", fontsize=10)

    for axes, column in ((right, "test_MAE_median"), (lower, "test_spearman_median")):
        for key, frame in (("RandomForest", rf_curve), ("Chemprop", cp_curve)):
            color = MODELS[key][1]
            for arm, style, marker in (("molecules", "-", "o"), ("scaffolds", "--", "s")):
                part = frame[frame.arm.eq(arm)].sort_values("molecules")
                axes.plot(part.molecules, part[column], style, marker=marker,
                          markersize=5.2, color=color, linewidth=1.9, alpha=.95)
        for spine in ("top", "right"):
            axes.spines[spine].set_visible(False)
        for spine in ("bottom", "left"):
            axes.spines[spine].set_color(RULE)
        axes.grid(color=RULE, alpha=0.45, linewidth=0.7)
        axes.set_axisbelow(True)

    right.axhline(median_mae, color=MUTED, linestyle=":", linewidth=1.2)
    right.annotate(f"학습 중앙값만 쓴 기준선 {median_mae:.3f}", (213, median_mae), ha="right",
                   fontsize=9.2, color=MUTED, xytext=(0, -15), textcoords="offset points")
    right.axhline(size_mae, color=INK, linestyle="--", linewidth=1.1, alpha=.8)
    right.annotate(f"중원자수 1변수 기준선 {size_mae:.3f}", (44, size_mae), ha="left",
                   fontsize=9.2, color=INK, xytext=(0, -14), textcoords="offset points")
    right.set_ylabel("시험 MAE 중앙값", fontsize=10)
    right.set_title("③ 자료를 줄여 가며 — 맞히는 정도", fontsize=11.4, color=INK,
                    loc="left", pad=8)
    right.tick_params(axis="x", labelbottom=False)

    lower.axhline(size_rho, color=INK, linestyle="--", linewidth=1.3)
    lower.annotate(f"중원자수만 세면 {size_rho:.3f}", (44, size_rho), ha="left",
                   fontsize=9.6, color=INK, weight="bold", xytext=(0, 7),
                   textcoords="offset points",
                   bbox=dict(facecolor="white", edgecolor="none", pad=1.6))
    lower.set_xlabel("실제 학습 분자 수", fontsize=10)
    lower.set_ylabel("시험 순위상관 중앙값", fontsize=10)
    lower.set_title("④ 같은 실행에서 — 줄 세우는 정도", fontsize=11.4, color=INK,
                    loc="left", pad=8)

    handles = [Line2D([], [], color=color, linewidth=2.2, label=label)
               for label, color in MODELS.values()]
    handles += [Line2D([], [], color=MUTED, linestyle="-", marker="o", markersize=5,
                       label="분자를 고르게 뽑았을 때"),
                Line2D([], [], color=MUTED, linestyle="--", marker="s", markersize=5,
                       label="골격 그룹째로 뽑았을 때")]
    fig.legend(handles=handles, loc="center", ncol=4, frameon=False, bbox_to_anchor=(.5, .800),
               fontsize=10.2, handlelength=2.4, handletextpad=.7, columnspacing=2.4)

    fig.suptitle("두 번째 모델에 같은 검정을 그대로 반복한다", fontsize=14.5, color=INK,
                 x=.020, y=.968, ha="left")
    for y, line in ((.918, "y-무작위화 500회와 학습곡선 250회를 Chemprop D-MPNN에 다시 돌렸다. "
                           "치환은 씨앗까지 같아서 Random Forest가 쓴 것과"),
                    (.886, f"같은 500개다 — 앞선 5개로 RF를 다시 적합해 최대 차이 {gap:.2g}로 "
                           "확인했다. 두 귀무분포는 치환 하나하나로 짝지어 읽는다."),
                    (.854, "①·②에서 마름모가 우리 모델, 구름이 치환 500개이고 마름모 아래는 따라온 "
                           "치환 수와 p값이다. ①은 두 모델이 같고, ②에서 갈린다.")):
        fig.text(.020, y, line, fontsize=10.4, color=INK)

    for y, line in ((.213, "②의 Chemprop 귀무분포는 0이 아니라 +0.318에 앉아 있다. 조기 종료 탓이 "
                           "아니다 — 3에폭 안에 멈춘 263개가 오히려 더"),
                    (.184, "높다(0.430 대 0.148). 시험 46개에서는 중원자수 하나가 pIC$_{50}$와 "
                           "0.776으로 맞물려 있고, 원자 메시지를 합산하는"),
                    (.155, "신경망은 거의 학습하지 않아도 그 순위를 물려받는다.")):
        fig.text(.020, y, line, fontsize=9.8, color=INK)
    for y, line in ((.113, "그래서 Chemprop의 0.730은 원자를 세기만 한 0.776보다 낮다. ④가 같은 "
                           "말을 다른 쪽에서 한다 — Chemprop의 순위상관은"),
                    (.084, "43개에서 0.746, 213개에서 0.730으로 자료를 늘려도 평평하고 기준선을 "
                           "넘지 못한다. Random Forest는 86개에서 이미 0.806으로"),
                    (.055, "넘어선다. 이 맞물림은 시험 46개의 성질이다 — 학습 213개에서는 0.435, "
                           "검증에서는 -0.002다.")):
        fig.text(.020, y, line, fontsize=9.8, color=INK)
    fig.text(.020, .018,
             "크기 기준선은 결과를 본 뒤 세운 사후 분석이다(posthoc_baselines.json). 동결된 판정은 "
             "그대로다 — 두 모델 모두 시험 MAE에서 p = 0.002다.", fontsize=9.3, color=MUTED)

    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"chemprop_replication.{suffix}", dpi=200)
    print(f"저장: {HERE / 'chemprop_replication.png'}")


if __name__ == "__main__":
    main()
