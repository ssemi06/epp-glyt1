"""Compare the B-5 accessibility scores and screening sensitivity for archived GlyT1 candidates."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
INK = "#20364a"
TEAL = "#00796f"
PALE = "#abd0cd"
SLATE = "#627b8b"
AMBER = "#9c551c"
GRID = "#dce5e8"

COHORTS = {"chembl": "ChEMBL 37", "reinvent": "REINVENT", "drugbank": "DrugBank",
           "coconut": "COCONUT", "enamine": "Enamine", "zinc": "ZINC20"}
SCENARIOS = ["ra_050", "ra_090", "ra_050_sc_q75"]


def style_axis(ax):
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(axis="both", length=0, pad=6)
    ax.grid(axis="x", color=GRID, linewidth=.8)
    ax.set_axisbelow(True)


def main():
    plt.rcParams.update({
        "font.family": ["Malgun Gothic", "DejaVu Sans"], "font.size": 10, "axes.unicode_minus": False,
        "text.color": INK, "axes.labelcolor": INK, "axes.titlecolor": INK, "xtick.color": INK, "ytick.color": INK,
    })
    scores = pd.read_csv(HERE / "qualified_scores.csv.gz")
    gates = pd.read_csv(HERE / "gate_summary.csv").set_index(["cohort", "scenario"])
    if not gates.index.is_unique:
        raise ValueError("Repeated gate result for one cohort and scenario")
    leads = scores[scores.cohort.eq("chembl") & scores.representative].sort_values("qualified_rank")
    reference = scores[scores.cohort.eq("reference")]
    if len(leads) != 3 or len(reference) != 1:
        raise ValueError("Expected the three original ChEMBL representatives and one reference")
    focus = pd.concat([leads, reference], ignore_index=True)
    quant = scores[scores.cohort.isin(COHORTS)].groupby("cohort").rascore.quantile([.05, .25, .5, .75, .95])
    quant = quant.unstack().loc[list(COHORTS)]
    groups = scores.groupby("cohort").size()
    sc_limit = scores.loc[scores.cohort.eq("chembl"), "scscore"].quantile(.75)
    retention = np.empty((len(COHORTS), len(SCENARIOS)))
    for i, cohort in enumerate(COHORTS):
        for j, scenario in enumerate(SCENARIOS):
            rule = gates.loc[cohort, scenario]
            if not (0 <= rule.retained <= rule.original_count == groups[cohort]):
                raise ValueError(f"Retained count is inconsistent for {cohort}, {scenario}")
            retention[i, j] = 100 * rule.retained / rule.original_count

    fig = plt.figure(figsize=(13.0, 8.65), facecolor="white")
    fig.text(.04, .946, "GlyT1 후보의 합성 접근성", fontsize=23, weight="bold")
    fig.text(.04, .899, "세 후보와 비토퍼틴의 구조 점수 및 라이브러리별 선발 조건의 영향", fontsize=13)
    fig.text(.04, .837, "A   원래 세 후보와 참조물질", fontsize=13, weight="bold")
    top = fig.add_gridspec(1, 3, left=.17, right=.95, bottom=.590, top=.771, wspace=.23)
    y = np.arange(len(focus))
    score_axes = [
        ("rascore", "RAscore", "높을수록 경로 탐색 성공을 예측", 0, 1, [0, .25, .5, .75, 1], 6),
        ("scscore", "SCScore", "낮을수록 예측 복잡도가 낮음", 1, 5, [1, 2, 3, 4, 5], 3),
        ("sa_score", "SAscore", "낮을수록 합성이 쉬울 것으로 예측", 1, 10, [1, 4, 7, 10], 3),
    ]
    for col, (score, name, direction, lower, upper, ticks, precision) in enumerate(score_axes):
        ax = fig.add_subplot(top[0, col])
        style_axis(ax)
        ax.set_ylim(3.45, -.5)
        pad = (upper-lower) * .033
        ax.set_xlim(lower-pad, upper+pad)
        ax.set_xticks(ticks, [f"{tick:g}" for tick in ticks])
        ax.set_yticks(y, [*leads.molecule_id, "비토퍼틴"] if col == 0 else [""] * 4)
        ax.set_title(name, loc="left", weight="bold", pad=7, fontsize=12)
        ax.set_xlabel(direction, fontsize=10)
        if score == "rascore":
            ax.axvline(.50, color=AMBER, ls="--", lw=1)
        for row, value in enumerate(focus[score]):
            is_ref = row == len(focus)-1
            colour = SLATE if is_ref else TEAL
            ax.scatter(value, row, s=47, color=colour, marker="D" if is_ref else "o", zorder=4)
            left = value > (lower+upper)/2
            ax.annotate(f"{value:.{precision}f}", (value, row), xytext=(-7 if left else 7, 0),
                        textcoords="offset points", va="center", ha="right" if left else "left", color=colour, fontsize=9)
    bottom = fig.add_gridspec(1, 2, left=.17, right=.95, bottom=.17, top=.46, wspace=.48)
    ax = fig.add_subplot(bottom[0, 0])
    style_axis(ax)
    ax.set_title("B   라이브러리별 RAscore 분포", loc="left", weight="bold", pad=20, fontsize=12)
    ax.axvline(.50, color=AMBER, ls="--", lw=1)
    for i, (_, row) in enumerate(quant.iterrows()):
        ax.plot([row[.05], row[.95]], [i, i], color=SLATE, lw=1.3, zorder=2)
        ax.plot([row[.25], row[.75]], [i, i], color=PALE, lw=6, solid_capstyle="round", zorder=2)
        ax.scatter(row[.50], i, color=TEAL, s=37, zorder=3)
    labels = [f"{label}  ({groups[key]:,})" for key, label in COHORTS.items()]
    ax.set_yticks(np.arange(len(labels)), labels)
    ax.set_ylim(len(labels)-.5, -.5)
    ax.set_xlim(-.035, 1.035)
    ax.set_xticks([0, .25, .50, .75, 1], ["0", "0.25", "0.50", "0.75", "1"])
    ax.set_xlabel("점은 중앙값, 굵은 선은 25–75%, 가는 선은 5–95%")
    ax = fig.add_subplot(bottom[0, 1])
    ax.set_title("C   추가 기준을 통과한 모구조 비율", loc="left", weight="bold", pad=20, fontsize=12)
    cmap = LinearSegmentedColormap.from_list("retained_percent", ["#f3f6f7", "#a4d0c8", "#006c63"])
    ax.imshow(retention, vmin=0, vmax=100, cmap=cmap, aspect="auto")
    ax.set_yticks(np.arange(len(COHORTS)), list(COHORTS.values()))
    ax.set_xticks(range(len(SCENARIOS)), ["RA ≥ 0.50", "RA ≥ 0.90", "복합 기준"])
    for i, j in np.ndindex(retention.shape):
        v = retention[i, j]
        ax.text(j, i, f"{v:.1f}%", color="white" if v >= 78 else INK, ha="center", va="center", weight="bold")
    ax.set_xticks(np.arange(-.5, len(SCENARIOS), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(COHORTS), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=2)
    ax.tick_params(axis="both", which="both", length=0, pad=6)
    ax.spines[:].set_visible(False)
    fig.text(.04, .089, f"점선은 RAscore 0.50이다. 복합 기준은 RAscore ≥ 0.50과 ChEMBL 통과군의 SCScore 제75백분위({sc_limit:.3f}) 이하를 함께 적용했다.", fontsize=10)
    fig.text(.04, .048, "각 비율의 분모는 해당 라이브러리에서 원래 GlyT1 기준을 통과한 모구조 수다. 경계와 동점인 점수를 포함했으며 표시는 반올림했다.", fontsize=10)
    fig.savefig(HERE / "accessibility.png", dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()

