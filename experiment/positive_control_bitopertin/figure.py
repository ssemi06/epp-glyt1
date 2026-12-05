"""전수 점수 분포에서의 비토퍼틴 위치와, 최종 후보와의 학습 자료 지지도 차이를 그린다."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from full_library.funnel_figure import BLUE, INK, MUTED, RULE, TEAL, korean_font

AMBER = "#B9632B"


def main():
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    edges = np.load(HERE / "histogram_edges.npy")
    centres = (edges[:-1] + edges[1:]) / 2
    rf_hist = np.load(HERE / "rf_histogram.npy")
    rf = summary["models"]["RandomForest"]
    cp = summary["models"]["Chemprop"]
    support = summary["training_support"]

    finalists = pd.read_csv(EXP / "selection_audit/finalist_decisions.csv", encoding="utf-8-sig")
    finalists = finalists[finalists.scenario.eq("fixed")].sort_values("panel_rank")
    neighbours = pd.read_csv(HERE / "training_neighbours.csv")

    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 10, "pdf.fonttype": 42})
    fig, (dist, supp) = plt.subplots(1, 2, figsize=(11.4, 5.7),
                                     gridspec_kw={"width_ratios": [1.35, 1]})
    fig.subplots_adjust(left=.075, right=.975, top=.74, bottom=.205, wspace=.26)
    fig.text(.038, .925, "학습에 쓰지 않은 비토퍼틴을 전수 점수에서 되찾을 수 있는가",
             fontsize=15.5, weight="bold")
    fig.text(.038, .855,
             f"비토퍼틴은 학습·검증·시험 라벨에 없고 그 골격도 자료 305개에 없다. "
             f"저장된 전수 점수에서 읽은 순위다.", fontsize=10.2, color=MUTED)

    # 왼쪽 — 전체 분포에서의 위치
    dist.fill_between(centres, rf_hist, step="mid", color=BLUE, alpha=.22, linewidth=0)
    dist.plot(centres, rf_hist, drawstyle="steps-mid", color=BLUE, linewidth=1.2)
    dist.set_yscale("log")
    dist.set_xlim(3.0, 10.0)
    dist.set_ylim(0.7, rf_hist.max() * 2.4)
    dist.axvline(6.5, ls=(0, (2, 3)), lw=1.1, color=MUTED, zorder=2)
    dist.axvline(rf["predicted_pIC50"], lw=1.9, color=AMBER, zorder=4)
    dist.set_xlabel(r"랜덤 포레스트 예측 pIC$_{50}$", labelpad=7)
    dist.set_ylabel("분자 수 · 로그 눈금")
    dist.text(6.5, rf_hist.max() * 1.25, " 활성 기준 6.5", fontsize=9.3, color=MUTED, ha="left")
    dist.annotate(f"비토퍼틴 {rf['predicted_pIC50']:.2f}\n"
                  f"{rf['rank']:,}위 / {rf['scored_molecules']:,}\n"
                  f"상위 {rf['top_percent']:.3f}%",
                  xy=(rf["predicted_pIC50"], rf_hist.max() * .022),
                  xytext=(8.55, rf_hist.max() * .085), fontsize=10, color=AMBER, weight="bold",
                  ha="center", va="center",
                  arrowprops=dict(arrowstyle="-", color=AMBER, lw=1.1,
                                  connectionstyle="angle3,angleA=0,angleB=90"))
    for spine in ("top", "right"):
        dist.spines[spine].set_visible(False)
    dist.spines["left"].set_color(RULE)
    dist.spines["bottom"].set_color(RULE)
    dist.tick_params(colors=MUTED, labelsize=9.2)

    # 오른쪽 — 학습 자료가 받쳐 주는 정도
    supp.scatter(neighbours.tanimoto, neighbours.pIC50, s=46, facecolor="white",
                 edgecolor=TEAL, linewidth=1.3, zorder=3, label="가장 가까운 학습 분자 10개")
    supp.scatter([support["nearest_train_similarity"]], [rf["predicted_pIC50"]], s=130, marker="*",
                 color=AMBER, zorder=5, label="비토퍼틴 (예측값)")
    supp.scatter(finalists.nearest_train_similarity, finalists.predicted_pIC50, s=52, marker="D",
                 color=BLUE, zorder=4, label="최종 후보 3개 (예측값)")
    supp.axhline(6.5, ls=(0, (2, 3)), lw=1.1, color=MUTED, zorder=1)
    low, high = finalists.nearest_train_similarity.min(), finalists.nearest_train_similarity.max()
    supp.axvspan(low - .012, high + .012, color=BLUE, alpha=.07, zorder=0)
    supp.set_xlim(.26, .58)
    supp.set_ylim(6.05, 8.8)
    supp.set_xlabel("학습 구조와의 최근접 Tanimoto 유사도", labelpad=7)
    supp.set_ylabel(r"pIC$_{50}$")
    supp.annotate("", xy=(support["nearest_train_similarity"], 6.34), xytext=(high, 6.34),
                  arrowprops=dict(arrowstyle="<->", color=MUTED, lw=1.0))
    supp.text((support["nearest_train_similarity"] + high) / 2, 6.16,
              "후보는 비토퍼틴보다 학습 자료에서 멀다", fontsize=9.2, color=MUTED, ha="center")
    supp.legend(loc="upper left", frameon=False, fontsize=9.2, handletextpad=.5,
                borderpad=.2, labelspacing=.42)
    for spine in ("top", "right"):
        supp.spines[spine].set_visible(False)
    supp.spines["left"].set_color(RULE)
    supp.spines["bottom"].set_color(RULE)
    supp.tick_params(colors=MUTED, labelsize=9.2)

    fig.text(.038, .035,
             f"Chemprop은 같은 분자를 {cp['rank']:,}위(상위 {cp['top_percent']:.2f}%)에 두었다. "
             f"양성 대조군이 하나뿐이므로 회수율을 추정할 수는 없다.",
             fontsize=9.3, color=MUTED)
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"recovery.{suffix}", dpi=200)
    print(f"저장: {HERE / 'recovery.png'}")


if __name__ == "__main__":
    main()
