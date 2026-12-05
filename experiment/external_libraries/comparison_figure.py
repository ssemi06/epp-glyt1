"""One-sheet figure for the six-cohort GlyT1 structural coverage comparison."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import ticker
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
LABELS = {"chembl": "ChEMBL 37", "reinvent": "REINVENT", "drugbank": "DrugBank 승인약물",
          "coconut": "COCONUT", "enamine": "Enamine E10M", "zinc": "ZINC20 재고 목록"}
INK, PALE, TEAL, ORANGE = "#172c3b", "#9bb4c6", "#007c72", "#c44c2b"


def draw(comparison, rare):
    plt.rcParams.update({"font.family": ["Malgun Gothic", "DejaVu Sans"], "axes.unicode_minus": False,
                         "font.size": 10, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                         "axes.titlecolor": INK, "figure.facecolor": "white", "savefig.facecolor": "white"})
    fig, grid = plt.subplots(2, 2, figsize=(12.9, 8.6))
    fig.subplots_adjust(left=.132, right=.96, bottom=.137, top=.80, wspace=.65, hspace=.59)
    fig.text(.04, .945, "GlyT1 가상 스크리닝에서 탐색한 분자 골격", size=22, weight="bold", color=INK)
    fig.text(.04, .897, "ChEMBL 전수 · 단일 시드 생성물 · 외부 라이브러리 4종", size=13, color=INK)
    fig.legend(handles=[Line2D([], [], color=PALE, marker="o", ls="", label="구조 중복·기측정 제외 후"),
                         Line2D([], [], color=TEAL, marker="D", ls="", label="선발 기준 통과 후")],
               loc="upper right", bbox_to_anchor=(.965,.932), frameon=False, ncol=1, fontsize=10)
    eligible, selected = [comparison[comparison.stage.eq(s)].set_index("cohort").loc[list(LABELS)] for s in ("eligible", "qualified")]
    y = np.arange(len(LABELS))
    for ax in grid.flat:
        ax.set_yticks(y, list(LABELS.values()))
        ax.set_ylim(len(y)-.55, -.55)
        ax.tick_params(axis="both", length=0, pad=6)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#ced9de")
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#e1e8ec", linewidth=.8)

    def title(ax, text):
        ax.set_title(text, loc="left", weight="bold", fontsize=12, pad=12)

    ax = grid[0, 0]
    title(ax, "A   서로 다른 골격 수")
    ax.set_xscale("log")
    ax.set_xlim(.8, 1_400_000)
    for i, (a, b) in enumerate(zip(eligible.scaffolds, selected.scaffolds)):
        if b:
            ax.plot([b, a], [i, i], color="#d5e2e7", linewidth=2)
            ax.scatter(b, i, color=TEAL, marker="D", s=37, zorder=3)
        else:
            ax.text(1.1, i, "통과 0", color=TEAL, va="center", fontsize=8)
        ax.scatter(a, i, color=PALE, s=41, zorder=3)
    ax.set_xticks([1, 10, 100, 1000, 10000, 100000, 1000000], ["1", "10", "100", "1천", "1만", "10만", "100만"])
    ax.set_xlabel("골격 수 (로그 눈금)")

    ax = grid[0, 1]
    title(ax, "B   ChEMBL 37에 없는 골격의 비율")
    for i, (a, b) in enumerate(zip(eligible.novel_scaffold_fraction, selected.novel_scaffold_fraction)):
        ax.scatter(a*100, i-.11, s=41, color=PALE)
        if np.isfinite(b):
            ax.scatter(b*100, i+.11, s=37, marker="D", color=TEAL)
    ax.set_xlim(-3, 104)
    ax.xaxis.set_major_formatter(ticker.PercentFormatter(xmax=100, decimals=0))
    ax.set_xlabel("각 라이브러리·단계의 고유 골격 기준")

    ax = grid[1, 0]
    m = int(rare.sample_parents.max())
    title(ax, f"C   모구조 {m:,}개당 기대 골격 수")
    small = rare[rare.sample_parents.eq(m)].set_index("cohort").loc[list(LABELS)]
    ax.hlines(y, 0, small.expected_scaffolds, color="#c6dedb", lw=3)
    ax.scatter(small.expected_scaffolds, y, color=INK, s=40, zorder=3)
    for i, v in enumerate(small.expected_scaffolds):
        ax.annotate(f"{v:,.1f}", (v, i), xytext=(6, 0), textcoords="offset points", va="center", color=INK, size=9)
    ax.set_xlim(0, m * 1.18)
    ax.set_xlabel("선발 전 모구조를 같은 수로 비복원 추출")

    ax = grid[1, 1]
    title(ax, "D   선발 전 GlyT1 예측 활성 분포")
    ax.axvline(6.5, color=ORANGE, ls="--", lw=1)
    ax.hlines(y, eligible.rf_p05, eligible.rf_p95, lw=1.8, color=PALE)
    ax.hlines(y, eligible.rf_p25, eligible.rf_p75, lw=7, color=PALE)
    ax.scatter(eligible.rf_p50, y, color=INK, s=27, zorder=3)
    ax.set_xlabel("RF 예측 pIC₅₀   ·   점선은 선발 기준 6.5")
    fig.text(.04, .055, "골격은 원자·결합 유형을 구분한 Murcko 골격이며 비고리 구조는 한 그룹으로 셌다. "
             "D의 점은 중앙값, 굵은 선은 25–75%, 가는 선은 5–95% 분위수다.", color=INK, size=9)
    fig.text(.04, .026, "COCONUT·Enamine·ZINC20은 각각 원자료 10,000건의 고정 표본이다. "
             "각 수치는 실제로 선별한 표본을 기준으로 한다.", color=INK, size=9)
    fig.savefig(HERE / "library_comparison.png", dpi=160)
    plt.close(fig)
