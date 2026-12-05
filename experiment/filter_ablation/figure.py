"""Compare full-library pool sizes and measured positive recovery at fixed C-1 budgets."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
ORDER = ["frozen", "no_activity", "no_reference", "no_train_support", "no_properties", "no_scaffold",
         "no_similarity", "no_esol"]


def main():
    korean = any(font.name == "Malgun Gothic" for font in font_manager.fontManager.ttflist)
    def tr(ko, en):
        return ko if korean else en
    if korean:
        plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
    plt.rcParams.update({"font.size": 10, "axes.unicode_minus": False})
    labels = [tr("기존 규칙", "Original rules"), tr("활성 점수 기준 해제", "Without activity cutoff"),
              tr("비토퍼틴 유사성 제한 해제", "Without reference gate"), tr("학습 구조 유사도 하한 해제", "Without train-similarity floor"),
              tr("물성 4종 해제", "Without property limits"), tr("골격당 1개 제한 해제", "Without scaffold cap"),
              tr("두 유사도 기준 모두 해제", "Without both similarity gates"),
              tr("예측 용해도만 해제*", "Without ESOL cutoff*")]
    lib = pd.read_csv(OUT / "library/summary.csv").set_index("scenario")
    esol = json.loads((OUT / "esol_summary.json").read_text())
    lib.loc["no_esol", ["qualified_parents", "retained_original_top3"]] = [esol["after"], esol["original_top3_retained"]]
    lib = lib.loc[ORDER]
    ops = pd.concat([pd.read_csv(OUT / "recovery/operations.csv"), pd.read_csv(OUT / "recovery/esol_sensitivity.csv")])
    ops = ops.set_index(["variant", "panel", "budget"])
    budgets = ["top3", "top_1pct", "top_5pct"]
    panels = ["random", "matched"]
    matrix = np.array([[ops.at[(v, p, k), "active_hits"] for p in panels for k in budgets] for v in ORDER])
    n = len(labels)
    fig = plt.figure(figsize=(12.8, 5.6))
    grid = fig.add_gridspec(1, 3, width_ratios=[3.7, 1.0, 3.4], left=.19, right=.98, top=.75, bottom=.21, wspace=.12)
    pool, overlap, recall = [fig.add_subplot(grid[i]) for i in range(3)]
    for ax in (pool, overlap, recall):
        ax.set_ylim(n-.5, -.5)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
    y = np.arange(n)
    for i, count in enumerate(lib.qualified_parents):
        color = "#17776e" if i in (0, n-1) else "#527187"
        pool.hlines(i, 1e4, count, color="#c1d1d2", lw=2)
        pool.scatter(count, i, color=color, s=38, zorder=2)
        pool.annotate(f"{count:,.0f}", (count, i), xytext=(7, 0), textcoords="offset points", va="center", fontsize=9)
    pool.set_xscale("log")
    pool.set_xlim(1e4, 3.8e6)
    pool.set_xticks([1e4, 1e5, 1e6], [tr("1만", "10k"), tr("10만", "100k"), tr("100만", "1M")])
    pool.minorticks_off()
    pool.set_yticks(y, labels)
    pool.tick_params(axis="y", pad=9)
    pool.grid(axis="x", color="#dde4e6", alpha=.8)
    pool.set_title(tr("분자 조건을 통과한 모구조", "Parents passing molecular gates"), loc="left", fontweight="bold", pad=30)
    pool.set_xlabel(tr("모구조 수 (로그 눈금)", "Parent count (log scale)"))
    overlap.set_xlim(0, 1)
    overlap.set(xticks=[], yticks=[])
    overlap.set_title(tr("기존 후보 유지", "Leads retained"), fontweight="bold", pad=30, fontsize=11)
    for i, number in enumerate(lib.retained_original_top3):
        overlap.text(.5, i, f"{int(number)} / 3", ha="center", va="center", fontsize=10)
    cmap = LinearSegmentedColormap.from_list("hits", ["#f3f6f5", "#abd4c8", "#18785f"])
    recall.imshow(matrix, aspect="auto", cmap=cmap, vmin=0, vmax=max(15, matrix.max()))
    for i in range(n):
        for j, value in enumerate(matrix[i]):
            recall.text(j, i, str(value), ha="center", va="center", color="white" if value >= 10 else "#163731",
                        fontweight="bold", fontsize=11)
    recall.axvline(2.5, color="white", lw=3)
    recall.set_yticks([])
    recall.set_xticks(range(6), [tr("3개", "3"), "1%", "5%"] * 2)
    recall.tick_params(top=True, labeltop=True, bottom=False, labelbottom=False, pad=3)
    for j, panel in enumerate([tr("무작위 배경", "Random background"), tr("물성 매칭 배경", "Matched background")]):
        recall.text(.25+.5*j, 1.09, panel, transform=recall.transAxes, ha="center", fontsize=10, fontweight="bold")
    fig.text(.02, .94, tr("선발 규칙을 풀면 후보 수와 활성 회수가 어떻게 달라지는가?", "How do the screening gates change candidate counts and active recovery?"),
             fontsize=17, fontweight="bold")
    fig.text(.02, .87, tr("ChEMBL 37 외부 모구조 2,595,427개", "2,595,427 external ChEMBL 37 parents"), fontsize=12)
    fig.text(.66, .87, tr("각 예산에서 회수한 실측 활성 수 / 70", "Known actives recovered per budget / 70"), fontsize=12)
    fig.text(.02, .075, tr("상위 3개·1%·5%는 각 패널 전체를 기준으로 계산했다. 남는 자리는 탈락 분자로 채우지 않았다.",
                            "Budgets are defined against the entire panel. Unfilled slots stay empty."), fontsize=9)
    fig.text(.02, .028, tr("* 예측 용해도 단독 비교는 물성 탈락 원인을 확인한 뒤 수행한 탐색 분석이다.",
                            "* ESOL was examined separately after inspecting property failures."), fontsize=9)
    fig.savefig(OUT / "filter_ablation.png", dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
