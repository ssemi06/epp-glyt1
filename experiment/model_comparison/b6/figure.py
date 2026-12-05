"""Plot the held-out errors, patent classifications and original lead ranks for B-6."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INK, TEAL, AMBER, PALE = "#20364a", "#007c71", "#ac5227", "#9bb3c4"


def main():
    plt.rcParams.update({"font.family": ["Malgun Gothic", "DejaVu Sans"], "axes.unicode_minus": False,
                         "font.size": 10, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK, "axes.titlecolor": INK})
    metrics = pd.read_csv(HERE / "metrics.csv")
    patents = pd.read_csv(HERE / "patent_metrics.csv").query("scope == 'pooled'").set_index("model")
    leads = pd.read_csv(HERE / "lead_ranks.csv").sort_values("RF_rank")
    exact = pd.read_csv(HERE / "patent_exact_metrics.csv").set_index("model").loc[
        ["TrainMedian", "RandomForest", "Chemprop", "LightGBM"]]
    models = ["TrainMedian", "RandomForest", "Chemprop", "ChemBERTa-2", "AttentiveFP", "LightGBM"]
    fig, grid = plt.subplots(2, 2, figsize=(12.2, 8.4))
    fig.subplots_adjust(left=.16, right=.957, top=.825, bottom=.14, hspace=.71, wspace=.57)
    fig.text(.046, .937, "물리화학 기술자로 예측한 사람 GlyT1 활성", fontsize=22, weight="bold")
    fig.text(.047, .892, "같은 골격 분할로 학습한 LightGBM과 기존 모델의 예측 비교", fontsize=12)
    for ax in grid.flat:
        ax.spines[["right", "top", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#ced7dd")
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#dce5e8", lw=.8)
        ax.tick_params(axis="both", length=0, pad=6)

    ax = grid[0, 0]
    ax.set_title("A   골격 분할의 평균 절대 오차", loc="left", weight="bold", pad=13)
    y = np.arange(len(models))
    for stage, shift, color, marker, label in [("validation", -.12, PALE, "o", "검증"), ("test", .12, TEAL, "D", "시험")]:
        subset = metrics[metrics.split.eq(stage)].set_index("model").loc[models]
        ax.scatter(subset.MAE, y+shift, s=40, color=color, marker=marker, label=label)
    ax.set_yticks(y, ["학습 중앙값", "RF", *models[2:]])
    ax.set_ylim(y[-1]+.5, -.55)
    ax.set_xlim(0, max(metrics.MAE.max()+.12, 1.8))
    ax.set_xlabel("MAE (pIC₅₀)  ·  작을수록 오차가 작음")
    ax.legend(frameon=False, ncol=2, loc="lower right", bbox_to_anchor=(1.02, 1.03),
              fontsize=9, borderaxespad=0, columnspacing=.7, handletextpad=.3)

    ax = grid[0, 1]
    ax.set_title("B   두 외부 특허에서 맞힌 분자", loc="left", weight="bold", pad=13)
    primary = patents.loc[["RF", "Chemprop", "LightGBM"]]
    y = np.arange(len(primary))
    for offset, hit, miss, color, marker in [(-.16, "tp", "fn", TEAL, "o"), (.16, "tn", "fp", AMBER, "D")]:
        total = primary[hit] + primary[miss]
        values = primary[hit] / total
        for i, (fraction, correct, n) in enumerate(zip(values, primary[hit], total)):
            ax.scatter(fraction, i+offset, color=color, marker=marker, s=34, zorder=3)
            ax.annotate(f"{correct}/{n}", (fraction, i+offset), xytext=(6, 0),
                        textcoords="offset points", va="center", fontsize=9)
    ax.set_yticks(y, primary.index)
    ax.set_ylim(2.58, -.55)
    ax.set_xlim(-.035, 1.21)
    ax.set_xticks([0, .25, .5, .75, 1])
    ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set_xlabel("● 활성 46개 적중률     ◆ 기준 미달 3개 적중률")

    ax = grid[1, 0]
    ax.set_title("C   원래 세 후보의 순위", loc="left", weight="bold", pad=13)
    y = np.arange(len(leads))
    for i, row in enumerate(leads.itertuples()):
        start, end = int(row.RF_rank), int(row.lightgbm_pool_rank)
        ax.plot([start, end], [i, i], lw=2, color="#c9d7de")
        ax.scatter(start, i, s=40, color=PALE, zorder=3)
        ax.scatter(end, i, s=42, color=TEAL, marker="D", zorder=3)
        # Right-edge labels stay inside the panel even when a candidate falls near the last rank.
        left = end >= 4000
        ax.annotate(f"{end:,}위", (end, i), xytext=(-6 if left else 6, 8), textcoords="offset points",
                    fontsize=9, ha="right" if left else "left")
    ax.set_xscale("log")
    ax.set_xlim(.7, 33_000)
    ax.set_ylim(2.5, -.55)
    ax.set_xticks([1, 10, 100, 1000, 10000], ["1", "10", "100", "1,000", "10,000"])
    ax.set_yticks(y, leads.molecule_id)
    ax.set_xlabel("통과 모구조 24,962개 내 순위 (로그 눈금)")
    ax.plot([], [], "o", color=PALE, label="기존 RF")
    ax.plot([], [], "D", color=TEAL, label="LightGBM")
    ax.legend(frameon=False, ncol=2, loc="lower right", bbox_to_anchor=(1.02, 1.03),
              fontsize=9, borderaxespad=0, columnspacing=.7, handletextpad=.3)

    ax = grid[1, 1]
    ax.set_title("D   별도 특허 137개 분자의 정량 예측 오차", loc="left", weight="bold", pad=13)
    y = np.arange(len(exact))
    values = exact.MAE.to_numpy()
    ax.barh(y, values, height=.45, color=[PALE, PALE, PALE, TEAL])
    for i, value in enumerate(values):
        ax.annotate(f"{value:.3f}", (value, i), xytext=(5, 0), textcoords="offset points", va="center", fontsize=9)
    ax.set_yticks(y, ["학습 중앙값", "RF", "Chemprop", "LightGBM"])
    ax.set_ylim(len(y)-.45, -.55)
    ax.set_xlim(0, max(values)*1.22)
    ax.set_xlabel("실측 pIC₅₀에 대한 MAE (US9233953B2)")
    fig.text(.046, .057, "검증과 시험은 각각 46개 분자·17개 골격이다. B는 두 특허의 IC₅₀ 한계값, D는 별도 특허 한 건의 정량 IC₅₀를 사용했다.", fontsize=9)
    fig.text(.046, .026, "순위 동률은 최근접 학습 구조와의 유사도, ChEMBL 번호 순으로 정했다. B와 D의 특허 화합물은 본 비교에 사용한 모델의 학습에 포함되지 않았다.", fontsize=9)
    fig.savefig(HERE / "comparison.png", dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
