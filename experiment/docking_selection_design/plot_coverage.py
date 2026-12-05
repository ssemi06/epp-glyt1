"""Plot held-out structural coverage against the total number of proposed docking ligands."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import MultipleLocator
import pandas as pd

HERE = Path(__file__).resolve().parent
Y = "coverage_pct_undocked_t0_5"
X = "total_docked_proposed"


def main():
    summary = pd.read_csv(HERE / "coverage.csv")
    paths = pd.read_csv(HERE / "policy_picks.csv")
    matched = pd.read_csv(HERE / "matched_budget.csv")
    random = pd.read_csv(HERE / "random_reference.csv")[[X, Y]].copy()
    matched_random = matched.loc[matched.policy.str.startswith("random_"), [X, Y]]
    random = random.loc[~random[X].isin(matched_random[X])]
    rand = pd.concat([random, matched_random]).groupby(X)[Y].agg(["mean", "std"])
    baseline = summary.loc[summary.policy.eq("original_67")].iloc[0]
    total = int(baseline.undocked_parents + baseline[X])
    start = int(baseline[X])
    rand.loc[start] = [baseline[Y], 0]
    rand = rand.sort_index()
    focal = matched.loc[matched.policy.eq("max_coverage_new_scaffold")].iloc[0]

    for name in ("Malgun Gothic", "Noto Sans CJK KR", "Noto Sans KR", "NanumGothic"):
        if name in font_manager.get_font_names():
            plt.rcParams["font.family"] = name
            break
    else:
        raise RuntimeError("Install a Korean font, such as Noto Sans KR, to render the labels.")
    plt.rcParams.update({"font.size": 10.8, "axes.unicode_minus": False})
    fig, ax = plt.subplots(figsize=(8.5, 5.3), layout=None)
    fig.subplots_adjust(left=0.13, right=0.965, top=0.81, bottom=0.16)
    ink, teal, blue, orange, grey = "#192C35", "#00756B", "#3B5B92", "#A75A22", "#96A6A7"
    fig.text(0.055, 0.946, "도킹 후보 수에 따른 미선정 분자의 구조 대표율",
             fontsize=17, color=ink, weight="bold", va="center")
    fig.text(0.055, 0.878, "통과 분자 24,962개  ·  대표 분자와의 최고 Tanimoto 유사도 ≥ 0.50",
             fontsize=10.3, color="#3C4F56", va="center")

    for method, label, color in (
            ("max_coverage_new_scaffold", "새 골격에서 대표 범위 최대화", teal),
            ("rf_rank", "RF 예측 점수순", blue)):
        df = paths.loc[paths.policy.eq(method)]
        sizes = df.total_after_addition
        percent = 100 * (df.covered_all_t0_5 - sizes) / (total - sizes)
        ax.plot([start, *sizes], [baseline[Y], *percent], color=color, lw=2.25, label=label,
                solid_capstyle="round", zorder=4)
    ax.fill_between(rand.index, rand["mean"] - rand["std"], rand["mean"] + rand["std"],
                    facecolor=orange, alpha=0.18, linewidth=0)
    ax.plot(rand.index, rand["mean"], color=orange, lw=1.8, ls="--", marker="o", ms=3.6,
            label="무작위 선정 (20회 평균 ± 1 표준편차)", zorder=3)
    ax.hlines(50, 50, focal[X], color=grey, lw=1.1, linestyles=(0, (3, 3)), zorder=1)
    ax.vlines(focal[X], 0, focal[Y], color=grey, lw=1.1, linestyles=(0, (3, 3)), zorder=1)
    ax.scatter([focal[X]], [focal[Y]], color=teal, edgecolors="white", linewidth=1.2, s=65, zorder=7)
    ax.annotate(f"{int(focal[X])}개  ·  {focal[Y]:.2f}%", (focal[X], focal[Y]), xytext=(14, -17),
                textcoords="offset points", ha="left", va="top", color=teal, weight="bold", fontsize=11.3,
                arrowprops={"arrowstyle": "-", "color": teal, "lw": 1.0, "shrinkA": 3, "shrinkB": 5})
    ax.scatter([start], [baseline[Y]], color=ink, s=25, zorder=6)
    ax.set(xlim=(50, 1010), ylim=(0, 65), xlabel="전체 도킹 후보 수 (기존 67개 포함)",
           ylabel="미선정 분자의 구조 대표율 (%)")
    ax.set_xticks([67, 200, 400, 600, 800, 1000], ["67", "200", "400", "600", "800", "1,000"])
    ax.yaxis.set_major_locator(MultipleLocator(10))
    ax.grid(axis="y", color="#E1E6E7", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(colors="#43565E", length=3, width=0.7)
    ax.xaxis.label.set_color(ink)
    ax.yaxis.label.set_color(ink)
    ax.xaxis.labelpad = 9
    ax.yaxis.labelpad = 8
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#A0AFB2")
        ax.spines[side].set_linewidth(0.8)
    handles, labels = ax.get_legend_handles_labels()
    ax.legend([handles[i] for i in (0, 2, 1)], [labels[i] for i in (0, 2, 1)], frameon=False,
              loc="upper left", borderaxespad=0.35, fontsize=9.6, labelcolor=ink)
    fig.savefig(HERE / "coverage_vs_size.png", dpi=300, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
