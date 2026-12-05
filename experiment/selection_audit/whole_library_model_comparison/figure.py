"""Draw the rank of CHEMBL4575765 for the four activity-gate/ranking combinations."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle


HERE = Path(__file__).resolve().parent
MODELS = ("RF", "Chemprop")


def main():
    with (HERE / "comparison.csv").open(encoding="utf-8", newline="") as stream:
        scenarios = {
            (r["activity_gate"], r["rank_model"], r["admet_rule"]): r for r in csv.DictReader(stream)
        }
    fonts = {font.name for font in font_manager.fontManager.ttflist}
    plt.rcParams["font.family"] = next(
        font
        for font in ("Malgun Gothic", "Noto Sans CJK KR", "Noto Sans KR", "NanumGothic", "AppleGothic")
        if font in fonts
    )
    ink = "#183341"
    palette = LinearSegmentedColormap.from_list("rank", ["#e9f2f3", "#a7c9d0", "#50869b", "#204c66"])
    scale = Normalize(vmin=0, vmax=50)
    fig, axes = plt.subplots(1, 2, figsize=(9.8, 5.1))
    fig.subplots_adjust(left=0.15, right=0.99, top=0.73, bottom=0.25, wspace=0.16)
    fig.text(
        0.035,
        0.91,
        "활성 선별과 최종 정렬 모델에 따른 CHEMBL4575765의 순위",
        color=ink,
        fontsize=17,
        fontweight="bold",
    )
    fig.text(
        0.035,
        0.84,
        "각 칸은 골격당 최대 3개를 남긴 뒤의 순위 / 후보 수와 그 비율을 표시한다.",
        color="#415a67",
        fontsize=11,
    )

    for i, (ax, title) in enumerate(
        zip(axes, ("고정 ADMET 기준", "선별 후보군별 ADMET 중앙값"), strict=True)
    ):
        ax.set(xlim=(0, 2), ylim=(2, 0))
        ax.set_xticks([0.5, 1.5], MODELS, color=ink, fontsize=11)
        ax.set_yticks([0.5, 1.5], MODELS if i == 0 else ("", ""), color=ink, fontsize=11)
        ax.set_title(title, fontsize=13, fontweight="bold", color=ink, pad=10)
        ax.set_xlabel("최종 정렬 모델", fontsize=10, color="#415a67", labelpad=5)
        if i == 0:
            ax.set_ylabel("활성 선별 모델", fontsize=11, color="#415a67", labelpad=9)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
        for y, gate in enumerate(MODELS):
            for x, ranker in enumerate(MODELS):
                rule = "fixed" if i == 0 else f"{gate}_median"
                record = scenarios[gate, ranker, rule]
                rank, total = int(record["priority_rank"]), int(record["after_scaffold_cap"])
                percent = 100 * rank / total
                ax.add_patch(
                    Rectangle((x, y), 1, 1, facecolor=palette(scale(percent)), edgecolor="white", linewidth=3)
                )
                text_color = "#ffffff" if percent >= 27 else ink
                ax.text(
                    x + 0.5,
                    y + 0.40,
                    f"{rank:,} / {total:,}",
                    ha="center",
                    va="center",
                    fontsize=17,
                    color=text_color,
                    fontweight="bold",
                )
                ax.text(
                    x + 0.5,
                    y + 0.68,
                    f"상위 {percent:.1f}%",
                    ha="center",
                    va="center",
                    fontsize=10,
                    color=text_color,
                )
    fig.text(
        0.035, 0.080, "상위 비율 = 순위 ÷ 후보 수 × 100. 낮을수록 우선순위가 높다.", fontsize=10, color=ink
    )
    fig.text(
        0.035,
        0.035,
        "ChEMBL 37 · 예측 pIC$_{50}$ 하한 6.5 · 최근접 학습 분자 유사도 하한 0.30",
        fontsize=9,
        color="#526773",
    )
    fig.savefig(HERE / "priority_rank.png", dpi=180, facecolor="white", metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    main()
