"""Render the two-target prediction space, measured bounds, and model sensitivity."""
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

# 보고서 조판은 폭 174mm · 높이 상한 138mm다. 세로를 480x138/174로 맞추면
# 가로·세로 어느 쪽으로도 줄지 않아 글씨가 적은 크기 그대로 인쇄된다.
PAGE_WIDTH, PAGE_HEIGHT = 480, 380.7

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from figures import BLUE, INK, OCHRE, TEAL, finish, style
sys.path.insert(0, str(HERE.parent / "full_library"))
from funnel_figure import korean_font


def diagonal(ax, limits):
    lower, upper = limits
    ax.plot([lower, upper], [lower, upper], color="#78858D", lw=.9, ls="--", zorder=1)


def render(finalists=None, destination=HERE / "selectivity.png"):
    q = pd.read_csv(HERE / "selectivity_scores.csv.gz")
    refs = pd.read_csv(HERE / "pair_checks.csv")
    if finalists is None:
        reps = q.loc[q.representative].sort_values("qualified_rank").reset_index(drop=True)
        panel_title = "활성 우선 세 후보의 선택성 예측"
    else:
        reps = finalists[["molecule_id", "panel_rank"]].merge(q, on="molecule_id", how="left",
                                                               validate="one_to_one")
        if len(reps) != 3 or reps.delta_rf.isna().any():
            raise ValueError("Missing selectivity prediction for a fixed ADMET finalist")
        panel_title = "고정 ADMET 세 후보의 선택성 예측"
    report = finalists is not None
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    x, y = q.glyt1_rf_pIC50, q.glyt2_selected_pIC50
    style()
    plt.rcParams.update({"font.family": korean_font()})
    if report:
        plt.rcParams.update({"font.size": 7.4, "axes.labelsize": 7.6, "xtick.labelsize": 7.0,
                             "ytick.labelsize": 7.0, "pdf.fonttype": 42})
    fig = plt.figure(figsize=(PAGE_WIDTH / 72, PAGE_HEIGHT / 72) if report else (11.0, 9.0))
    gs = (fig.add_gridspec(2, 2, height_ratios=[1.75, 1], left=.118, right=.965,
                           bottom=.175, top=.845, hspace=.60, wspace=.30) if report else
          fig.add_gridspec(2, 2, height_ratios=[1.75, 1], left=.105, right=.96,
                           bottom=.15, top=.87, hspace=.46, wspace=.29))
    ax = fig.add_subplot(gs[0, 0])
    ref = fig.add_subplot(gs[0, 1])
    comp = fig.add_subplot(gs[1, :])
    fig.suptitle("GlyT1과 GlyT2 흡수 억제 예측", x=.075 if report else .07,
                 y=.962 if report else .974, ha="left",
                 fontsize=11.8 if report else 18, fontweight="bold")
    t2_label = {"RandomForest": "Random Forest", "Chemprop": "Chemprop"}[summary["axis_models"]["GlyT2"]]
    fig.text(.075 if report else .07, .897 if report else .912,
             f"예측 모델   GlyT1: Random Forest   ·   GlyT2: {t2_label}   |   "
             r"점선 아래쪽은 GlyT1의 IC$_{50}$이 더 낮다는 예측이다.",
             fontsize=7.4 if report else 10)

    cmap = LinearSegmentedColormap.from_list("candidate_counts", ["#D5E7EA", "#58969E", "#164D58"])
    ax.hexbin(x, y, gridsize=42, mincnt=1, bins="log", cmap=cmap, linewidths=0, zorder=2)
    ax.set(xlim=(x.min()-.10, x.max()+.22), ylim=(y.min()-.14, y.max()+.18),
           xlabel=r"GlyT1 예측 pIC$_{50}$", ylabel=r"GlyT2 예측 pIC$_{50}$")
    ax.set_title(f"A   선별을 통과한 구조 {len(q):,}개", loc="left",
                 fontsize=8.6 if report else 12, fontweight="bold")
    diagonal(ax, (min(ax.get_xlim()[0], ax.get_ylim()[0]), max(ax.get_xlim()[1], ax.get_ylim()[1])))
    for i, row in reps.iterrows():
        ax.scatter(row.glyt1_rf_pIC50, row.glyt2_selected_pIC50, marker="*",
                   s=56 if report else 108,
                   color=OCHRE, edgecolor="white", linewidth=.55, zorder=4)
    for i, row in reps.sort_values("glyt2_selected_pIC50").reset_index().iterrows():
        xpos = (0.52, .51, .46)[i]
        ypos = (.13, .47, .85)[i]
        marker_label = row.molecule_id if finalists is None else f"고정 {int(row.panel_rank)}위"
        ax.annotate(marker_label, xy=(row.glyt1_rf_pIC50, row.glyt2_selected_pIC50), xycoords="data",
                    xytext=(xpos, ypos), textcoords="axes fraction", color=INK, ha="center",
                    va="center", fontsize=6.8 if report else 8.2, zorder=5,
                    bbox={"facecolor":"white", "edgecolor":"none", "alpha":.85, "pad":1},
                    arrowprops={"arrowstyle":"-", "color":OCHRE, "linewidth":.75, "shrinkB":5})

    px, py = "glyt1_pIC50_at_boundary", "glyt2_pIC50_at_boundary"
    bounds = (np.floor(min(refs[px].min(), refs[py].min(), x.min(), y.min())-.35),
              np.ceil(max(refs[px].max(), refs[py].max(), x.max(), y.max())+.35))
    ref.hexbin(x, y, gridsize=62, mincnt=1, bins="log", cmap="Greys", alpha=.25, linewidths=0)
    diagonal(ref, bounds)
    binned = refs.groupby([px, py, "glyt1_pIC50_relation", "glyt2_pIC50_relation"], sort=True).size()
    for (bx, by, rx, ry), n in binned.items():
        if rx == ry == "=":
            ref.scatter(bx, by, marker="D", s=48, color=BLUE, zorder=5)
        else:
            shift = {"<": -.30, "=": 0, ">": .30}
            ref.scatter(bx, by, s=8 + 7*np.log2(n), facecolors="white", edgecolors=TEAL, linewidth=.7, zorder=3)
            ref.annotate("", xy=(bx+shift[rx], by+shift[ry]), xytext=(bx, by), zorder=4,
                         arrowprops={"arrowstyle":"->", "color":TEAL, "lw":.8, "shrinkA":0, "shrinkB":0})
    ref.set(xlim=bounds, ylim=bounds, aspect="equal", xlabel=r"GlyT1 pIC$_{50}$", ylabel=r"GlyT2 pIC$_{50}$")
    ref.set_title(f"B   두 표적을 함께 측정한 쌍 {len(refs)}개", loc="left",
                  fontsize=8.6 if report else 12, fontweight="bold")
    ref.legend(handles=[Line2D([], [], lw=0, marker="D", color=BLUE, label="두 값이 확정된 쌍"),
                        Line2D([], [], lw=0, marker=r"$\rightarrow$", markersize=8 if report else 11, color=TEAL,
                               label="한계값이 허용하는 방향")], loc="upper left",
               fontsize=6.6 if report else 8)

    for j, (key, color, marker, label) in enumerate([("delta_rf", BLUE, "o", "단일작업 Random Forest"),
            ("delta_chemprop", TEAL, "s", "단일작업 Chemprop"),
            ("delta_multitask", OCHRE, "D", "다중작업 Chemprop")]):
        comp.scatter(reps[key], np.arange(len(reps))+(j-1)*.16, color=color, marker=marker,
                     s=24 if report else 42, label=label, zorder=4)
    comp.axvline(0, color=INK, lw=1, ls="--")
    comp.set_ylim(len(reps)-.55, -.5)
    labels = (reps.molecule_id if finalists is None else
              [f"고정 {r.panel_rank}위  {r.molecule_id}" for r in reps.itertuples()])
    comp.set_yticks(range(len(reps)), labels, fontsize=7.2 if report else 11)
    if report:
        pos = comp.get_position()
        comp.set_position([.275, pos.y0, .690, pos.height])
        comp.get_yticklabels()[0].set_fontweight("bold")
    comp.grid(axis="x", color="#DEE6E8", linewidth=.7)
    comp.set_xlabel(r"예측값 차이   pIC$_{50}$(GlyT1) $-$ pIC$_{50}$(GlyT2)",
                    fontsize=7.6 if report else 11.5)
    comp.xaxis.set_major_locator(MaxNLocator(nbins=8))
    comp.set_title(f"C   {panel_title}", loc="left",
                   fontsize=9.0 if report else 13, fontweight="bold")
    legend_anchor = (-.345, -.300) if report else (0, -.30)
    comp.legend(loc="upper left", bbox_to_anchor=legend_anchor,
                ncol=3, fontsize=7.0 if report else 10.5,
                **({"columnspacing": 1.2, "handletextpad": .4} if report else {}))
    if finalists is not None:
        held = pd.read_csv(HERE / "pair_document_evaluation.csv")
        held = held.loc[held.model.eq("rf") & held.document_id.eq("all")].iloc[0]
        fig.text(.075, .056, f"방향 적중  ·  항상 GlyT1 우세 {held.glyt1_favored_n}/{held.pairs}"
                 f"     기존 RF {int(refs.direction_agrees.sum())}/{len(refs)}"
                 f"     문헌 보류 RF {held.direction_agrees}/{held.pairs} (GlyT2 우세 {held.glyt2_favored_correct}/{held.glyt2_favored_n})",
                 fontsize=7.2, weight="bold", color=INK)
        fig.text(.075, .018, "A의 색이 진할수록 구조가 많다.   B의 회색은 A와 같은 후보 예측값이다.   "
                 r"C에서 +1은 IC$_{50}$ 비율 10배에 해당한다.", fontsize=6.6)
    else:
        fig.text(.07, .022, "A: 색이 진할수록 해당 구간의 구조가 많다.   B: 회색 배경은 A와 같은 후보 예측값이다.   "
                 r"C: +1은 IC$_{50}$ 비율 10배에 해당한다.", fontsize=8.7)
    if report:
        # bbox_inches="tight"는 테두리를 잘라 비율을 바꾼다. 조판 상한에 정확히
        # 맞춰야 하므로 인쇄용은 지정한 캔버스 그대로 저장한다.
        fig.savefig(destination, dpi=300)
        # CreationDate를 비우지 않으면 PDF가 실행마다 달라져 --check 재검산이 깨진다.
        fig.savefig(destination.with_suffix(".pdf"), metadata={"CreationDate": None})
        plt.close(fig)
    else:
        finish(fig, destination.name, destination.parent)


if __name__ == "__main__":
    render()
