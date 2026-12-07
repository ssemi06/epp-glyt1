"""선별 기준이 실제로 무엇을 걸렀는지, 그리고 학습 유사도 하한이 자료로 지지되는지 그린다."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from full_library.funnel_figure import BLUE, INK, MUTED, RULE, TEAL, korean_font
from full_library.select_features import MORGAN

RDLogger.DisableLog("rdApp.*")
ROSE = "#9B3A5C"
AMBER = "#B9632B"
SAND = "#C9D4D6"
GATE_TEXT = {
    "activity": r"RF 예측 pIC$_{50}$ ≥ 6.5",
    "reference": "비토퍼틴과 다른 골격 · 유사도 ≤ 0.45",
    "train_support": "최근접 학습 유사도 ≥ 0.30",
    "properties": "분자량·지용성·극성·용해도",
}


def training_similarities():
    splits = pd.read_csv(EXP / "model_results/splits.csv")
    train = splits[splits.split.eq("train")]
    fps = [MORGAN.GetFingerprint(Chem.MolFromSmiles(s)) for s in train.smiles]
    return np.array([max(DataStructs.BulkTanimotoSimilarity(f, fps[:i] + fps[i + 1:]))
                     for i, f in enumerate(fps)])


def main():
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    unique = pd.read_csv(HERE / "gate_unique_contribution.csv")
    held = pd.read_csv(HERE / "heldout_similarity_error.csv")
    loo = training_similarities()
    gate = summary["frozen_thresholds"]["min_nearest_train_similarity"]
    train_min = loo.min()
    p5 = np.percentile(loo, 5)
    archived_p5 = summary["applicability_domain"]["loo_nearest_neighbour_percentiles"]["p5"]
    if not np.isclose(p5, archived_p5):
        raise ValueError("Training similarities differ from the archived audit.")
    support = next(s for s in summary["sequential_stages"] if s["stage"] == "nearest_train_support")
    finalists = pd.read_csv(EXP / "selection_audit/finalist_decisions.csv")
    finalist_sim = finalists.loc[finalists.scenario.eq("fixed"), "nearest_train_similarity"]

    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 10, "pdf.fonttype": 42})
    fig, (left, right) = plt.subplots(1, 2, figsize=(13.4, 6.6),
                                      gridspec_kw={"width_ratios": [1.1, 1]})
    fig.subplots_adjust(left=.205, right=.975, top=.775, bottom=.175, wspace=.42)
    fig.text(.022, .930, f"학습 유사도 기준에서 직전 모분자의 {support['removed_fraction_of_input']:.2%}가 제외됐다",
             fontsize=15.2, weight="bold")
    fig.text(.022, .873,
             f"학습 유사도 단계에 들어온 {support['input']:,}개 중 {support['removed']:,}개가 제외됐다. "
             "네 기준의 적용 순서를 바꾸면 각 단계에 귀속되는 탈락 수가 달라진다.", fontsize=10.1, color=MUTED)
    fig.text(.022, .828,
             "왼쪽은 기준별 탈락 수, 오른쪽은 각 분자와 가장 가까운 학습 분자 사이의 유사도를 나타낸다.",
             fontsize=10.1, color=MUTED)

    # 왼쪽 — 순서 의존성과 고유 기여
    order = ["reference", "activity", "properties", "train_support"]
    y = {g: i for i, g in enumerate(order)}
    for row in unique.itertuples():
        if row.gate not in y:
            continue
        line = y[row.gate]
        left.plot([max(row.first_fail_min, .7), row.first_fail_max], [line] * 2,
                  color=SAND, lw=9, solid_capstyle="butt", zorder=2)
        left.scatter([row.original_first_fail], [line], marker="o", s=52, color=BLUE,
                     zorder=5, edgecolor="white", linewidth=.9)
        left.scatter([max(row.sole_failure, .7)], [line], marker="D", s=44, color=ROSE,
                     zorder=6, edgecolor="white", linewidth=.9)
        left.text(row.first_fail_max * 1.5, line,
                  f"{row.sole_failure:,} 고유", fontsize=9, color=ROSE, va="center")
    left.set_yticks(range(len(order)))
    left.set_yticklabels([GATE_TEXT[g] for g in order], fontsize=10)
    for tick, name in zip(left.get_yticklabels(), order):
        if name == "train_support":
            tick.set_color(ROSE)
            tick.set_fontweight("bold")
    left.set_xscale("log")
    left.set_xlim(.7, 2.2e7)
    left.set_ylim(-1.15, len(order) - .25)
    left.set_xticks([1, 100, 10_000, 1_000_000])
    left.set_xticklabels(["1", "100", "1만", "100만"])
    left.set_xlabel("떨어뜨린 모분자 수 · 모집단 2,595,427개 · 로그 눈금", labelpad=7)
    left.legend(handles=[
        Line2D([], [], color=BLUE, marker="o", lw=0, markersize=8, markeredgecolor="white",
               label="우리 퍼널에서 귀속된 수"),
        Line2D([], [], color=SAND, lw=7, label="24가지 순서에서 가능한 범위"),
        Line2D([], [], color=ROSE, marker="D", lw=0, markersize=7, markeredgecolor="white",
               label="그 기준만 떨어뜨리는 수")],
        loc="lower center", bbox_to_anchor=(.5, -.015), ncol=1, frameon=False, fontsize=9,
        handletextpad=.6, labelspacing=.42)

    # 오른쪽 — 학습 자료가 지지하는 적용 범위
    bins = np.linspace(0, 1, 41)
    right.hist(loo, bins=bins, color=SAND, edgecolor="white", linewidth=.5, zorder=2,
               label=f"학습 {len(loo)}개 · 자기 자신 제외")
    right.hist(held.nearest_train_similarity, bins=bins, color=TEAL, alpha=.75,
               edgecolor="white", linewidth=.5, zorder=3, label=f"보류 {len(held)}개 · 학습 분자와 비교")
    top = right.get_ylim()[1]
    text_background = {"facecolor": "white", "edgecolor": "none", "pad": 1}
    right.axvline(gate, color=ROSE, lw=1.6, zorder=5)
    right.text(gate + .012, top * .62, f"선별 하한 {gate:.2f}", fontsize=9.4, color=ROSE,
               weight="bold")
    right.axvline(p5, color=INK, lw=1.4, ls=(0, (4, 2.2)), zorder=5)
    right.text(p5 - .018, top * .99,
               f"학습 분포의 제5백분위 {p5:.3f}", fontsize=9.2, color=INK,
               ha="right", va="top", zorder=6, bbox=text_background)
    for value in finalist_sim:
        right.scatter([value], [top * .055], marker="v", s=40, color=BLUE, zorder=7,
                      edgecolor="white", linewidth=.7)
    right.text(.345, top * .13, f"최종 후보 {len(finalist_sim)}개", fontsize=9.3, color=BLUE, weight="bold",
               zorder=6, bbox=text_background)
    right.annotate("", xy=(0, top * .40), xytext=(train_min, top * .40),
                   arrowprops=dict(arrowstyle="<->", color=MUTED, lw=1.1))
    right.text(.01, top * .44, f"학습 관측 최솟값({train_min:.3f}) 미만", fontsize=9.2, color=MUTED,
               zorder=6, bbox=text_background)
    right.set_xlim(0, 1)
    right.set_xlabel("Morgan r=2 · 2048비트 · 비키랄 Tanimoto", labelpad=7)
    right.set_ylabel("분자 수", labelpad=6)
    right.legend(loc="upper left", bbox_to_anchor=(0, .88), facecolor="white", edgecolor="none",
                 framealpha=1, fontsize=9,
                 handlelength=1.1, handletextpad=.5, labelspacing=.35)

    for axis in (left, right):
        for spine in ("top", "right"):
            axis.spines[spine].set_visible(False)
        axis.spines["bottom"].set_color(RULE)
        axis.spines["left"].set_color(RULE)
        axis.tick_params(colors=MUTED, labelsize=9.2)
    left.tick_params(axis="y", length=0, colors=INK)

    fig.text(.022, .068,
             f"학습 {len(loo)}개의 최근접 유사도 최솟값은 {train_min:.3f}이고 제5백분위는 {p5:.3f}이다. "
             f"최종 후보 {len(finalist_sim)}개의 최근접 학습 유사도는 {finalist_sim.min():.3f}~{finalist_sim.max():.3f} 범위에 있다.",
             fontsize=9.8, color=INK)
    fig.text(.022, .026,
             f"보류 {len(held)}개 중 {gate:.2f} 미만은 {int((held.nearest_train_similarity < gate).sum())}개로, "
             "해당 문턱 전후의 예측 오차를 비교할 표본이 부족하다.",
             fontsize=9.3, color=MUTED)
    for suffix in ("png", "pdf"):
        metadata = {"CreationDate": None, "ModDate": None} if suffix == "pdf" else {}
        fig.savefig(HERE / f"gate_justification.{suffix}", dpi=200, metadata=metadata)
    plt.close(fig)
    print(f"저장: {HERE / 'gate_justification.png'}")


if __name__ == "__main__":
    main()
