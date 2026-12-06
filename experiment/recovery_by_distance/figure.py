"""학습 거리를 고정하면 회수 성능이 어떻게 보이는지, 그리고 왜 먼 구간만 잴 수 있는지를 그린다."""
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from full_library.funnel_figure import BLUE, INK, MUTED, RULE, TEAL, korean_font

ROSE = "#9B3A5C"
AMBER = "#B9632B"
SAND = "#C9D4D6"
METHOD = {"rf_pic50": ("RF", BLUE, "o"), "chemprop_pic50": ("Chemprop", TEAL, "s")}
SOURCE_COLOUR = {"external_patent": ROSE, "scaffold_test": AMBER}
SOURCE_TEXT = {"external_patent": "외부 특허 활성", "scaffold_test": "골격 테스트 활성"}


def main():
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    table = pd.read_csv(HERE / "recovery_by_distance.csv")
    bands = list(summary["bands"])
    y = {band: len(bands) - 1 - i for i, band in enumerate(bands)}
    finalist_band, bito_band = summary["finalist_band"], summary["bitopertin_band"]
    primary = table[table.panel.eq("random")]

    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 10, "pdf.fonttype": 42})
    fig, (left, right) = plt.subplots(1, 2, figsize=(13.2, 6.8),
                                      gridspec_kw={"width_ratios": [1.15, 1]})
    fig.subplots_adjust(left=.142, right=.975, top=.775, bottom=.215, wspace=.26)
    fig.text(.022, .932, "학습 화학과의 거리를 고정하면 회수 성능이 사라진다", fontsize=15.8,
             weight="bold")
    fig.text(.022, .874,
             "출처로 가르면 골격 테스트 AUROC 0.92 · 외부 특허 0.42였다. 그런데 두 출처는 "
             "학습 거리가 서로 겹치지 않는다.", fontsize=10.2, color=MUTED)
    fig.text(.022, .829,
             "거리를 같게 맞춰 다시 재면, 잴 수 있는 모든 구간에서 두 모델 모두 무작위보다 "
             "낮다.", fontsize=10.2, color=MUTED)

    # 왼쪽 — 구간별 AUROC
    left.axvline(.5, color=INK, lw=1.3, zorder=2)
    left.text(.5, len(bands) - .34, "무작위 0.5", fontsize=9.3, color=INK, ha="center")
    for band in bands:
        left.plot([0, 1], [y[band], y[band]], color=RULE, lw=.7, zorder=0)
    for key, (name, colour, marker) in METHOD.items():
        sub = primary[primary.method.eq(key) & primary.reportable]
        for row in sub.itertuples():
            shift = .15 if key == "rf_pic50" else -.15
            left.plot([row.AUROC_lo95, row.AUROC_hi95], [y[row.band] + shift] * 2,
                      color=colour, lw=2.0, solid_capstyle="round", zorder=4)
            left.scatter([row.AUROC], [y[row.band] + shift], marker=marker, s=46,
                         color=colour, zorder=5, edgecolor="white", linewidth=.8)
    for band in bands:
        row = primary[primary.method.eq("rf_pic50") & primary.band.eq(band)].iloc[0]
        if row.reportable:
            continue
        left.text(.5, y[band], f"잴 수 없음 — 배경 {int(row.n_background)}개",
                  fontsize=9.3, color=MUTED, ha="center", va="center", style="italic")
    left.set_yticks(range(len(bands)))
    left.set_yticklabels(bands[::-1], fontsize=10)
    for tick, band in zip(left.get_yticklabels(), bands[::-1]):
        if band == finalist_band:
            tick.set_color(ROSE)
            tick.set_fontweight("bold")
    left.set_xlim(0, 1.0)
    left.set_ylim(-1.55, len(bands) - .15)
    left.set_xlabel("측정된 활성과 라벨 없는 배경을 가르는 AUROC · 무작위 배경 패널", labelpad=7)
    left.legend(handles=[Line2D([], [], color=c, marker=m, lw=2.0, markersize=7,
                                markeredgecolor="white", label=n)
                         for n, c, m in METHOD.values()],
                loc="lower center", bbox_to_anchor=(.5, -.012), ncol=2, frameon=False,
                fontsize=9.2, columnspacing=2.0)
    for band, note, colour in ((finalist_band, "최종 후보 3개가 여기 있다", ROSE),
                               (bito_band, "비토퍼틴이 여기 있다", MUTED)):
        left.text(.018, y[band] + .40, note, fontsize=9.3, color=colour, va="center",
                  ha="left", weight="bold" if colour == ROSE else "normal")

    # 오른쪽 — 왜 먼 구간만 잴 수 있는가
    for band in bands:
        right.plot([.5, 2.4e5], [y[band], y[band]], color=RULE, lw=.7, zorder=0)
        row = primary[primary.method.eq("rf_pic50") & primary.band.eq(band)].iloc[0]
        if row.n_background:
            right.barh(y[band] + .17, row.n_background, left=.5, height=.30, color=SAND,
                       zorder=3)
        right.text(max(row.n_background, .55) * 1.35, y[band] + .17,
                   f"{int(row.n_background):,}", fontsize=9, color=MUTED, va="center")
        entry = next(e for e in summary["actives_by_source_per_band"] if e["band"] == band)
        offset = .5
        for source, colour in SOURCE_COLOUR.items():
            count = entry.get(source, 0)
            if count:
                right.barh(y[band] - .17, count, left=offset, height=.30, color=colour, zorder=3)
                offset += count
        right.text(max(offset, .55) * 1.35, y[band] - .17,
                   f"{entry['actives']}" if entry["actives"] else "0",
                   fontsize=9, color=INK if entry["actives"] else MUTED, va="center")
    right.set_xscale("log")
    right.set_xlim(.5, 2.4e5)
    right.set_ylim(-1.55, len(bands) - .15)
    right.set_yticks(range(len(bands)))
    right.set_yticklabels([])
    right.set_xticks([1, 10, 100, 1000, 10000])
    right.set_xticklabels(["1", "10", "100", "1,000", "10,000"])
    right.set_xlabel("구간에 들어 있는 분자 수 · 로그 눈금", labelpad=7)
    right.legend(handles=[Patch(facecolor=SAND, label="라벨 없는 배경")]
                 + [Patch(facecolor=c, label=SOURCE_TEXT[s]) for s, c in SOURCE_COLOUR.items()],
                 loc="lower center", bbox_to_anchor=(.5, -.012), ncol=3, frameon=False,
                 fontsize=9.2, handlelength=1.1, columnspacing=1.4)
    right.text(2.4e5, len(bands) - .34, "배경은 0.4 위로 거의 없고 0.6 위로는 아예 없다",
               fontsize=9.3, color=MUTED, ha="right")

    for axis in (left, right):
        for spine in ("top", "right", "left"):
            axis.spines[spine].set_visible(False)
        axis.spines["bottom"].set_color(RULE)
        axis.tick_params(axis="x", colors=MUTED, labelsize=9.2)
        axis.tick_params(axis="y", length=0)

    fig.text(.022, .068,
             "활성 70개는 거리로 완전히 갈린다 — 0.4 아래 46개가 전부 외부 특허, 0.5 위 24개가 "
             "전부 골격 테스트다. 출처 효과와 거리 효과를 이 자료로는 분리할 수 없다.",
             fontsize=9.8, color=INK)
    fig.text(.022, .026,
             "배경 분자는 활성 여부 미상이지 측정된 비활성이 아니다. 최종 후보 구간의 활성은 "
             "5개뿐이라 구간이 넓고, 그 폭 자체가 결과다. 선언된 사후 층화이며 후보 순위를 "
             "바꾸지 않는다.", fontsize=9.3, color=MUTED)
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"recovery_by_distance.{suffix}", dpi=200)
    print(f"저장: {HERE / 'recovery_by_distance.png'}")


if __name__ == "__main__":
    main()
