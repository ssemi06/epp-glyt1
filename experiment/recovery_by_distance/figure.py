"""학습 거리를 고정하면 회수 성능이 어떻게 보이는지, 그리고 왜 먼 구간만 잴 수 있는지를 그린다.

보고서 본문 폭 174mm에 들어가는 인쇄용 그림이다. 캔버스를 본문 폭(480pt)으로
잡고 글씨 크기를 인쇄될 크기 그대로 적는다. 조판 지정이 max_height_mm 94이므로 세로를 480×94/174=259pt로 맞춰 배율이 1이 된다.

이전 판은 13인치 화면용 캔버스였다. 그대로 본문에 넣으면 배율이 0.5가 되어
9.8pt 글씨가 5pt로 인쇄됐다. 본문이 11pt이므로 읽히지 않았다.
"""
import json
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
SAND = "#C9D4D6"
AMBER = "#B9632B"
METHOD = {"rf_pic50": ("RF", BLUE, "o"), "chemprop_pic50": ("Chemprop", TEAL, "s")}
SOURCE_COLOUR = {"external_patent": ROSE, "scaffold_test": AMBER}
SOURCE_TEXT = {"external_patent": "외부 특허 활성", "scaffold_test": "골격 테스트 활성"}
PAGE_WIDTH, PAGE_HEIGHT = 480, 259.3


def main():
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    table = pd.read_csv(HERE / "recovery_by_distance.csv")
    bands = list(summary["bands"])
    y = {band: len(bands) - 1 - i for i, band in enumerate(bands)}
    finalist_band, bito_band = summary["finalist_band"], summary["bitopertin_band"]
    primary = table[table.panel.eq("random")]

    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 7.8, "pdf.fonttype": 42})
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(PAGE_WIDTH / 72, PAGE_HEIGHT / 72), facecolor="white",
        gridspec_kw={"width_ratios": [1.18, 1]})
    fig.subplots_adjust(left=.158, right=.972, top=.745, bottom=.255, wspace=.10)
    fig.text(.028, .935, "학습 화학과의 거리를 고정하면 회수 성능이 사라진다",
             fontsize=11.6, weight="bold")
    fig.text(.028, .858,
             "출처로 가르면 골격 테스트 AUROC 0.92 · 외부 특허 0.42다. 두 출처는 학습 거리가 "
             "서로 겹치지 않는다.", fontsize=7.4, color=MUTED)

    left.axvline(.5, ymin=.28, color=INK, lw=1.0, zorder=2)
    left.text(.5, len(bands) - .32, "무작위 0.5", fontsize=7.2, color=INK, ha="center",
              bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    for band in bands:
        left.plot([0, 1], [y[band], y[band]], color=RULE, lw=.6, zorder=0)
    for key, (name, colour, marker) in METHOD.items():
        sub = primary[primary.method.eq(key) & primary.reportable]
        for row in sub.itertuples():
            shift = .15 if key == "rf_pic50" else -.15
            left.plot([row.AUROC_lo95, row.AUROC_hi95], [y[row.band] + shift] * 2,
                      color=colour, lw=1.5, solid_capstyle="round", zorder=4)
            left.scatter([row.AUROC], [y[row.band] + shift], marker=marker, s=22,
                         color=colour, zorder=5, edgecolor="white", linewidth=.6)
    for band in bands:
        row = primary[primary.method.eq("rf_pic50") & primary.band.eq(band)].iloc[0]
        if row.reportable:
            continue
        left.text(.5, y[band], f"잴 수 없음 · 배경 {int(row.n_background)}개", fontsize=7.0,
                  color=MUTED, ha="center", va="center", style="italic",
                  bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    left.set_yticks(range(len(bands)))
    left.set_yticklabels(bands[::-1], fontsize=7.4)
    for tick, band in zip(left.get_yticklabels(), bands[::-1]):
        if band == finalist_band:
            tick.set_color(ROSE)
            tick.set_fontweight("bold")
    left.set_xlim(0, 1.0)
    left.set_xticks([0, .25, .5, .75, 1.0])
    left.set_ylim(-1.75, len(bands) - .12)
    left.set_xlabel("활성과 배경을 가르는 AUROC", fontsize=7.8, labelpad=4)
    left.legend(handles=[Line2D([], [], color=c, marker=m, lw=1.5, markersize=4.4,
                                markeredgecolor="white", label=n)
                         for n, c, m in METHOD.values()],
                loc="lower center", bbox_to_anchor=(.5, -.015), ncol=2, frameon=False,
                fontsize=7.2, columnspacing=1.6)
    for band, note, colour in ((finalist_band, "최종 후보 3개", ROSE),
                               (bito_band, "비토퍼틴", MUTED)):
        left.text(.015, y[band] + .42, note, fontsize=7.0, color=colour, va="center",
                  ha="left", weight="bold" if colour == ROSE else "normal")

    for band in bands:
        right.plot([.5, 2.4e5], [y[band], y[band]], color=RULE, lw=.6, zorder=0)
        row = primary[primary.method.eq("rf_pic50") & primary.band.eq(band)].iloc[0]
        if row.n_background:
            right.barh(y[band] + .17, row.n_background, left=.5, height=.30, color=SAND, zorder=3)
        right.text(max(row.n_background, .55) * 1.40, y[band] + .17,
                   f"{int(row.n_background):,}", fontsize=6.8, color=MUTED, va="center")
        entry = next(e for e in summary["actives_by_source_per_band"] if e["band"] == band)
        offset = .5
        for source, colour in SOURCE_COLOUR.items():
            count = entry.get(source, 0)
            if count:
                right.barh(y[band] - .17, count, left=offset, height=.30, color=colour, zorder=3)
                offset += count
        right.text(max(offset, .55) * 1.40, y[band] - .17,
                   f"{entry['actives']}" if entry["actives"] else "0", fontsize=6.8,
                   color=INK if entry["actives"] else MUTED, va="center")
    right.set_xscale("log")
    right.set_xlim(.5, 2.4e5)
    right.set_ylim(-1.75, len(bands) - .12)
    right.set_yticks(range(len(bands)))
    right.set_yticklabels([])
    right.set_xticks([1, 100, 10000])
    right.set_xticklabels(["1", "100", "10,000"])
    right.set_xlabel("구간의 분자 수 · 로그 눈금", fontsize=7.8, labelpad=4)
    right.legend(handles=[Patch(facecolor=SAND, label="라벨 없는 배경")]
                 + [Patch(facecolor=c, label=SOURCE_TEXT[s]) for s, c in SOURCE_COLOUR.items()],
                 loc="lower center", bbox_to_anchor=(.5, -.015), ncol=3, frameon=False,
                 fontsize=7.0, handlelength=.9, columnspacing=.9, handletextpad=.4)
    right.text(2.4e5, len(bands) - .32, "배경은 0.4 위로 거의 없다", fontsize=7.0,
               color=MUTED, ha="right")

    for axis in (left, right):
        for spine in ("top", "right", "left"):
            axis.spines[spine].set_visible(False)
        axis.spines["bottom"].set_color(RULE)
        axis.tick_params(axis="x", colors=MUTED, labelsize=7.2)
        axis.tick_params(axis="y", length=0)

    fig.text(.028, .048,
             "활성 70개는 거리로 완전히 갈린다 — 0.4 아래 46개가 전부 외부 특허, 0.5 위 24개가 "
             "전부 골격 테스트다.", fontsize=7.0, color=INK)

    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"recovery_by_distance.{suffix}", dpi=300)
    print(f"저장: {HERE / 'recovery_by_distance.png'}")


if __name__ == "__main__":
    main()
