"""헴 합성 경로 7개 효소의 근거량과, 후보가 그 근거에서 얼마나 떨어져 있는지를 함께 그린다.

보고서 본문 폭 174mm에 들어가는 인쇄용 그림이다. 캔버스를 본문 폭(480pt)으로
잡고 글씨 크기를 인쇄될 크기 그대로 적는다. 조판 지정이 max_height_mm 88이므로 세로를 480×88/174=243pt로 맞춰 배율이 1이 된다.

이전 판은 13인치 화면용 캔버스였다. 그대로 본문에 넣으면 배율이 0.5가 되어
9.8pt 글씨가 5pt로 인쇄됐다. 본문이 11pt이므로 읽히지 않았다.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from full_library.funnel_figure import BLUE, INK, MUTED, RULE, TEAL, korean_font

ROSE = "#9B3A5C"
AMBER = "#B9632B"
SAND = "#C9D4D6"
GRADE_COLOUR = {"A": ROSE, "B": AMBER, "C": TEAL, "U": SAND}
GRADE_TEXT = {"A": "A 확인된 억제", "B": "B 1차 양성", "C": "C 비활성", "U": "판정 불가"}
SHORT = {"CHEMBL4931612": "1위", "CHEMBL4575765": "2위", "CHEMBL3717903": "3위"}
STYLE = {"CHEMBL4931612": (BLUE, "o"), "CHEMBL4575765": (TEAL, "s"), "CHEMBL3717903": (ROSE, "D")}
PAGE_WIDTH, PAGE_HEIGHT = 480, 242.8


def main():
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    table = pd.read_csv(HERE / "pathway_evidence.csv.gz", low_memory=False)
    enzymes = sorted(summary["enzymes"], key=lambda e: e["step"])
    order = [e["symbol"] for e in enzymes]
    y = {s: len(order) - 1 - i for i, s in enumerate(order)}

    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 7.8, "pdf.fonttype": 42})
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(PAGE_WIDTH / 72, PAGE_HEIGHT / 72), facecolor="white",
        gridspec_kw={"width_ratios": [1.12, 1]})
    fig.subplots_adjust(left=.170, right=.972, top=.740, bottom=.262, wspace=.14)
    fig.text(.028, .935, "헴 합성 경로 전체에서 비의도적 억제 근거를 찾는다",
             fontsize=11.6, weight="bold")
    fig.text(.028, .855,
             "EPP는 마지막 단계 FECH가 모자라 PPIX가 쌓이는 병이다. FECH를 막으면 PPIX가 "
             "늘고, 그 위 여섯을 막으면 줄어든다.", fontsize=7.4, color=MUTED)

    for enzyme in enzymes:
        counts, offset = enzyme["record_grades"], 0
        for grade in ("A", "B", "C", "U"):
            width = counts[grade]
            if width:
                left.barh(y[enzyme["symbol"]], width, left=offset, height=.58,
                          color=GRADE_COLOUR[grade], edgecolor="white", linewidth=.5, zorder=3)
                offset += width
        left.text(offset + 12, y[enzyme["symbol"]], f"{enzyme['activity_records']:,}건",
                  va="center", fontsize=6.8, color=MUTED)
    left.set_yticks(range(len(order)))
    left.set_yticklabels([f"{e['step']}. {e['symbol']}" for e in enzymes][::-1], fontsize=7.4)
    for tick, enzyme in zip(left.get_yticklabels(), enzymes[::-1]):
        tick.set_color(ROSE if enzyme["direction_if_inhibited"] == "more_PPIX" else INK)
        tick.set_fontweight("bold" if enzyme["direction_if_inhibited"] == "more_PPIX" else "normal")
    left.set_xlim(0, 880)
    left.set_xticks([0, 400, 800])
    left.set_ylim(-3.10, len(order) - .14)
    left.set_xlabel("ChEMBL 사람 표적 활성 기록 수", fontsize=7.8, labelpad=4)
    left.legend(handles=[Patch(facecolor=GRADE_COLOUR[g], label=GRADE_TEXT[g]) for g in "ABCU"],
                loc="lower center", bbox_to_anchor=(.5, -.018), ncol=2, frameon=False,
                fontsize=7.0, handlelength=.9, handletextpad=.4, columnspacing=1.0)
    left.annotate("", xy=(-.185, y["FECH"] + .34), xytext=(-.185, y["ALAD"] - .30),
                  xycoords=("axes fraction", "data"),
                  arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=.9))
    left.text(-.235, (y["ALAD"] + y["FECH"]) / 2, "헴 합성 진행 방향", rotation=90, va="center",
              ha="center", fontsize=7.0, color=MUTED, transform=left.get_yaxis_transform())
    left.text(0, len(order) - .40, "FECH만 PPIX 증가 방향 · 나머지 여섯은 감소 방향",
              fontsize=7.2, color=ROSE, ha="left", weight="bold")

    pool = table[table["set"].eq("qualified")]
    for enzyme in enzymes:
        symbol = enzyme["symbol"]
        row = y[symbol]
        right.plot([0, 1], [row, row], color=RULE, lw=.6, zorder=0)
        if not enzyme["record_grades"]["A"] and not enzyme["record_grades"]["B"]:
            right.text(.30, row, "A·B 분자가 없다", fontsize=7.0, color=MUTED,
                       ha="center", va="center", style="italic")
            continue
        values = pool[pool.symbol.eq(symbol)].nearest_ab_tanimoto.to_numpy()
        box = right.boxplot([values], positions=[row], orientation="horizontal", widths=.46,
                            whis=(1, 99), showfliers=False, patch_artist=True, zorder=3)
        box["boxes"][0].set(facecolor="#DCE5EC", edgecolor=MUTED, linewidth=.7)
        for part in ("whiskers", "caps"):
            for item in box[part]:
                item.set(color=MUTED, linewidth=.7)
        box["medians"][0].set(color=INK, linewidth=1.2)
        right.scatter([values.max()], [row], marker="^", s=14, color=MUTED, zorder=4)

    for mid, (colour, marker) in STYLE.items():
        sub = table[table.molecule_id.eq(mid) & table["set"].eq("finalist")]
        sub = sub[sub.nearest_ab_tanimoto > 0]
        right.scatter(sub.nearest_ab_tanimoto, [y[s] for s in sub.symbol], marker=marker,
                      s=20, color=colour, zorder=6, label=f"{SHORT[mid]} {mid}")
    for limit, label, colour, lift, side in ((.50, "0.50 참고", MUTED, -.44, "right"),
                                             (.70, "0.70 D 문턱", ROSE, -.44, "left")):
        right.axvline(limit, ymin=.30, color=colour, lw=1.0, ls=(0, (4, 2.2)), zorder=2)
        right.text(limit, len(order) + lift, label, fontsize=7.0, color=colour, ha=side,
                   bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    right.set_yticks(range(len(order)))
    right.set_yticklabels([])
    right.set_xlim(-.02, 1.02)
    right.set_xticks([0, .5, 1.0])
    right.set_ylim(-3.10, len(order) - .14)
    right.set_xlabel("A·B 분자까지의 최근접 Tanimoto", fontsize=7.8, labelpad=4)
    right.legend(loc="lower center", bbox_to_anchor=(.5, -.018), ncol=2, frameon=False,
                 fontsize=6.8, handletextpad=.3, columnspacing=.8)

    for axis in (left, right):
        for spine in ("top", "right", "left"):
            axis.spines[spine].set_visible(False)
        axis.spines["bottom"].set_color(RULE)
        axis.tick_params(axis="x", colors=MUTED, labelsize=7.2)
        axis.tick_params(axis="y", length=0)

    pool_grades = summary["per_set"]["qualified"]["grades"]
    fig.text(.028, .048,
             f"최종 후보 3개와 도킹 629개는 7개 효소 모두 E등급이다 — 근거 부족이지 안전의 "
             f"증거가 아니다.", fontsize=7.0, color=INK)

    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"heme_pathway.{suffix}", dpi=300)
    print(f"저장: {HERE / 'heme_pathway.png'}")


if __name__ == "__main__":
    main()
