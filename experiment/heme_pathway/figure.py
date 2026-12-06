"""헴 합성 경로 7개 효소의 근거량과, 후보가 그 근거에서 얼마나 떨어져 있는지를 함께 그린다.

왼쪽은 효소마다 ChEMBL에 무엇이 있는지(확인된 억제·1차 양성·비활성·판정 불가), 오른쪽은
그 A/B 분자들과 우리 분자 사이의 최근접 Tanimoto다. 두 패널의 세로축은 같은 효소 순서다.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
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


def main():
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    table = pd.read_csv(HERE / "pathway_evidence.csv.gz", low_memory=False)
    enzymes = sorted(summary["enzymes"], key=lambda e: e["step"])
    order = [e["symbol"] for e in enzymes]
    y = {s: len(order) - 1 - i for i, s in enumerate(order)}   # 2단계가 위로

    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 10, "pdf.fonttype": 42})
    fig, (left, right) = plt.subplots(1, 2, figsize=(13.0, 6.9),
                                      gridspec_kw={"width_ratios": [1.12, 1]})
    fig.subplots_adjust(left=.140, right=.975, top=.790, bottom=.225, wspace=.30)
    fig.text(.022, .930, "헴 합성 경로 전체에서 비의도적 억제 근거를 찾는다", fontsize=15.8,
             weight="bold")
    fig.text(.022, .873,
             "EPP는 마지막 단계 FECH가 모자라 PPIX가 쌓이는 병이다. FECH를 막으면 PPIX가 "
             "늘고, 그 위 여섯 효소를 막으면 줄어든다.", fontsize=10.2, color=MUTED)
    fig.text(.022, .828,
             "같은 종류의 오프타깃 발견이 경로 어디냐에 따라 반대 방향을 가리킨다. 방향 라벨은 "
             "자료를 읽기 전에 동결했다.", fontsize=10.2, color=MUTED)

    # 왼쪽 — 효소별로 ChEMBL에 무엇이 있는가
    for enzyme in enzymes:
        counts, offset = enzyme["record_grades"], 0
        for grade in ("A", "B", "C", "U"):
            width = counts[grade]
            if width:
                left.barh(y[enzyme["symbol"]], width, left=offset, height=.58,
                          color=GRADE_COLOUR[grade], edgecolor="white", linewidth=.6, zorder=3)
                offset += width
        left.text(offset + 12, y[enzyme["symbol"]], f"{enzyme['activity_records']:,}건",
                  va="center", fontsize=9.2, color=MUTED)
    left.set_yticks(range(len(order)))
    left.set_yticklabels([f"{e['step']}. {e['symbol']}" for e in enzymes][::-1], fontsize=10.2)
    for tick, enzyme in zip(left.get_yticklabels(), enzymes[::-1]):
        tick.set_color(ROSE if enzyme["direction_if_inhibited"] == "more_PPIX" else INK)
        tick.set_fontweight("bold" if enzyme["direction_if_inhibited"] == "more_PPIX" else "normal")
    left.set_xlim(0, 880)
    left.set_ylim(-1.75, len(order) - .18)
    left.set_xlabel("ChEMBL 사람 표적 활성 기록 수", labelpad=7)
    left.legend(handles=[Patch(facecolor=GRADE_COLOUR[g], label=GRADE_TEXT[g]) for g in "ABCU"],
                loc="lower center", bbox_to_anchor=(.5, -.016), ncol=4, frameon=False,
                fontsize=9, handlelength=1.1, handletextpad=.5, columnspacing=1.5)
    left.annotate("", xy=(-.148, y["FECH"] + .34), xytext=(-.148, y["ALAD"] - .30),
                  xycoords=("axes fraction", "data"),
                  arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.1))
    left.text(-.183, (y["ALAD"] + y["FECH"]) / 2, "헴 합성 진행 방향", rotation=90, va="center",
              ha="center", fontsize=9.2, color=MUTED, transform=left.get_yaxis_transform())
    left.text(0, len(order) - .42, "FECH만 억제 시 PPIX 증가 방향 · 나머지 여섯은 감소 방향",
              fontsize=9.4, color=ROSE, ha="left", weight="bold")

    # 오른쪽 — A/B 분자까지의 최근접 거리
    pool = table[table["set"].eq("qualified")]
    for enzyme in enzymes:
        symbol = enzyme["symbol"]
        row = y[symbol]
        right.plot([0, 1], [row, row], color=RULE, lw=.7, zorder=0)
        if not enzyme["record_grades"]["A"] and not enzyme["record_grades"]["B"]:
            right.text(.25, row, "A·B 분자가 없어 비교할 대상이 없다", fontsize=9.2,
                       color=MUTED, ha="center", va="center", style="italic")
            continue
        values = pool[pool.symbol.eq(symbol)].nearest_ab_tanimoto.to_numpy()
        box = right.boxplot([values], positions=[row], orientation="horizontal", widths=.46, whis=(1, 99),
                            showfliers=False, patch_artist=True, zorder=3)
        box["boxes"][0].set(facecolor="#DCE5EC", edgecolor=MUTED, linewidth=.9)
        for part in ("whiskers", "caps"):
            for item in box[part]:
                item.set(color=MUTED, linewidth=.9)
        box["medians"][0].set(color=INK, linewidth=1.5)
        right.scatter([values.max()], [row], marker="^", s=26, color=MUTED, zorder=4)

    for mid, (colour, marker) in STYLE.items():
        sub = table[table.molecule_id.eq(mid) & table["set"].eq("finalist")]
        sub = sub[sub.nearest_ab_tanimoto > 0]
        right.scatter(sub.nearest_ab_tanimoto, [y[s] for s in sub.symbol], marker=marker,
                      s=40, color=colour, zorder=6, label=f"{SHORT[mid]} {mid}")
    for limit, label, colour, lift in ((.50, "0.50 참고 구간", MUTED, -.72),
                                       (.70, "0.70 D 등급 문턱", ROSE, -.42)):
        right.axvline(limit, ymin=.10, color=colour, lw=1.2, ls=(0, (4, 2.2)), zorder=2)
        right.text(limit, len(order) + lift, label, fontsize=9.2, color=colour, ha="center")
    right.set_yticks(range(len(order)))
    right.set_yticklabels([])
    right.set_xlim(-.02, 1.02)
    right.set_ylim(-1.75, len(order) - .18)
    right.set_xlabel("A·B 등급 분자까지의 최근접 Tanimoto · 통과 모분자 25,407개 분포", labelpad=7)
    right.legend(loc="lower center", bbox_to_anchor=(.5, -.016), ncol=3, frameon=False,
                 fontsize=9, handletextpad=.4, columnspacing=1.4)

    for axis in (left, right):
        for spine in ("top", "right", "left"):
            axis.spines[spine].set_visible(False)
        axis.spines["bottom"].set_color(RULE)
        axis.tick_params(axis="x", colors=MUTED, labelsize=9.2)
        axis.tick_params(axis="y", length=0)

    pool_grades = summary["per_set"]["qualified"]["grades"]
    fig.text(.022, .068,
             f"최종 후보 3개와 도킹 629개는 7개 효소 모두에서 E등급이다. 통과 모분자 "
             f"25,407개 가운데 A등급은 {pool_grades['A']}건뿐이고 둘 다 PPIX 감소 방향이며 "
             f"효력은 85~87 μM이다. FECH 방향의 A·B·D는 어느 집합에도 없다.",
             fontsize=9.8, color=INK)
    fig.text(.022, .024,
             "E는 근거 부족이지 안전의 증거가 아니다. 감소 방향 라벨도 유익의 근거가 아니다. "
             "선언된 사후 주석이며 후보 순위를 다시 계산하지 않는다.",
             fontsize=9.3, color=MUTED)
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"heme_pathway.{suffix}", dpi=200)
    print(f"저장: {HERE / 'heme_pathway.png'}")


if __name__ == "__main__":
    main()
