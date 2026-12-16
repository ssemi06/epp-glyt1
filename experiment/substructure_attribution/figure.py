"""후보의 점수를 올린 것이 흔한 조각인지 드문 조각인지, 그리고 그 점수가 문턱에서 얼마나 떨어져 있는지 그린다."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from full_library.funnel_figure import BLUE, INK, MUTED, RULE, TEAL, korean_font

ROSE = "#9B3A5C"
SAND = "#C9D4D6"
BUCKETS = [("흔하다 (학습 50% 이상)", SAND),
           ("중간 (학습 10~106개)", BLUE),
           ("드물다 (학습 1~9개)", TEAL),
           ("보이지 않는다 (학습 0개)", ROSE)]
SHORT = {"CHEMBL4931612": "후보 1\nCHEMBL4931612", "CHEMBL4575765": "후보 2\nCHEMBL4575765",
         "CHEMBL3717903": "후보 3\nCHEMBL3717903", "CHEMBL1171829": "비토퍼틴\n(양성 대조)"}


def main():
    facts = json.loads((HERE / "posthoc_descriptives.json").read_text(encoding="utf-8"))
    frozen = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    coverage = pd.read_csv(HERE / "coverage.csv")
    empty = facts["empty_fingerprint_prediction"]
    gate = facts["screening_gate_pIC50"]
    order = ["CHEMBL4931612", "CHEMBL4575765", "CHEMBL3717903", "CHEMBL1171829"]

    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 10, "pdf.fonttype": 42})
    fig, (left, right) = plt.subplots(1, 2, figsize=(13.2, 7.2),
                                      gridspec_kw={"width_ratios": [1.18, 1.0]})
    fig.subplots_adjust(left=.112, right=.975, top=.648, bottom=.225, wspace=.26)
    fig.text(.020, .948, "점수를 올린 것은 흔한 조각이었다 — 그리고 문턱은 무지보다 낮다",
             fontsize=15.4, weight="bold")
    fig.text(.020, .894,
             "동결된 Random Forest에서 켜진 비트를 하나씩 꺼 보며 예측이 얼마나 내려가는지 쟀다. "
             "내려간 만큼이 그 부분구조의 기여다.", fontsize=10.2, color=MUTED)
    fig.text(.020, .853,
             "학습 213개에 한 번도 없는 비트는 분기 후보가 될 수 없으므로 기여가 정확히 0이다 — "
             "후보의 신규성은 모델에게 보이지 않는다.", fontsize=10.2, color=MUTED)

    # 왼쪽 — 양의 기여를 학습에서의 흔함 정도로 쪼갠다.
    y = np.arange(len(order))[::-1]
    base = np.zeros(len(order))
    for name, color in BUCKETS:
        width = np.array([facts["molecules"][m]["buckets"][name]["share_of_positive"] * 100
                          for m in order])
        left.barh(y, width, left=base, height=.56, color=color, edgecolor="white", linewidth=.9,
                  zorder=3)
        for index, (value, start) in enumerate(zip(width, base)):
            if value >= 7.0:
                left.text(start + value / 2, y[index], f"{value:.0f}%", ha="center", va="center",
                          fontsize=9.6, color=INK if color is not BLUE else "white",
                          weight="bold", zorder=4)
        base += width
    left.set_yticks(y, [SHORT[m] for m in order], fontsize=9.6)
    left.set_xlim(0, 100)
    left.set_xlabel("예측을 올린 기여의 몫 (%)", labelpad=8)
    left.set_title("무엇이 점수를 올렸나", fontsize=11.8, weight="bold", loc="left", pad=24)
    left.text(0, 1.018, "흔한 조각이 절반 가까이를 가져간다", transform=left.transAxes,
              fontsize=9.6, color=MUTED)
    invisible = [facts["molecules"][m]["buckets"]["보이지 않는다 (학습 0개)"]["bits"] for m in order]

    # 오른쪽 — 예측과 문턱 사이의 거리.
    brief = {"CHEMBL4931612": "후보 1", "CHEMBL4575765": "후보 2",
             "CHEMBL3717903": "후보 3", "CHEMBL1171829": "비토퍼틴"}
    marks = [(brief[m], facts["molecules"][m]["prediction"], BLUE, "D") for m in order]
    marks += [("학습 213개 평균", facts["train_pIC50_mean"], MUTED, "s"),
              ("빈 지문 (무지 모델)", empty, ROSE, "o")]
    right.axvspan(gate, empty, color=ROSE, alpha=.10, zorder=1)
    right.axvline(gate, color=ROSE, lw=1.6, ls=(0, (4, 2.2)), zorder=4)
    rows = np.arange(len(marks))[::-1]
    for row, (name, value, color, shape) in zip(rows, marks):
        right.plot([gate - .33, value], [row, row], color=RULE, lw=.9, zorder=2)
        right.plot([value], [row], marker=shape, markersize=8.5, color=color,
                   markeredgecolor="white", markeredgewidth=1.1, zorder=5)
        right.text(value + .035, row, f"{value:.3f}", fontsize=9.6, va="center", color=color,
                   weight="bold")
    right.set_yticks(rows, [name for name, *_ in marks], fontsize=9.4)
    right.set_xlim(gate - .35, 8.02)
    right.set_xlabel("예측 pIC$_{50}$", labelpad=8)
    right.set_title("문턱까지의 거리", fontsize=11.8, weight="bold", loc="left", pad=24)
    right.text(0, 1.018, f"선별 문턱 {gate}은 빈 지문 예측 {empty:.3f}보다 아래에 있다",
               transform=right.transAxes, fontsize=9.6, color=ROSE, weight="bold")
    right.annotate("", xy=(empty, .44), xytext=(gate, .44),
                   arrowprops=dict(arrowstyle="<->", color=ROSE, lw=1.3))
    right.text((gate + empty) / 2, .52, f"{empty - gate:.2f}", fontsize=9.6, color=ROSE,
               ha="center", va="bottom", weight="bold")
    right.tick_params(axis="y", pad=4)

    for axis in (left, right):
        for spine in ("top", "right"):
            axis.spines[spine].set_visible(False)
        axis.spines["bottom"].set_color(RULE)
        axis.spines["left"].set_color(RULE)
        axis.tick_params(colors=MUTED, labelsize=9.2)

    fig.legend(handles=[Patch(facecolor=color, label=name) for name, color in BUCKETS]
               + [Line2D([], [], color=ROSE, lw=1.6, ls=(0, (4, 2.2)),
                         label=f"선별 문턱 pIC50 {gate}")],
               loc="lower center", bbox_to_anchor=(.5, .706), ncol=5, frameon=False,
               fontsize=9.4, handletextpad=.7, columnspacing=1.8)

    lift = [facts["molecules"][m]["structural_lift_over_empty_fingerprint"] for m in order[:3]]
    fig.text(.020, .118,
             f"후보 3개의 예측은 빈 지문보다 {min(lift):.2f}~{max(lift):.2f}만큼 높다. 그 상승분의 "
             f"43~49%가 학습 213개 중 절반 이상이 가진 흔한 조각에서 오고, 학습에 한 번도 없는 비트 "
             f"{min(invisible)}~{max(invisible)}개의 기여는 정확히 0이다.", fontsize=9.8, color=INK)
    fig.text(.020, .086,
             "가장 크게 기여한 두 비트는 네 분자가 모두 같다 — 지방족 탄소 하나와 카보닐이며, "
             "각각 학습 189개와 188개에 들어 있다.", fontsize=9.8, color=INK)
    fig.text(.020, .054,
             f"읽히는 비트 비율은 후보 {min(coverage[coverage.role.eq('finalist')].readable_on_bit_fraction):.1%}"
             f"~{max(coverage[coverage.role.eq('finalist')].readable_on_bit_fraction):.1%}, "
             f"비토퍼틴 {frozen['headline']['control_readable_fraction']:.1%}로 큰 차이가 없다. "
             "최근접 유사도 0.31이 낮은 것은 조각이 낯설어서가 아니라 조합이 낯설어서다.",
             fontsize=9.8, color=INK)
    fig.text(.020, .020,
             "막대의 쪼갬은 결과를 본 뒤에 더한 기술 통계다. 동결된 것은 '읽히는 비트의 비율'과 "
             "상위 12비트 해독까지이며, 이 그림으로 후보를 다시 정렬하지 않았다.",
             fontsize=9.2, color=MUTED)
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"substructure_attribution.{suffix}", dpi=200)
    print(f"저장: {HERE / 'substructure_attribution.png'}")


if __name__ == "__main__":
    main()
