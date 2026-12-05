"""독성 분류 18개 항목의 후보·비토퍼틴 비교와, 같은 기준을 비토퍼틴에 적용한 결과를 그린다."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from full_library.funnel_figure import BLUE, INK, MUTED, RULE, TEAL, korean_font

AMBER = "#B9632B"
ROSE = "#9B3A5C"
SHORT = {"CHEMBL4931612": "1위", "CHEMBL4575765": "2위", "CHEMBL3717903": "3위"}
STYLE = {"CHEMBL4931612": (BLUE, "o"), "CHEMBL4575765": (TEAL, "s"), "CHEMBL3717903": (ROSE, "D")}


def main():
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    table = pd.read_csv(HERE / "endpoint_comparison.csv")
    gates = pd.read_csv(HERE / "bitopertin_gate_check.csv")
    scored = table[table.direction_scored].copy()

    order = (scored.groupby("endpoint").bitopertin.first()
             .sort_values(ascending=True).index.tolist())
    position = {name: i for i, name in enumerate(order)}

    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 10, "pdf.fonttype": 42})
    fig, (panel, gate) = plt.subplots(1, 2, figsize=(12.6, 7.4),
                                      gridspec_kw={"width_ratios": [2.05, 1]})
    fig.subplots_adjust(left=.168, right=.975, top=.80, bottom=.115, wspace=.52)
    fig.text(.022, .935, "임상에 간 약을 기준자로 삼아 이상반응 예측을 다시 읽는다",
             fontsize=15.5, weight="bold")
    fig.text(.022, .878,
             "선별은 ADMET-AI 41개 중 다섯 개만 썼다. 비토퍼틴은 여기서 유일하게 "
             "사람에게 투여된 적이 있는 기준점이다.", fontsize=10.2, color=MUTED)

    for name, y in position.items():
        panel.plot([0, 1], [y, y], color=RULE, lw=.7, zorder=0)
    reference = scored.groupby("endpoint").bitopertin.first()
    panel.scatter(reference[order], [position[n] for n in order], marker="|", s=190,
                  color=AMBER, linewidth=2.4, zorder=5, label="비토퍼틴")
    for mid, (color, marker) in STYLE.items():
        sub = scored[scored.molecule_id.eq(mid)]
        panel.scatter(sub.candidate, [position[n] for n in sub.endpoint], marker=marker,
                      s=34, color=color, zorder=4, label=f"{SHORT[mid]} {mid}")
    panel.set_yticks(range(len(order)))
    labels = [f"{n}  ←" if n in ("Skin_Reaction", "DILI") else n for n in order]
    panel.set_yticklabels(labels, fontsize=9)
    for tick, name in zip(panel.get_yticklabels(), order):
        if name in ("Skin_Reaction", "DILI"):
            tick.set_color(INK)
            tick.set_fontweight("bold")
        else:
            tick.set_color(MUTED)
    panel.set_xlim(-.02, 1.02)
    panel.set_ylim(-.9, len(order) + .25)
    panel.set_xlabel("예측 점수 · 독성 분류 18개 항목은 모두 높을수록 나쁘다", labelpad=7)
    panel.legend(loc="lower right", frameon=False, fontsize=9, handletextpad=.4,
                 borderpad=.2, labelspacing=.38)
    worse = summary["worse_than_bitopertin"]
    panel.text(.5, len(order) - .25,
               "비토퍼틴보다 높은 항목 수 — "
               + " · ".join(f"{SHORT[m]} {worse[m]}/18" for m in SHORT),
               fontsize=10, color=INK, ha="center", weight="bold")

    # 오른쪽 — 우리 기준을 비토퍼틴에게
    gates = gates.iloc[::-1].reset_index(drop=True)
    classification = gates[gates.endpoint.ne("Solubility_AqSolDB")]
    y = range(len(gates))
    for i, row in gates.iterrows():
        colour = ROSE if not row.passed else MUTED
        gate.plot([0, 1], [i, i], color=RULE, lw=.7, zorder=0)
        shown = row.bitopertin if row.endpoint != "Solubility_AqSolDB" else \
            (row.bitopertin + 10) / 10          # -5~0 구간을 0~1로 옮겨 같은 축에 둔다
        gate.scatter([shown], [i], s=70, color=colour, zorder=4)
        side, align = (-.045, "right") if shown < .5 else (.045, "left")
        gate.text(shown + side, i + .25, f"{row.bitopertin:.3f}", fontsize=9.2, color=colour,
                  ha=align, weight="bold" if not row.passed else "normal")
        limit = .5 if row.endpoint != "Solubility_AqSolDB" else .5
        gate.plot([limit, limit], [i - .3, i + .3], color=INK, lw=1.4, zorder=3)
        gate.text(1.04, i, "탈락" if not row.passed else "통과", fontsize=9.2,
                  color=colour, va="center", weight="bold" if not row.passed else "normal")
    gate.set_yticks(list(y))
    gate.set_yticklabels([r.endpoint if r.endpoint != "Solubility_AqSolDB" else "Solubility (환산)"
                          for r in gates.itertuples()], fontsize=9, color=MUTED)
    gate.set_xlim(-.03, 1.16)
    gate.set_ylim(-.75, len(gates) - .35)
    gate.set_xticks([0, .5, 1])
    gate.set_xticklabels(["0", "기준선", "1"])
    gate.set_xlabel("우리 고정 ADMET 기준을 비토퍼틴에 적용", labelpad=7)
    gate.text(.5, -.62, "임상 3상에 간 약이 DILI에서 탈락한다", fontsize=10,
              color=ROSE, ha="center", weight="bold")

    for ax in (panel, gate):
        for spine in ("top", "right", "left"):
            ax.spines[spine].set_visible(False)
        ax.spines["bottom"].set_color(RULE)
        ax.tick_params(axis="x", colors=MUTED, labelsize=9.2)
        ax.tick_params(axis="y", length=0)

    fig.text(.022, .028,
             "선언된 사후 분석이다. 후보 순위도 선별 기준도 바꾸지 않는다. "
             "ADMET-AI는 모델 예측이며 실측이 아니다. 기준자가 하나뿐이라 41개 항목을 보정할 수는 없다.",
             fontsize=9.3, color=MUTED)
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"adr_profile.{suffix}", dpi=200)
    print(f"저장: {HERE / 'adr_profile.png'}")


if __name__ == "__main__":
    main()
