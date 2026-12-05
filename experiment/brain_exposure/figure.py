"""후보군의 뇌 노출 분포와, 문턱을 걸었을 때 내주는 활성의 크기를 그린다."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from full_library.funnel_figure import BLUE, INK, MUTED, RULE, TEAL, korean_font

AMBER = "#B9632B"
TEST_MAE = 0.981
INTERVAL_WIDTH = 3.211


def main():
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    panel = pd.read_csv(HERE / "panel_brain_exposure.csv")
    trade = pd.read_csv(HERE / "bbb_tradeoff.csv")
    bito = summary["bitopertin"]["BBB_Martins"]
    finalists = pd.DataFrame(summary["finalists"])

    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 10, "pdf.fonttype": 42})
    fig, (dist, cost) = plt.subplots(1, 2, figsize=(11.6, 5.6))
    fig.subplots_adjust(left=.07, right=.975, top=.73, bottom=.205, wspace=.26)
    fig.text(.034, .925, "같은 표적, 다른 적응증 — 뇌로 가야 하는가", fontsize=15.5, weight="bold")
    fig.text(.034, .855,
             "비토퍼틴은 조현병 치료제로 개발돼 중추신경계 작용이 목적이었다. "
             "EPP의 표적은 골수 적혈구 전구세포다.", fontsize=10.2, color=MUTED)

    # 왼쪽 — 후보군의 뇌 노출 분포
    dist.hist(panel.BBB_Martins, bins=np.arange(0, 1.0001, .025), color=BLUE, alpha=.45,
              edgecolor=BLUE, linewidth=.6)
    dist.axvline(bito, lw=1.9, color=AMBER, zorder=4)
    top = dist.get_ylim()[1]
    dist.text(bito - .012, top * .97, "비토퍼틴 0.801", fontsize=9.8, color=AMBER,
              weight="bold", ha="right", va="top")
    for row, dy in zip(finalists.itertuples(index=False), (.80, .66, .52)):
        dist.scatter([row.BBB_Martins], [top * dy], marker="v", s=58, color=TEAL, zorder=5)
        dist.text(row.BBB_Martins - .015, top * dy, f"{row.original_rank}위 ", fontsize=9,
                  color=TEAL, ha="right", va="center")
    share = summary["panel_distribution"]["fraction_above_bitopertin"] * 100
    dist.annotate(f"후보 996개 중 {share:.0f}%가\n비토퍼틴보다 뇌 노출이 높다",
                  xy=(.40, top * .30), fontsize=10.2, color=INK, ha="center", va="center")
    dist.set_xlim(0, 1.0)
    dist.set_xlabel("예측 혈뇌장벽 투과 (BBB_Martins) · 높을수록 뇌로 잘 감", labelpad=7)
    dist.set_ylabel("후보 수")

    # 오른쪽 — 문턱을 걸 때 내주는 활성
    dist_t, give = trade.bbb_threshold, trade.activity_given_up_pIC50
    cost.axhline(TEST_MAE, ls=(0, (2, 3)), lw=1.2, color=MUTED, zorder=2)
    cost.text(.945, TEST_MAE + .03, f"시험 MAE {TEST_MAE}", fontsize=9.3, color=MUTED, ha="right")
    cost.plot(dist_t, give, "-o", color=BLUE, lw=1.6, ms=7, zorder=4)
    places = {0.3: (0, 13, "center"), 0.5: (0, 13, "center"), 0.7: (0, 13, "center"),
              0.8: (2, -18, "left"), 0.9: (2, 16, "right")}
    for r in trade.itertuples(index=False):
        dx, dy, ha = places[r.bbb_threshold]
        cost.annotate(f"{r.candidates:,}개 · 골격 {r.scaffolds:,}",
                      xy=(r.bbb_threshold, r.activity_given_up_pIC50),
                      xytext=(dx, dy), textcoords="offset points",
                      fontsize=8.8, color=MUTED, ha=ha)
    pick = trade[trade.bbb_threshold.eq(.8)].iloc[0]
    cost.scatter([pick.bbb_threshold], [pick.activity_given_up_pIC50], s=150, marker="o",
                 facecolor="none", edgecolor=AMBER, linewidth=2.0, zorder=5)
    cost.annotate(f"BBB<0.8 에서 내주는 활성 {pick.activity_given_up_pIC50:.3f}\n"
                  f"= 시험 MAE의 {pick.activity_given_up_pIC50/TEST_MAE*100:.0f}% · "
                  f"예측구간 폭의 {pick.activity_given_up_pIC50/INTERVAL_WIDTH*100:.0f}%",
                  xy=(.8, pick.activity_given_up_pIC50 + .02), xytext=(.565, .66),
                  fontsize=10, color=AMBER, weight="bold", ha="center",
                  arrowprops=dict(arrowstyle="-", color=AMBER, lw=1.1))
    cost.set_xlim(.25, .95)
    cost.set_ylim(-.09, 1.16)
    cost.set_xlabel("뇌 노출 문턱 (이 값 미만만 남김)", labelpad=7)
    cost.set_ylabel("내주는 활성 (pIC$_{50}$)")

    for ax in (dist, cost):
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
        ax.spines["left"].set_color(RULE)
        ax.spines["bottom"].set_color(RULE)
        ax.tick_params(colors=MUTED, labelsize=9.2)

    fig.text(.034, .038,
             "선언된 사후 축이다. 동결된 선별의 후보 순위를 바꾸지 않는다. "
             "BBB_Martins는 분류 모델 예측이며 실측 뇌·혈장 비가 아니다.",
             fontsize=9.3, color=MUTED)
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"brain_exposure.{suffix}", dpi=200)
    print(f"저장: {HERE / 'brain_exposure.png'}")


if __name__ == "__main__":
    main()
