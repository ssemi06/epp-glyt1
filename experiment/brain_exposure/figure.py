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
                         "axes.unicode_minus": False, "font.size": 8, "pdf.fonttype": 42})
    # 본문 배치 폭 6.85인치에 100% 실사이즈로 들어간다. 글자 크기는 인쇄 크기 그대로다.
    fig, (dist, cost) = plt.subplots(1, 2, figsize=(6.85, 3.35))
    fig.subplots_adjust(left=.125, right=.975, top=.700, bottom=.300, wspace=.30)
    fig.text(.020, .955, "같은 표적, 다른 적응증 — 뇌로 가야 하는가", fontsize=11, weight="bold",
             va="top")
    fig.text(.020, .868,
             "비토퍼틴은 조현병 치료제로 개발돼 중추신경계 작용이 목적이었다. "
             "EPP의 표적은 골수 적혈구 전구세포다.", fontsize=8.6, color=MUTED, va="top")

    # 왼쪽 — 후보군의 뇌 노출 분포
    dist.hist(panel.BBB_Martins, bins=np.arange(0, 1.0001, .025), color=BLUE, alpha=.45,
              edgecolor=BLUE, linewidth=.6)
    dist.axvline(bito, lw=1.6, color=AMBER, zorder=4)
    top = dist.get_ylim()[1]
    dist.text(bito - .018, top * .99, "비토퍼틴 0.801", fontsize=8, color=AMBER,
              weight="bold", ha="right", va="top")
    for row, dy in zip(finalists.itertuples(index=False), (.78, .62, .46)):
        dist.scatter([row.BBB_Martins], [top * dy], marker="v", s=36, color=TEAL, zorder=5)
        dist.text(row.BBB_Martins - .022, top * dy, f"{row.original_rank}위", fontsize=7.5,
                  color=TEAL, ha="right", va="center")
    share = summary["panel_distribution"]["fraction_above_bitopertin"] * 100
    dist.annotate(f"후보 996개 중 {share:.0f}%가\n비토퍼틴보다 뇌 노출이 높다",
                  xy=(.37, top * .30), fontsize=8, color=INK, ha="center", va="center",
                  linespacing=1.45)
    dist.set_xlim(0, 1.0)
    dist.set_xlabel("예측 혈뇌장벽 투과 (BBB_Martins) · 높을수록 뇌로 잘 감",
                    fontsize=8.6, labelpad=5)
    dist.set_ylabel("후보 수", fontsize=8.6)
    dist.yaxis.set_label_coords(-.115, .5)

    # 오른쪽 — 문턱을 걸 때 내주는 활성
    dist_t, give = trade.bbb_threshold, trade.activity_given_up_pIC50
    cost.axhline(TEST_MAE, ls=(0, (2, 3)), lw=1.1, color=MUTED, zorder=2)
    cost.text(1.04, TEST_MAE + .04, f"시험 MAE {TEST_MAE}", fontsize=7.5, color=MUTED, ha="right")
    cost.plot(dist_t, give, "-o", color=BLUE, lw=1.4, ms=5, zorder=4)
    # 라벨은 반드시 제 점에 붙어 읽혀야 한다. 라벨 한 줄이 0.8과 0.9 사이 간격보다 넓으므로
    # 두 라벨은 위아래로 갈라 놓고 가느다란 지시선으로 각자의 점에 묶는다.
    # 0.5와 0.7은 곡선 옆 빈 자리(0.5는 우상단, 0.7은 좌하단)에 데이터 좌표로 두고 역시 지시선으로 묶는다.
    leader = dict(arrowstyle="-", color=MUTED, lw=.8, shrinkA=1, shrinkB=4)
    places = {0.3: dict(xytext=(8, 2), textcoords="offset points", ha="left", arrowprops=None),
              0.5: dict(xytext=(.545, .56), textcoords="data", ha="left", va="center",
                        arrowprops=leader),
              0.7: dict(xytext=(.65, .06), textcoords="data", ha="right", va="center",
                        arrowprops=leader),
              0.8: dict(xytext=(0, -18), textcoords="offset points", ha="center",
                        arrowprops=leader),
              0.9: dict(xytext=(0, 14), textcoords="offset points", ha="center",
                        arrowprops=leader)}
    for r in trade.itertuples(index=False):
        cost.annotate(f"{r.candidates:,}개 · 골격 {r.scaffolds:,}",
                      xy=(r.bbb_threshold, r.activity_given_up_pIC50),
                      fontsize=7.5, color=MUTED, zorder=6, **places[r.bbb_threshold])
    pick = trade[trade.bbb_threshold.eq(.8)].iloc[0]
    cost.scatter([pick.bbb_threshold], [pick.activity_given_up_pIC50], s=95, marker="o",
                 facecolor="none", edgecolor=AMBER, linewidth=1.6, zorder=5)
    cost.set_xlim(.25, 1.05)
    cost.set_ylim(-.30, 1.22)
    cost.set_xticks([.3, .5, .7, .8, .9])
    cost.set_yticks([0, .25, .50, .75, 1.00])
    cost.set_xlabel("뇌 노출 문턱 (이 값 미만만 남김)", fontsize=8.6, labelpad=5)
    cost.set_ylabel("내주는 활성 (pIC$_{50}$)", fontsize=8.6)
    cost.yaxis.set_label_coords(-.135, .5)

    # 오른쪽 패널의 설명 한 줄은 패널 폭보다 길다. 제목 아래 전체 폭에 두고 색으로 원과 묶는다.
    fig.text(.020, .790,
             f"오른쪽 주황 원 — BBB<0.8 에서 내주는 활성 {pick.activity_given_up_pIC50:.3f}"
             f" = 시험 MAE의 {pick.activity_given_up_pIC50 / TEST_MAE * 100:.0f}%"
             f" · 예측구간 폭의 {pick.activity_given_up_pIC50 / INTERVAL_WIDTH * 100:.0f}%",
             fontsize=8, color=AMBER, weight="bold", va="top")

    for ax in (dist, cost):
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
        ax.spines["left"].set_color(RULE)
        ax.spines["bottom"].set_color(RULE)
        ax.tick_params(colors=MUTED, labelsize=7.5)

    fig.text(.020, .140,
             "선언된 사후 축이다. 기존 선별의 후보 순위를 바꾸지 않는다.\n"
             "BBB_Martins는 분류 모델 예측이며 실측 뇌·혈장 비가 아니다.",
             fontsize=7.5, color=MUTED, va="top", linespacing=1.45)
    for suffix in ("png", "pdf"):
        fig.savefig(HERE / f"brain_exposure.{suffix}", dpi=200)
    print(f"저장: {HERE / 'brain_exposure.png'}")


if __name__ == "__main__":
    main()
