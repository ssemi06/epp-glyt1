"""Plot individual geometric measurements in the order supplied before docking."""

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from full_library.funnel_figure import BLUE, INK, MUTED, RULE, TEAL, korean_font
from docking_8wfj_expanded.summarize import digest


def main():
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    if summary["status"] not in {"complete", "complete_with_unassessable"}:
        raise ValueError("Only the finished cohort can be plotted.")
    for name, key in (("decision_protocol.json", "decision_sha256"), ("candidate_scores.csv", "candidate_scores_sha256")):
        if digest(HERE / name) != summary[key]:
            raise ValueError(f"Changed figure input: {name}")
    rules = json.loads((HERE / "decision_protocol.json").read_text(encoding="utf-8"))["pocket_rule"]
    rows = pd.read_csv(HERE / "candidate_scores.csv")
    known = rows[rows.outcome.isin(["meets", "misses"])]
    groups = {g["group"]: g for g in summary["groups"]}
    if rows.csv_position.tolist() != list(range(1, groups["all"]["planned"] + 1)):
        raise ValueError("Group denominator or CSV row order is inconsistent.")
    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 10})
    fig, (shared, distance) = plt.subplots(2, 1, sharex=True, figsize=(8.7, 5.6))
    fig.subplots_adjust(left=.12, right=.965, top=.78, bottom=.19, hspace=.25)
    fig.text(.045, .94, "GlyT1 결합 부위에서의 후보별 대표 자세", fontsize=16, weight="bold")
    for model, marker, color in (("RF", "o", BLUE), ("Chemprop", "^", TEAL)):
        group = known.loc[known.model_ranking_higher.eq(model)]
        for ax, key in ((shared, "shared_native_residues"), (distance, "closest_protein_ligand_heavy_A")):
            if not group.empty:
                ax.scatter(group.csv_position, group[key], marker=marker, s=35, c=color, zorder=3)
    shared.set_ylabel("실험 구조와 공유한\n접촉 잔기 수")
    shared.set_ylim(-.5, rules["native_contact_residues_expected"] + .8)
    shared.set_yticks([0, 5, rules["min_shared_native_residues"], 13, rules["native_contact_residues_expected"]])
    shared.axhline(rules["min_shared_native_residues"], ls="--", lw=1.1, color=MUTED, zorder=2)
    cut = rules["min_protein_ligand_heavy_distance_A"]
    distance.set_ylabel("단백질·리간드 간\n최단 거리 (Å)")
    distance.axhline(cut, ls="--", lw=1.1, color=MUTED, zorder=2)
    distance.set_ylim(bottom=min(1.7, known.closest_protein_ligand_heavy_A.min() - .1) if not known.empty else 1.7,
                      top=max(3.4, known.closest_protein_ligand_heavy_A.max() + .1) if not known.empty else 3.4)
    distance.set_xlabel("원본 후보표의 행 번호")
    distance.set_xticks([1, 5, 10, 15, 20, 25, 30, 35, 40])
    distance.set_xlim(.2, len(rows) + .8)
    for ax in (shared, distance):
        ax.grid(axis="y", color=RULE, linewidth=.55)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color(RULE)
        ax.tick_params(axis="both", length=3, color=RULE, labelsize=9)
    markers = [Line2D([], [], linestyle="none", marker=m, color=c, label=f"{k} 순위가 높은 후보")
               for k,m,c in (("RF","o",BLUE), ("Chemprop","^",TEAL))]
    markers.append(Line2D([], [], ls="--", lw=1.1, color=MUTED, label="충족 하한"))
    fig.legend(handles=markers, loc="upper left", bbox_to_anchor=(.036, .902), ncol=3,
               frameon=False, columnspacing=1.6, handlelength=1.6)
    group_line = "     ".join(f"{title} {groups[group]['meets']}/{groups[group]['planned']}개"
                               for title,group in (("전체","all"), ("RF","RF"), ("Chemprop","Chemprop")))
    fig.text(.045, .093, f"세 기하 기준 충족     {group_line}", fontsize=10, weight="bold")
    box_misses = int(known.max_box_overrun_A.gt(rules["max_box_overrun_A"]).sum()) if not known.empty else 0
    fig.text(.045, .045, f"대표 자세의 상자 이탈 > {rules['max_box_overrun_A']:.2f} Å    {box_misses}개"
             f"      판정 불가    {groups['all']['unassessable']}개", color=MUTED, fontsize=9)
    tmp = HERE / "pocket_geometry.png.tmp"
    fig.savefig(tmp, dpi=280, format="png", facecolor="white", metadata={"Software": "Matplotlib"})
    plt.close(fig)
    tmp.replace(HERE / "pocket_geometry.png")


if __name__ == "__main__":
    main()
