"""Plot completed 8WFJ scores beside the four RF-gated finalist lists."""

import csv
import hashlib
import json
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "full_library"))
from funnel_figure import INK, MUTED, RULE, TEAL, korean_font

RULES = (("fixed", "RF"), ("median", "RF"), ("fixed", "Chemprop"), ("median", "Chemprop"))


def read_evidence():
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    if (summary["status"], summary["receptor"], summary["new_ligands"], summary["reused_ligands"]) != (
            "complete", "8WFJ", 7, 3):
        raise ValueError("Expected the completed seven new and three previously docked 8WFJ finalists.")
    def checked_rows(name, key):
        content = (HERE / name).read_bytes()
        if hashlib.sha256(content).hexdigest() != summary[key]:
            raise ValueError(f"Figure input differs from the completed summary: {name}")
        return list(csv.DictReader(content.decode("utf-8-sig").splitlines()))

    members = checked_rows("membership.csv", "membership_sha256")
    rows = checked_rows("candidate_scores.csv", "candidate_scores_sha256")
    by_id = {row["molecule_id"]: row for row in rows}
    if len(rows) != 10 or len(by_id) != 10 or {r["molecule_id"] for r in members} != set(by_id):
        raise ValueError("Expected ten unique, scored candidates matching the frozen membership.")
    order = []
    ranks = {}
    for gate, model in RULES:
        group = sorted((r for r in members if (r["admet_rule"], r["ranking_model"]) == (gate, model)),
                       key=lambda r: int(r["rank"]))
        if [int(r["rank"]) for r in group] != [1, 2, 3] or len({r["molecule_id"] for r in group}) != 3:
            raise ValueError(f"Invalid top-three membership in {gate} / {model}")
        ranks[gate, model] = {r["molecule_id"]: int(r["rank"]) for r in group}
        for mid in ranks[gate, model]:
            if mid not in order:
                order.append(mid)
        for mid, row in by_id.items():
            raw = row[f"{gate}_{model}_rank"]
            score_rank = float(raw) if raw else math.inf
            expected = ranks[gate, model].get(mid)
            if ((expected is not None and (score_rank != expected or row[f"{gate}_failed_endpoints"]))
                    or (expected is None and score_rank <= 3)):
                raise ValueError(f"Selection rank or ADMET eligibility differs for {mid} / {gate} / {model}")
    affinities = [float(by_id[mid]["CNNaffinity"]) for mid in order]
    if len(members) != 12 or not all(math.isfinite(value) for value in affinities):
        raise ValueError("All four lists and one finite representative-pose score per candidate are required.")
    return summary, by_id, order, ranks, affinities


def main():
    summary, candidates, order, ranks, affinities = read_evidence()
    plt.rcParams.update({"font.family": korean_font(), "font.size": 10, "axes.unicode_minus": False})
    fig = plt.figure(figsize=(8.25, 5.3), facecolor="white")
    grid = fig.add_gridspec(1, 2, left=.215, right=.963, top=.73, bottom=.19,
                            width_ratios=[1.2, 1.08], wspace=.18)
    matrix = fig.add_subplot(grid[0, 0])
    score = fig.add_subplot(grid[0, 1], sharey=matrix)
    for ax in (matrix, score):
        ax.set_ylim(len(order) - .5, -.5)
        ax.spines[:].set_visible(False)
        ax.tick_params(axis="both", length=0, colors=INK)
        for y in range(len(order) + 1):
            ax.axhline(y - .5, color=RULE, linewidth=.55, zorder=0)

    fig.text(.036, .934, "선발 조건별 상위 후보와 GlyT1 도킹 점수", fontsize=16, weight="bold", color=INK)
    fig.text(.036, .875, "RF로 활성을 선별한 동일 후보군에서 ADMET 기준과 최종 정렬 모델을 바꿔 비교했다.",
             fontsize=10, color=MUTED)
    matrix.set_xlim(-.5, 3.5)
    matrix.set_yticks(range(len(order)), order, fontsize=10.5)
    matrix.tick_params(axis="y", pad=7)
    matrix.set_xticks(range(4), ["고정 기준", "중앙값", "고정 기준", "중앙값"], fontsize=9.2)
    matrix.xaxis.tick_top()
    matrix.tick_params(axis="x", pad=5)
    for x, label in ((.25, "RF 최종 순위"), (.75, "Chemprop 최종 순위")):
        matrix.text(x, 1.137, label, transform=matrix.transAxes, ha="center", fontsize=11, weight="bold", color=INK)
    matrix.axvline(1.5, color=RULE, linewidth=1)
    for y, mid in enumerate(order):
        for x, (gate, model) in enumerate(RULES):
            value = ranks[gate, model].get(mid)
            if value is not None:
                matrix.add_patch(Rectangle((x-.48, y-.47), .96, .94, facecolor="#DBEFEA", edgecolor="none"))
                matrix.text(x, y, str(value), ha="center", va="center", color=TEAL, fontsize=12, weight="bold")
            else:
                failed = bool(candidates[mid][f"{gate}_failed_endpoints"])
                matrix.text(x, y, "×" if failed else "–", ha="center", va="center",
                            color="#874D39" if failed else "#637582", fontsize=10)

    score.text(0, 1.137, "8WFJ 대표 자세", transform=score.transAxes, color=INK, fontsize=11, weight="bold")
    score.text(0, 1.033, "CNNscore 1위 자세의 CNNaffinity", transform=score.transAxes, color=MUTED, fontsize=9.2)
    score.tick_params(axis="y", labelleft=False)
    low, high = min(affinities), max(affinities)
    spread = max(high - low, .2)
    score.set_xlim(low - .09 * spread, high + .32 * spread)
    score.xaxis.set_major_locator(MaxNLocator(nbins=4))
    score.grid(axis="x", color=RULE, linewidth=.6)
    score.scatter(affinities, range(len(order)), s=31, color=TEAL, zorder=3)
    for y, value in enumerate(affinities):
        score.annotate(f"{value:.3f}", (value, y), xytext=(6, 0), textcoords="offset points",
                       ha="left", va="center", color=INK, fontsize=9.4)
    score.tick_params(axis="x", labelsize=8.8, pad=4)
    fig.text(.036, .095, "1–3  선발 순위      –  ADMET 통과 후 상위 3위 밖      ×  ADMET 기준 미통과",
             fontsize=9.2, color=INK)
    auc = summary["functional_reference_AUROC"]
    fig.text(.036, .043, f"강·약 활성 대조군 4개의 도킹 AUROC는 {auc:.2f}였다. 억제 활성의 우열은 실험으로 확인해야 한다.",
             fontsize=9.2, color=MUTED)
    tmp = HERE / "candidate_comparison.png.tmp"
    fig.savefig(tmp, format="png", dpi=280, facecolor="white", metadata={"Software": "Matplotlib"})
    plt.close(fig)
    tmp.replace(HERE / "candidate_comparison.png")


if __name__ == "__main__":
    main()
