"""Draw the common ChEMBL screen and its two selection paths at A4 print width."""

import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parent
sys.path.insert(0, str(EXPERIMENT / "full_library"))
from funnel_figure import INK, MUTED, RULE, TEAL, korean_font


def indexed_rows(path, key):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return {row[key]: row for row in csv.DictReader(stream)}


def main():
    source = EXPERIMENT / "scaffold_quota"
    stages = indexed_rows(source / "screening_funnel.csv", "stage")
    cap = indexed_rows(source / "counts.csv", "scenario")["ro5_cap3"]
    fixed = indexed_rows(HERE / "admet_scenario_counts.csv", "scenario")["fixed"]
    rule = json.loads((EXPERIMENT / "screening/protocol.json").read_text(encoding="utf-8"))
    gate = json.loads((HERE / "admet_gate.json").read_text(encoding="utf-8"))
    common = int(stages["ro5_pass"]["count"])
    if not common == int(cap["input_parents"]) == int(fixed["qualified_parents"]) == gate["input_parents"]:
        raise ValueError("The two branches do not share the recorded input population.")
    if int(cap["retained_parents"]) != int(stages["ro5_cap3"]["count"]) or int(fixed["admet_pass"]) != gate["passed_all"]:
        raise ValueError("The branch populations disagree with the audit.")

    width, height = 174, 132
    plt.rcParams.update({"font.family": korean_font(), "text.color": INK})
    fig = plt.figure(figsize=(width / 25.4, height / 25.4), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(150, 0))
    ax.axis("off")

    def label(x, y, text, size=10.4, color=INK, weight="normal", align="left"):
        ax.text(x, y, text, fontsize=size, color=color, weight=weight, ha=align, va="center")

    label(1, 4.5, "ChEMBL 37 공통 선별", size=12.8, weight="bold")
    label(1, 14, "화합물 범위와 기준", size=9.8, weight="bold")
    label(122, 14, "잔존 수", size=9.8, weight="bold", align="right")
    label(172, 14, "고유 Murcko 골격", size=9.8, color=TEAL, weight="bold", align="right")
    ax.hlines(18, 1, 173, color=INK, linewidth=0.8)

    rows = [
        ("all_release_ids", "전체 등록 화합물"),
        ("with_canonical_smiles", "구조식(canonical SMILES) 보유"),
        ("both_models_scored", "RF·Chemprop 점수 모두 산출"),
        ("unique_external_parents", "기측정 분자·중복 등 제외"),
        ("bitopertin_dissimilarity", "예측 활성·기준 약물 비유사성 통과"),
        ("nearest_train_support", f"학습 분자와 최근접 Tanimoto ≥ {rule['min_nearest_train_similarity']:.2f}"),
        ("ro5_pass", "물성·Lipinski 통과   ·   두 선발의 출발점"),
    ]
    for i, (stage, title) in enumerate(rows):
        row = stages[stage]
        y = 22.4 + 7.5 * i
        common_row = stage == "ro5_pass"
        if common_row:
            ax.add_patch(Rectangle((1, y - 3.35), 172, 6.7, color="#E7F2F0", linewidth=0))
        emphasis = "bold" if common_row else "normal"
        label(2.3, y, title, weight=emphasis)
        unit = {"molecule_id": "ID", "unique_parent": "모분자"}[row["unit"]]
        label(122, y, f"{int(row['count']):,} {unit}", weight=emphasis, align="right")
        scaffolds = row["scaffold_groups"]
        label(172, y, f"{int(scaffolds):,}" if scaffolds else "—", color=TEAL, weight=emphasis, align="right")
    ax.hlines(41, 1, 173, color=RULE, linewidth=0.7)

    left_center, right_center = 43, 131
    ax.plot([87, 87], [71, 74.5], color=MUTED, linewidth=0.9)
    ax.plot([left_center, left_center, right_center, right_center], [78, 74.5, 74.5, 78],
            color=MUTED, linewidth=0.9)
    for x, color, title in ((1, "#315E8C", "활성 우선 선발"), (89, TEAL, "고정 ADMET 선발")):
        ax.add_patch(Rectangle((x, 78), 84, 8.5, color=color, linewidth=0))
        label(x + 42, 82.2, title, size=11.3, color="white", weight="bold", align="center")
    ax.vlines(87, 89, 126.2, color=RULE, linewidth=0.7)
    limit = int(cap["cap_per_scaffold"])
    label(3, 92.6, f"골격당 최대 {limit}개 보존")
    label(3, 101.3, f"{int(cap['retained_parents']):,} 모분자 · {int(cap['retained_scaffolds']):,} 골격",
          size=11.2, color="#315E8C", weight="bold")
    label(91, 92.6, f"ADMET {len(gate['thresholds'])}개 조건 통과    {int(fixed['admet_pass']):,} 모분자")
    label(91, 101.3, f"골격당 최대 {limit}개 보존")
    label(91, 110, f"{int(fixed['after_scaffold_cap']):,} 모분자 · {int(fixed['scaffolds_retained']):,} 골격",
          size=11.2, color=TEAL, weight="bold")
    for x, color, branch, number in ((1, "#315E8C", "활성 우선", int(stages["top_representatives"]["count"])),
                                     (89, TEAL, "고정 ADMET", int(fixed["final_candidates"]))):
        ax.hlines(116.5, x, x + 84, color=RULE, linewidth=0.8)
        label(x + 2, 122.9, f"{branch} RF 상위 {number}개", size=11.2, color=color, weight="bold")

    with (EXPERIMENT / "retrospective_enrichment/metrics_operational.csv").open(encoding="utf-8-sig", newline="") as stream:
        replay = {r["method"]: r for r in csv.DictReader(stream)
                  if r["panel"] == "random" and r["cohort"] == "all" and r["budget"] == "top_1pct"}
    raw, cascade = replay["rf_score"], replay["scaffold_rf"]
    ax.hlines(129, 1, 173, color=RULE, linewidth=.8)
    label(2, 135, f"활성 우선 경로의 회수율  ·  알려진 활성 {raw['n_active']}개 + 무작위 배경 {int(raw['n_background']):,}개",
          size=10.6, weight="bold")
    label(2, 144, f"RF 상위 1% ({raw['selected']}개)에서 {raw['active_hits']}/{raw['n_active']} 회수"
          f"     |     기존 필터와 골격당 1개 선발 후  {cascade['eligible_active']}/{cascade['n_active']}개",
          size=10.3)
    fig.savefig(HERE / "screening_branches.png", dpi=320, metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    main()
