"""Render the screening losses and the distinct 8WFJ docking cohorts from audited data."""

import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP / "full_library"))
from funnel_figure import BLUE, INK, MUTED, RULE, TEAL, korean_font


def read_csv(path):
    with (EXP / path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def read_json(path):
    return json.loads((EXP / path).read_text(encoding="utf-8"))


def draw():
    screen = read_json("screening/protocol.json")
    stages = {r["stage"]: r for r in read_csv("scaffold_quota/screening_funnel.csv")}
    stage_labels = {
        "all_release_ids": "ChEMBL 37 등록",
        "with_canonical_smiles": "정규 SMILES 보유",
        "both_models_scored": "RF·Chemprop 점수 산출",
        "external_after_reference_and_known_GlyT1": "기준 약물·GlyT1 기측정 구조 제외",
        "eligible_chemical_scope": "원소·중원자 수 조건 충족",
        "unique_external_parents": "모분자 연결성 중복 제거",
        "predicted_activity": f"RF 예측 pIC$_{{50}}$ ≥ {screen['min_predicted_pIC50']:g}",
        "bitopertin_dissimilarity": f"비토퍼틴과 다른 골격·유사도 ≤ {screen['max_bitopertin_similarity']:.2f}",
        "nearest_train_support": f"최근접 학습 분자 유사도 ≥ {screen['min_nearest_train_similarity']:.2f}",
        "physicochemical": "분자량·logP·극성표면적·용해도 통과",
        "ro5_pass": "Lipinski 규칙 통과",
    }
    qualified = int(stages["ro5_pass"]["count"])
    fixed = next(r for r in read_csv("selection_audit/admet_scenario_counts.csv") if r["scenario"] == "fixed")
    band = read_csv("docking_8wfj_67/ranking.csv")
    pilot = sum(bool(r["week1_positions"]) for r in band)
    expanded = read_csv("docking_8wfj_expanded/ranking.csv")
    rank_panel = read_csv("docking_8wfj_rank_sensitivity/candidate_scores.csv")
    fixed_panel = read_csv("docking_8wfj_admet_finalists/candidate_scores.csv")
    disagree = read_csv("docking_8wfj_disagreement/candidate_scores.csv")
    replay = read_json("docking_8wfj_disagreement/summary.json")["selection_replay"]
    band_rules = read_json("week1_diversity/summary.json")["primary_band"]
    first = next(r for r in read_csv("docking_selection_design/coverage.csv") if r["policy"] == "original_67")
    replacement = read_json("docking_8wfj_expanded/backup_proposal.json")
    realized = replacement["proposed_panel"]

    def ids(rows):
        return {r["molecule_id"] for r in rows}

    if not ids(band) <= ids(expanded) or ids(fixed_panel) != ids([r for r in rank_panel if r["run_source"] == "previous_fixed_RF"]):
        raise ValueError("Docking subset membership differs from the reported expansion.")
    combined = expanded + rank_panel + disagree
    if len(combined) != len(ids(combined)):
        raise ValueError("The three docking cohorts must have distinct candidate IDs.")
    if (int(fixed["qualified_parents"]) != qualified or len(expanded) != realized["panel"]
            or replacement["backup_id"] not in ids(expanded) or replacement["unusable_id"] in ids(expanded)
            or int(first["undocked_parents"]) != qualified - len(band)
            or realized["unselected"] != qualified - len(expanded)):
        raise ValueError("The docking panel or the denominators for coverage have changed.")
    scaffolds = len({r["scaffold"] for r in combined})
    if scaffolds != replay["scaffolds_in_union"]:
        raise ValueError("Measured docking scaffolds disagree with the selection replay.")

    width, height = 174, 171
    plt.rcParams.update({"font.family": korean_font(), "text.color": INK})
    fig = plt.figure(figsize=(width / 25.4, height / 25.4), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
    ax.axis("off")

    def label(x, y, text, size=9.8, color=INK, weight="normal", ha="left"):
        ax.text(x, y, text, fontsize=size, color=color, fontweight=weight, ha=ha, va="center")

    label(2, 5, "A    ChEMBL 전수에서 도킹 후보군까지", 13, weight="bold")
    label(3, 15, "선별 기준", weight="bold")
    label(96, 15, "잔여 수", weight="bold", ha="right")
    label(129, 15, "감소 수", weight="bold", ha="right")
    label(151, 15, "직전 대비 감소율", 9.1, weight="bold", ha="center")
    ax.hlines(19, 2, 172, linewidth=0.9, color=INK)
    prior = None
    for i, (key, title) in enumerate(stage_labels.items()):
        current = stages[key]
        y = 23.8 + i * 5.9
        count = int(current["count"])
        unit = {"molecule_id": "ID", "unique_parent": "모분자"}[current["unit"]]
        emphasis = key == "nearest_train_support"
        if emphasis:
            ax.add_patch(Rectangle((2, y - 2.8), 170, 5.6, color="#E6F2EF", linewidth=0))
        style = "bold" if emphasis else "normal"
        label(3, y, title, 9.5, weight=style)
        label(96, y, f"{count:,}", 9.7, weight=style, ha="right")
        label(98, y, unit, 8.5, MUTED)
        if prior is not None:
            removed = prior - count
            rate = removed / prior
            label(129, y, f"{removed:,}", 9.7, weight=style, ha="right")
            ax.add_patch(Rectangle((133, y - 0.7), 21, 1.4, color=RULE, linewidth=0))
            ax.add_patch(Rectangle((133, y - 0.7), 21 * rate, 1.4,
                                   color=TEAL if emphasis else BLUE, linewidth=0))
            percent = "<0.01%" if 0 < rate < 0.0001 else f"{rate:.2%}"
            label(172, y, percent, 9.1, weight=style, ha="right")
        prior = count
    ax.hlines(87, 2, 172, linewidth=0.8, color=RULE)
    label(3, 92, "중복 제거 행은 여러 ChEMBL ID를 같은 모분자로 합친 수를 포함한다.", 9.2, MUTED)

    label(2, 103, "B    8WFJ에 도킹한 후보를 고른 세 가지 이유", 13, weight="bold")
    label(3, 112, "선정 목적", weight="bold")
    label(35, 112, "후보를 고른 과정", weight="bold")
    label(171, 112, "도킹 수", weight="bold", ha="right")
    ax.hlines(116, 2, 172, linewidth=0.9, color=INK)
    band_coverage = float(first["coverage_pct_undocked_t0_5"])
    expanded_coverage = realized["percent_covered_unselected"]
    gained = len(expanded) - len(band)
    raw_lines = [
        ("구조 대표성", f"초기 {pilot}개 포함, RF 1위 예측 IC$_{{50}}$의 {band_rules['max_predicted_ic50_fold']:g}배 이내 {len(band)}개",
         f"새 골격에서 {gained}개 추가 · 미선정 분자 대표율 {band_coverage:.2f}% → {expanded_coverage:.2f}%", len(expanded)),
        ("선발 민감도", f"고정 ADMET {int(fixed['admet_pass']):,}개 → 골격당 최대 3개 적용 후 {int(fixed['after_scaffold_cap']):,}개",
         f"RF 상위 {len(fixed_panel)}개와 문턱·모델을 달리한 후보 {len(rank_panel) - len(fixed_panel)}개", len(rank_panel)),
        ("모델 간 불일치", f"두 모델 적격 {replay['both_models_eligible']:,}개 → 고정 ADMET {replay['fixed_admet_pass']:,}개",
         f"기존 도킹 제외 후 {replay['undocked']:,}개 중 순위 차이가 큰 골격별 대표", len(disagree)),
    ]
    for i, (purpose, route, detail, n) in enumerate(raw_lines):
        y = 120.5 + i * 12.4
        label(3, y, purpose, 9.7, weight="bold")
        label(35, y, route, 9.4)
        label(35, y + 5.2, detail, 9.2, MUTED)
        label(171, y + 2.1, f"{n:,}", 12, color=TEAL, weight="bold", ha="right")
    ax.hlines(154.8, 2, 172, linewidth=0.8, color=RULE)
    label(3, 160.1, f"중복 없는 도킹 후보 {len(combined):,}개   ·   고유 Murcko 골격 {scaffolds:,}개",
          10.8, color=TEAL, weight="bold")
    label(3, 166.6, f"대표율은 미선정 분자 중 패널과의 최대 Tanimoto가 {replacement['threshold']:.2f} 이상인 비율이다.", 9.2, MUTED)
    fig.savefig(HERE / "screening_docking_path.png", dpi=320, metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    draw()
