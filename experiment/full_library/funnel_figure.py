"""Draw the ChEMBL 37 GlyT1 screening flow from the verified selection counts."""

import argparse
import csv
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle


HERE = Path(__file__).resolve().parent
SELECTION = HERE / "selection"
OUTPUT = HERE / "figures"
INK = "#203041"
BLUE = "#315E8C"
TEAL = "#00796E"
MUTED = "#4D6371"
RULE = "#D2DDDF"


def korean_font():
    installed = {font.name for font in font_manager.fontManager.ttflist}
    for name in ("Malgun Gothic", "Noto Sans CJK KR", "Noto Sans KR", "NanumGothic", "Apple SD Gothic Neo"):
        if name in installed:
            return name
    raise RuntimeError("A Korean font such as Noto Sans CJK KR is required to render this figure.")


def load_figure_data():
    with (SELECTION / "screening_funnel.csv").open(encoding="utf-8-sig", newline="") as handle:
        rows = sorted(csv.DictReader(handle), key=lambda row: int(row["order"]))
    with (SELECTION / "representatives.csv").open(encoding="utf-8-sig", newline="") as handle:
        candidates = sorted(csv.DictReader(handle), key=lambda row: int(row["rank"]))
    limits = json.loads((HERE.parent / "screening/protocol.json").read_text(encoding="utf-8"))
    labels = {
        "all_release_ids": "ChEMBL 37 전체 등록",
        "with_canonical_smiles": "구조식(SMILES) 보유",
        "both_models_scored": "RF·Chemprop 예측 완료",
        "external_after_reference_and_known_GlyT1": "비토퍼틴·GlyT1 기측정 구조 제외",
        "eligible_chemical_scope": "원소·중원자 수 조건 통과",
        "unique_external_parents": "모분자 연결성 기준 중복 제거",
        "predicted_activity": f"RF 예측 pIC$_{{50}}$ ≥ {limits['min_predicted_pIC50']:g}",
        "bitopertin_dissimilarity": f"비토퍼틴과 다른 골격·유사도 ≤ {limits['max_bitopertin_similarity']:.2f}",
        "nearest_train_support": f"최근접 학습 구조 유사도 ≥ {limits['min_nearest_train_similarity']:.2f}",
        "physicochemical": "분자량·지용성·극성·용해도 통과",
        "scaffold_representative": "골격마다 상위 1개 선발",
        "top_representatives": "골격 대표 중 최종 후보 선발",
    }
    if [row["stage"] for row in rows] != list(labels):
        raise ValueError("The funnel stages or their order differ from the selection rules.")
    if len(candidates) != int(rows[-1]["count"]) or len({r["scaffold"] for r in candidates}) != len(candidates):
        raise ValueError("The representatives differ from the final count or share a scaffold.")
    return rows, labels, candidates


def draw(data=None, output=OUTPUT, *, labeled_w13=False, footnotes=()):
    rows, labels, candidates = load_figure_data() if data is None else data
    counts = [int(row["count"]) for row in rows]
    scaffolds = [int(row["scaffold_groups"]) if row["scaffold_groups"] else None for row in rows]
    unit_labels = {"molecule_id": "ID", "unique_parent": "모분자", "scaffold_group": "골격"}
    title = ("ChEMBL 37 전수 탐색과 GlyT1 활성 우선 후보 선발" if labeled_w13
             else "ChEMBL 37 전수 탐색에서 GlyT1 후보 선발까지")
    plt.rcParams.update({"font.family": korean_font(), "text.color": INK, "pdf.fonttype": 42})
    fig, ax = plt.subplots(figsize=(9.5, 8.0))
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    left, right = 0.030, 0.968
    plot_left, plot_right = 0.330, 0.585
    count_col, unit_col = 0.700, 0.716
    drop_col = 0.830
    first_y, last_y = 0.800, 0.300
    gap = (first_y - last_y) / (len(rows) - 1)
    heights = [first_y - i * gap for i in range(len(rows))]

    def label(x, y, value, size, color=INK, weight="normal", align="left"):
        return ax.text(x, y, value, fontsize=size, color=color, fontweight=weight,
                       ha=align, va="center", zorder=5)

    x_span = math.ceil(math.log10(max(counts)) * 2) / 2

    def scale(value):
        return plot_left + (plot_right - plot_left) * math.log10(value) / x_span

    label(left, 0.957, title, 20, weight="bold")
    by_stage = {row["stage"]: row for row in rows}
    scored = int(by_stage["both_models_scored"]["scaffold_groups"])
    qualified = by_stage["physicochemical"]
    label(left, 0.906, f"점수화한 분자의 골격은 {scored:,}개다. 통과 골격 "
          f"{int(qualified['scaffold_groups']):,}개 중 {int(qualified['scaffold_groups_absent_from_train']):,}개는 학습 세트에 없었다.",
          12.4, MUTED)
    header_y = 0.858
    label(left, header_y, "선별 단계", 11.1, weight="bold")
    label((plot_left + plot_right) / 2, header_y, "잔여 규모 · 로그 눈금", 10.3, MUTED, align="center")
    label(count_col, header_y, "잔여 수", 11.1, BLUE, "bold", "right")
    label(unit_col, header_y, "단위", 10.5, MUTED)
    label(drop_col, header_y, "제거율", 10.6, MUTED, "bold", "right")
    label(right, header_y, "고유 골격 수", 11.1, TEAL, "bold", "right")
    ax.scatter(count_col - 0.062, header_y, s=13, color=BLUE)
    ax.scatter(right - 0.118, header_y, s=34, marker="s", facecolor="white", edgecolor=TEAL, linewidth=1.1)
    ax.plot([left, right], [0.833] * 2, color=RULE, linewidth=0.9)

    ax.add_patch(Rectangle((left - 0.009, last_y - gap * 0.48),
                           right - left + 0.019, gap * 0.96,
                           facecolor="#EAF3F1", edgecolor="none", zorder=0))
    for i in (5, 10):
        y = heights[i] + gap / 2
        ax.plot([left, right], [y] * 2, color=RULE, linewidth=0.7, zorder=0)
    for tick, text in ((1, "1"), (100, "100"), (10000, "1만"), (1000000, "100만")):
        x = scale(tick)
        ax.plot([x, x], [last_y - gap * 0.42, first_y + gap * 0.42],
                color=RULE, linewidth=0.65, linestyle=(0, (2, 3)), zorder=1)
        label(x, 0.258, text, 8.9, MUTED, align="center")

    ax.plot([scale(n) for n in counts], heights, color=BLUE, linewidth=1.4, zorder=2)
    ax.plot([scale(n) if n is not None else math.nan for n in scaffolds], heights,
            color=TEAL, linewidth=1.15, linestyle=(0, (3, 2)), zorder=2)
    for i, (row, count, scaffold, y) in enumerate(zip(rows, counts, scaffolds, heights)):
        weight = "bold" if i in (0, len(rows) - 1) else "normal"
        label(left, y, labels[row["stage"]], 11.4, weight=weight)
        label(count_col, y, f"{count:,}", 11.7, BLUE, weight, "right")
        label(unit_col, y, unit_labels[row["unit"]], 10.2, MUTED)
        if i == 0:
            label(drop_col, y, "—", 10.6, MUTED, align="right")
        else:
            removed = counts[i - 1] - count
            share = removed / counts[i - 1]
            text = "0 (없음)" if removed == 0 else (
                "<0.01%" if share < 0.0001 else f"{share * 100:.2f}%")
            label(drop_col, y, text, 10.6, MUTED if removed == 0 else INK, weight, "right")
        label(right, y, "—" if scaffold is None else f"{scaffold:,}", 11.7, TEAL, weight, "right")
        if scaffold is not None:
            ax.scatter(scale(scaffold), y, s=34, marker="s", facecolor="white",
                       edgecolor=TEAL, linewidth=1.1, zorder=3)
        ax.scatter(scale(count), y, s=13, color=BLUE, zorder=4)

    caption = "활성 우선 세 후보" if labeled_w13 or "ro5_pass" in by_stage else "최종 후보"
    label(left, 0.215, caption, 11.6, weight="bold")
    label(left + 0.012 * len(caption) + 0.030, 0.215,
          "   ·   ".join(row["molecule_id"] for row in candidates), 12.2, weight="bold")
    notes = ["단계별 수는 이 적용 순서에서의 값이다. 순서를 바꾸면 각 단계에 귀속되는 수가 달라지고 "
             "통과 집합은 같다.",
             "모분자는 입체화학·동위원소를 구분하지 않는 연결성으로 묶었고, 무고리 분자는 하나의 "
             "Murcko 골격 그룹에 포함했다.",
             "—는 구조식 누락 또는 처리 실패로 해당 단계 전체의 골격 수를 확정할 수 없음을 뜻한다."]
    notes.extend(footnotes)
    for offset, note in enumerate(notes):
        label(left, 0.168 - offset * 0.032, note, 9.4, MUTED)
    output.mkdir(exist_ok=True)
    target = output / ("screening_funnel_labeled" if labeled_w13 else "screening_funnel")
    fig.savefig(target.with_suffix(".png"), dpi=300, facecolor="white")
    if not labeled_w13:
        fig.savefig(target.with_suffix(".pdf"), facecolor="white",
                    metadata={"Title": title, "CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--labeled-w13", action="store_true",
                        help="Draw the activity-first report panel from the saved W13 funnel and rankings")
    if parser.parse_args().labeled_w13:
        folder = HERE.parent / "scaffold_quota"
        _, labels, _ = load_figure_data()
        with (folder / "screening_funnel.csv").open(encoding="utf-8-sig", newline="") as handle:
            rows = sorted(csv.DictReader(handle), key=lambda row: int(row["order"]))
        with (folder / "representatives.csv").open(encoding="utf-8-sig", newline="") as handle:
            candidates = sorted((r for r in csv.DictReader(handle) if r["scenario"] == "ro5_cap3"),
                                key=lambda r: int(r["panel_rank"]))
        if (rows[-1]["stage"] != "top_representatives" or
                len(candidates) != int(rows[-1]["count"]) or
                [int(r["panel_rank"]) for r in candidates] != [1, 2, 3]):
            raise ValueError("W13 activity-first rankings do not match the final funnel stage.")
        labels.update(ro5_pass="Lipinski 위반 1개 이하",
                      ro5_cap3="활성 우선 · 골격당 최대 3개 보존",
                      top_representatives="활성 우선 세 후보 선발")
        draw((rows, labels, candidates), output=folder, labeled_w13=True)
    else:
        draw()
