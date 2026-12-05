"""Compare the recorded activity-first and follow-up ADMET panels at A4 print size."""

import argparse
import csv
from pathlib import Path

from figure_finalists import INK, MUTED, RULE, TEAL, korean_font, plt, structure


HERE = Path(__file__).resolve().parent
BLUE = "#315E8C"
WIDTH_MM = 174
HEIGHT_MM = 89


def read_rows(path, rank_field, score_field):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = sorted(csv.DictReader(handle), key=lambda row: int(row[rank_field]))
    if [int(row[rank_field]) for row in rows] != [1, 2, 3] or len({row["molecule_id"] for row in rows}) != 3:
        raise ValueError(f"Expected three unique ranked candidates in {path.name}")
    if "scenario" in rows[0] and any(row["scenario"] != "fixed" for row in rows):
        raise ValueError(f"Expected fixed ADMET thresholds in {path.name}")
    return [(row["molecule_id"], row["smiles"], float(row[score_field])) for row in rows]


def add_structure(ax, smiles, x, y):
    pixels = structure(smiles)
    # Remove the individual drawing's white margins so even its longest molecule fills its cell.
    ys, xs = (pixels[:, :, :3].min(axis=2) < 0.97).nonzero()
    cropped = pixels[ys.min():ys.max() + 1, xs.min():xs.max() + 1]
    h, w = cropped.shape[:2]
    scale = min(52 / w, 24 / h)
    dx, dy = w * scale / 2, h * scale / 2
    ax.imshow(cropped, extent=(x - dx, x + dx, y + dy, y - dy), interpolation="antialiased")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--labeled", action="store_true",
                        help="각 후보 순위에 선발 갈래를 표시한 별도 그림을 저장한다.")
    args = parser.parse_args()
    activity = read_rows(HERE.parent / "candidate_comparison/candidates.csv", "rank", "glyt1_rf_pIC50")
    admet = read_rows(HERE / "admet_finalists.csv", "panel_rank", "predicted_pIC50")
    plt.rcParams.update({"font.family": korean_font(), "text.color": INK})
    fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, WIDTH_MM), ylim=(HEIGHT_MM, 0))
    ax.axis("off")
    panels = (("활성 우선 선발", "활성 우선", BLUE, activity),
              ("고정 ADMET 기준 적용 후", "고정 ADMET", TEAL, admet))
    for panel_index, (label, branch, color, entries) in enumerate(panels):
        top = panel_index * 45
        ax.text(1, top + 3.1, label, va="center", fontsize=10.5, color=color, weight="bold")
        ax.hlines(top + 6.3, 1, WIDTH_MM - 1, colors=color, linewidth=0.75)
        for i, (ident, smiles, score) in enumerate(entries):
            center = (i + 0.5) * WIDTH_MM / 3
            rank = f"{i + 1}위"
            if args.labeled:
                rank = f"{branch} {rank}"
            ax.text(center, top + 10.7, f"{rank}  {ident}", ha="center", va="center",
                    fontsize=8.8 if args.labeled else 9.8, weight="bold")
            add_structure(ax, smiles, center, top + 26)
            ax.text(center, top + 41, f"RF 예측 pIC$_{{50}}$  {score:.3f}", ha="center", va="center",
                    fontsize=8.8, color=MUTED)
        ax.vlines([WIDTH_MM / 3, 2 * WIDTH_MM / 3], top + 8.2, top + 43, colors=RULE, linewidth=0.5)
    output = "report_candidate_panels_labeled.png" if args.labeled else "report_candidate_panels.png"
    fig.savefig(HERE / output, dpi=320, metadata={"Software": "RDKit / Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    main()
