"""Render the structure and model evidence for the three original representatives."""
import csv
import io
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
import pymupdf
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "full_library"))
from funnel_figure import INK, MUTED, RULE, TEAL, korean_font


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def draw_structure(row, template):
    mol = Chem.MolFromSmiles(row["smiles"])
    match = dict(rdDepictor.GenerateDepictionMatching2DStructure(mol, template))
    atoms = [match[i] for i in range(template.GetNumAtoms())]
    if tuple(atoms) not in mol.GetSubstructMatches(template, uniquify=False, useChirality=True):
        raise ValueError(f"Depiction does not preserve shared motif: {row['molecule_id']}")
    bonds = [mol.GetBondBetweenAtoms(match[b.GetBeginAtomIdx()], match[b.GetEndAtomIdx()]).GetIdx()
             for b in template.GetBonds()]
    drawer = rdMolDraw2D.MolDraw2DSVG(600, 338)
    options = drawer.drawOptions()
    options.padding = .045
    options.fixedBondLength = 38
    options.bondLineWidth = 2.8
    options.fixedFontSize = 27
    options.highlightBondWidthMultiplier = 6
    options.useBWAtomPalette()
    shade = (.77, .91, .88)
    drawer.DrawMolecule(mol, highlightAtoms=atoms, highlightBonds=bonds,
                        highlightAtomColors={i: shade for i in atoms},
                        highlightBondColors={i: shade for i in bonds},
                        highlightAtomRadii={i: .25 for i in atoms})
    drawer.FinishDrawing()
    return drawer.GetDrawingText().encode("utf-8")


def render():
    rows = sorted(read_csv(HERE / "candidates.csv"), key=lambda r: int(r["rank"]))
    if len(rows) != 3 or len({row["common_motif_smiles"] for row in rows}) != 1:
        raise ValueError("Expected three representatives sharing one motif.")
    template = Chem.MolFromSmiles(rows[0]["common_motif_smiles"])
    rdDepictor.Compute2DCoords(template)
    rf_scores = [float(r["glyt1_rf_pIC50"]) for r in rows]
    test, = [r for r in read_csv(HERE.parent / "model_results/metrics.csv")
             if r["model"] == "RandomForest" and r["split"] == "test"]
    title = "사람 GlyT1 억제 후보 3개의 구조와 실험 우선순위"
    font = korean_font()
    plt.rcParams.update({"font.family": font, "pdf.fonttype": 42, "text.color": INK})
    width, height = 752, 570  # PDF points
    fig = plt.figure(figsize=(width / 72, height / 72), dpi=96, facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
    ax.axis("off")
    left, right = 25, width - 25
    label_width = 154
    cell_width = (right - left - label_width) / 3
    centers = [left + label_width + cell_width * (i + .5) for i in range(3)]

    def text(x, y, value, size=11.5, color=INK, weight="normal", align="left", va="center"):
        value = value.replace("pIC₅₀", r"pIC$_{50}$").replace("log₁₀", r"log$_{10}$").replace("−", r"$-$")
        ax.text(x, y, value, ha=align, va=va, fontsize=size,
                color=color, weight=weight, linespacing=1.4)

    def rule(y, color=RULE):
        ax.plot([left, right], [y, y], color=color, lw=.65)

    def wrap_reason(value, size):
        renderer = fig.canvas.get_renderer()
        prop = FontProperties(family=font, size=size)
        lines, line = [], ""
        for word in value.split():
            trial = (line + " " + word).strip()
            length = renderer.get_text_width_height_descent(trial, prop, False)[0]
            if line and length * 72 / fig.dpi > cell_width - 12:
                lines.append(line)
                line = word
            else:
                line = trial
        return "\n".join(lines + [line])

    text(left, 27, title, 21, weight="bold")
    text(left, 52, f"세 후보 간 RF 예측 차이는 최대 {max(rf_scores)-min(rf_scores):.2f} pIC₅₀이다. "
         f"새 골격 시험 세트에서 RF의 평균절대오차는 {float(test['MAE']):.2f} pIC₅₀였다.", 11.6, MUTED)
    rule(69)
    text(left, 86, "골격별 대표 순위", 11.7, weight="bold")
    for x, row in zip(centers, rows):
        text(x, 86, f"{row['rank']}위   {row['molecule_id']}", 12, weight="bold", align="center")
    rule(100)
    text(left, 134, "구조와 치환기", 12, weight="bold")
    text(left, 159, f"청록색은 공통 부분구조\n(중원자 {template.GetNumHeavyAtoms()}개)", 10.4, TEAL)
    for x, row in zip(centers, rows):
        text(x, 213, row["structure_feature_ko"], 10.4, align="center")
    rule(228)
    activity = [
        (245, "GlyT1 pIC₅₀ · RF", "glyt1_rf_pIC50", ".2f"),
        (266, "GlyT1 pIC₅₀ · Chemprop", "glyt1_chemprop_pIC50", ".2f"),
        (287, "GlyT2 pIC₅₀ · RF", "glyt2_rf_pIC50", ".2f"),
        (313, "선택성 Δ · RF", "delta_rf", "+.2f"),
        (334, "선택성 Δ · Chemprop", "delta_chemprop", "+.2f"),
        (360, "수용해도 logS", "admet_aqsol_logS", ".2f"),
        (381, "hERG 차단 점수", "herg_block_score", ".3f"),
        (402, "CYP3A4 억제 점수", "cyp3a4_inhibition_score", ".3f"),
    ]
    for y, label, key, fmt in activity:
        text(left, y, label, 11.5)
        for x, row in zip(centers, rows):
            text(x, y, format(float(row[key]), fmt).replace("-", "−"),
                 12.2, align="center")
    for boundary in (301, 347, 416):
        rule(boundary)
    text(left, 435, "실험에서 확인할 점", 11.6, TEAL, "bold")
    for x, row in zip(centers, rows):
        text(x, 426, wrap_reason(row["measurement_reason_ko"], 10.7),
             10.7, align="center", va="top")
    rule(488)
    text(left, 505, "활성·선택성은 예측값이다. Δ는 표적별 단일 모델에서 계산한 GlyT1 pIC₅₀ − GlyT2 pIC₅₀이며, "
         "양수이면 GlyT1 억제가 더 강하다는 예측이다.", 10.1, MUTED)
    text(left, 526, "수용해도는 ADMET-AI의 AqSolDB 예측 log₁₀(mol/L)이다. "
         "hERG·CYP3A4는 0–1 분류 점수이며 값이 클수록 차단·억제 예측이 강하다.", 10.1, MUTED)

    buffer = io.BytesIO()
    fig.savefig(buffer, format="pdf", metadata={"Title": title, "CreationDate": None, "ModDate": None})
    plt.close(fig)
    with pymupdf.open(stream=buffer.getvalue(), filetype="pdf") as page_doc:
        page = page_doc[0]
        for x, row in zip(centers, rows):
            # Keep RDKit bonds and atom labels as paths in the PDF before rasterizing the PNG.
            with pymupdf.open(stream=draw_structure(row, template), filetype="svg") as svg:
                vector = svg.convert_to_pdf()
            with pymupdf.open(stream=vector, filetype="pdf") as molecule_doc:
                rect = pymupdf.Rect(x-cell_width/2+2, 101, x+cell_width/2-2, 203)
                page.show_pdf_page(rect, molecule_doc, 0)
        page_doc.save(HERE / "comparison.pdf", garbage=4, deflate=True, no_new_id=True)
        page.get_pixmap(dpi=300, alpha=False).save(HERE / "comparison.png")


if __name__ == "__main__":
    render()

