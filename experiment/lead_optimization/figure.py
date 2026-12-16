"""10절 그림 11 — 말초 제한을 겨냥한 Track 설계 결과를 두 패널로 그린다.

패널 A는 세 Track 생성물 3,241개를 BBB 예측(가로)과 RF 예측 pIC50(세로)에 놓고,
출발 seed 5종·BBB 0.50 기준선·RF 7.50 하한선과 함께 보인다. 엄격 기준 통과는 세
Track 모두 0/2,048이므로, 표시하는 분자는 완화 풀의 Pareto 대표 2종이다.

Track 3은 Track 1·2의 출발 결함을 피해 고른 seed(CHEMBL3717903 · CHEMBL5005384)로
같은 예산과 같은 여섯 단계를 돌린 대조 Track이며, 8WFJ 도킹은 하지 않았으므로 패널 B에 넣지 않는다.

패널 B는 Track 1·2 대표 2종의 2D 구조와 출발 seed 대비 변화, 그리고 각자의 단일
병목을 적는다.

보고서 본문 폭 174mm에 들어가는 인쇄용 그림이다. 캔버스를 본문 폭(493pt)으로 잡고
글씨 크기를 인쇄될 크기 그대로 적는다. 조판 지정이 max_height_mm 117이므로 세로를
493×117/174=331.5pt로 맞춰 배율이 1이 된다. 캔버스를 화면 크기로 잡으면 본문에서
배율이 줄어 7pt 글씨가 4pt로 인쇄된다.
"""
import io
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D
import pymupdf
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from full_library.funnel_figure import BLUE, INK, MUTED, RULE, TEAL, korean_font

ROSE = "#9B3A5C"
AMBER = "#B9632B"
PLUM = "#7B5EA7"
SAND = "#EDF1F2"
PAGE_WIDTH, PAGE_HEIGHT = 493, 331.5
BBB_GATE, ACTIVITY_GATE = 0.50, 7.50
TRACK_STYLE = {
    "track1_bitopertin": (BLUE, "Track 1 · 비토퍼틴 유래"),
    "track2_mpo": (TEAL, "Track 2 · 1차 후보 유래"),
    "track3_clean_seed": (PLUM, "Track 3 · 대조 seed"),
}
SEED_STYLE = {
    "CHEMBL1171829": (AMBER, "D", "비토퍼틴"),
    "CHEMBL4575765": (ROSE, "^", "CHEMBL4575765"),
    "CHEMBL4931612": (ROSE, "s", "CHEMBL4931612"),
    "CHEMBL3717903": (PLUM, "v", "CHEMBL3717903"),
    "CHEMBL5005384": (PLUM, "P", "CHEMBL5005384"),
}
# 범례 줄 수를 줄이려고 Track 3 seed 2종은 한 줄로 묶는다.
SEED_LEGEND = {
    "CHEMBL1171829": "seed 비토퍼틴",
    "CHEMBL4575765": "seed CHEMBL4575765",
    "CHEMBL4931612": "seed CHEMBL4931612",
    "CHEMBL3717903": "seed CHEMBL3717903 · 5005384",
    "CHEMBL5005384": None,
}
HIGHLIGHT = {"LO_T1_0640": "track1_bitopertin", "LO_T2_0813": "track2_mpo"}


def subscripted(value):
    return (value.replace("pIC₅₀", r"pIC$_{50}$").replace("Å²", r"Å$^2$")
            .replace("−", r"$-$").replace("≥", r"$\geq$").replace("≤", r"$\leq$"))


def draw_structure(smiles, highlight_smarts):
    """구조식을 SVG로 그린다. 병목이 아니라 말초 제한을 만든 극성기를 음영으로 표시한다."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"구조식을 읽을 수 없습니다: {smiles}")
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(mol)
    pattern = Chem.MolFromSmarts(highlight_smarts)
    atoms = sorted({index for group in mol.GetSubstructMatches(pattern) for index in group})
    if not atoms:
        raise ValueError(f"음영으로 표시할 극성기를 찾지 못했습니다: {highlight_smarts}")
    chosen = set(atoms)
    bonds = [b.GetIdx() for b in mol.GetBonds()
             if b.GetBeginAtomIdx() in chosen and b.GetEndAtomIdx() in chosen]
    drawer = rdMolDraw2D.MolDraw2DSVG(420, 300)
    options = drawer.drawOptions()
    options.padding = .04
    options.fixedBondLength = 30
    options.bondLineWidth = 2.4
    options.fixedFontSize = 21
    options.highlightBondWidthMultiplier = 6
    options.useBWAtomPalette()
    shade = (.77, .91, .88)
    drawer.DrawMolecule(mol, highlightAtoms=atoms, highlightBonds=bonds,
                        highlightAtomColors={i: shade for i in atoms},
                        highlightBondColors={i: shade for i in bonds},
                        highlightAtomRadii={i: .30 for i in atoms})
    drawer.FinishDrawing()
    return drawer.GetDrawingText().encode("utf-8")


def load():
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    scored = pd.read_csv(HERE / "scored_all.csv", low_memory=False)
    pareto = pd.read_csv(HERE / "pareto_front.csv").set_index("molecule_id")
    docking = pd.read_csv(HERE / "docking_8wfj_check.csv").set_index("molecule_id")
    seeds = pd.read_csv(HERE / "seeds.csv").set_index("seed_id")
    funnel = pd.read_csv(HERE / "funnel_ab.csv")
    for track, counts in summary["funnel"].items():
        recorded = len(scored[scored.track.eq(track)])
        if recorded != counts["1_novel_dedup"]:
            raise ValueError(f"{track}: scored_all.csv {recorded}행 ≠ 1단계 통과 {counts['1_novel_dedup']}")
        if counts["5_admet"] or counts["6_activity_selectivity"]:
            raise ValueError(f"{track}: 엄격 기준 통과가 0개라는 전제가 깨졌습니다")
    for name, track in HIGHLIGHT.items():
        if name not in pareto.index or pareto.loc[name, "track"] != track:
            raise ValueError(f"{name}은 {track}의 Pareto 대표가 아닙니다")
        if not bool(docking.loc[name, "meets_pocket_geometry"]):
            raise ValueError(f"{name}의 8WFJ 포켓 기하가 통과가 아닙니다")
    return summary, scored, pareto, docking, seeds, funnel


def panel_a(axis, summary, scored, pareto):
    axis.add_patch(plt.Rectangle((0, ACTIVITY_GATE), BBB_GATE, 2, facecolor=SAND,
                                 edgecolor="none", zorder=0))
    handles = []
    for track, (colour, label) in TRACK_STYLE.items():
        group = scored[scored.track.eq(track)]
        axis.scatter(group.BBB_Martins, group.rf_glyt1_pic50, s=2.6, color=colour,
                     alpha=.30, linewidths=0, zorder=2)
        handles.append(Line2D([], [], marker="o", ls="none", ms=2.8, color=colour,
                              label=f"{label} ({len(group):,}개)"))
    axis.axvline(BBB_GATE, color=ROSE, lw=1.0, ls=(0, (4, 2.2)), zorder=3)
    axis.axhline(ACTIVITY_GATE, color=MUTED, lw=1.0, ls=(0, (4, 2.2)), zorder=3)
    for seed in summary["seeds"]:
        colour, marker, label = SEED_STYLE[seed["seed_id"]]
        axis.scatter([seed["BBB_Martins"]], [seed["rf_glyt1_pic50"]], marker=marker, s=24,
                     facecolor=colour, edgecolor="white", linewidth=.7, zorder=6)
        entry = SEED_LEGEND[seed["seed_id"]]
        if entry:
            handles.append(Line2D([], [], marker=marker, ls="none", ms=3.4, color=colour,
                                  markeredgecolor="white", markeredgewidth=.5, label=entry))
    for name in HIGHLIGHT:
        row = pareto.loc[name]
        axis.scatter([row.BBB_Martins], [row.rf_glyt1_pic50], marker="o", s=46,
                     facecolor="none", edgecolor=INK, linewidth=1.2, zorder=7)
    handles.append(Line2D([], [], marker="o", ls="none", ms=4.2, color="none",
                          markeredgecolor=INK, markeredgewidth=.9, label="완화 풀 Pareto 대표"))
    axis.annotate("LO_T1_0640", xy=(0.4325, 7.6853), xytext=(0.030, 7.615),
                  fontsize=6.5, color=INK, va="center",
                  arrowprops=dict(arrowstyle="-", color=MUTED, lw=.7, shrinkA=1, shrinkB=4))
    axis.annotate("LO_T2_0813", xy=(0.4212, 7.5127), xytext=(0.030, 7.300),
                  fontsize=6.5, color=INK, va="center",
                  arrowprops=dict(arrowstyle="-", color=MUTED, lw=.7, shrinkA=1, shrinkB=4))
    axis.text(0.020, 8.010, subscripted("목표 구역\nBBB < 0.50 · RF ≥ 7.50"), fontsize=6.4,
              color=ROSE, va="top", ha="left", weight="bold", linespacing=1.35)
    axis.text(BBB_GATE + .018, 8.010, "BBB 0.50", fontsize=6.4, color=ROSE, ha="left", va="top")
    axis.text(.995, ACTIVITY_GATE + .035, subscripted("RF pIC₅₀ 7.50"), fontsize=6.4,
              color=MUTED, ha="right", va="bottom", zorder=8,
              bbox=dict(facecolor="white", edgecolor="none", pad=.8, alpha=.86))
    axis.set_xlim(0, 1.005)
    axis.set_ylim(6.52, 8.05)
    axis.set_xticks([0, .25, .5, .75, 1.0])
    axis.set_yticks([6.5, 7.0, 7.5, 8.0])
    axis.set_xlabel(subscripted("BBB_Martins 예측 — 낮을수록 유리"), fontsize=7.4, labelpad=3)
    axis.set_ylabel(subscripted("RF 예측 GlyT1 pIC₅₀"), fontsize=7.4, labelpad=3)
    # 범례가 산점도 위에 바로 놓이므로 반투명 흰 배경을 깔아 글자를 읽을 수 있게 한다.
    legend = axis.legend(handles=handles, loc="lower left", bbox_to_anchor=(-.012, -.016),
                         frameon=True, facecolor="white", framealpha=.88, edgecolor="none",
                         fontsize=6.3, handlelength=.7, handletextpad=.35, labelspacing=.32,
                         borderpad=.35)
    legend.set_zorder(9)
    for spine in ("top", "right"):
        axis.spines[spine].set_visible(False)
    for spine in ("bottom", "left"):
        axis.spines[spine].set_color(RULE)
    axis.tick_params(colors=MUTED, labelsize=7.0, length=2.4)


def metric_rows(name, pareto, docking, seeds):
    molecule, pose = pareto.loc[name], docking.loc[name]
    seed = seeds.loc[molecule.seed_id]
    arrow = lambda before, after, spec: f"{before:{spec}} → {after:{spec}}"
    rows = [("출발 seed", SEED_STYLE[molecule.seed_id][2]),
            ("BBB_Martins", arrow(seed.BBB_Martins, molecule.BBB_Martins, ".3f")),
            ("TPSA", arrow(seed.tpsa_A2, molecule.tpsa_A2, ".1f") + " Å²"),
            ("RF pIC₅₀", arrow(seed.rf_glyt1_pic50, molecule.rf_glyt1_pic50, ".2f")),
            ("SCScore", arrow(seed.scscore, molecule.scscore, ".2f")),
            ("8WFJ 포켓", f"{int(pose.shared_native_residues)}/"
                          f"{int(pose.native_pocket_residues)} 접촉 PASS")]
    if name == "LO_T1_0640":
        rows.append(("단일 병목", f"DILI {molecule.DILI:.3f} (seed {seed.DILI:.3f})"))
    else:
        rows.append(("단일 병목", f"SCScore {molecule.scscore:.2f} > 3.90"))
    return rows


def panel_b(canvas, text, rule, pareto, docking, seeds, boxes):
    for name, box in zip(HIGHLIGHT, boxes):
        molecule = pareto.loc[name]
        track_colour, track_label = TRACK_STYLE[molecule.track]
        top = box["top"]
        text(box["left"], top, name, 8.6, track_colour, "bold")
        text(box["left"] + 64, top, f"· {track_label.split(' · ')[0]} Pareto 대표", 6.9, MUTED)
        rule(top + 7, box["left"], box["right"])
        label_x = box["structure_right"] + 8
        value_x = label_x + 44
        for index, (label, value) in enumerate(metric_rows(name, pareto, docking, seeds)):
            row_y = top + 21 + index * 10.4
            emphasis = label == "단일 병목"
            text(label_x, row_y, label, 6.8, ROSE if emphasis else MUTED,
                 "bold" if emphasis else "normal")
            text(value_x, row_y, value, 6.8, INK, "bold" if emphasis else "normal")


def render():
    summary, scored, pareto, docking, seeds, funnel = load()
    font = korean_font()
    plt.rcParams.update({"font.family": font, "text.color": INK, "axes.labelcolor": INK,
                         "axes.unicode_minus": False, "font.size": 7.6, "pdf.fonttype": 42})
    fig = plt.figure(figsize=(PAGE_WIDTH / 72, PAGE_HEIGHT / 72), dpi=96, facecolor="white")
    canvas = fig.add_axes([0, 0, 1, 1], xlim=(0, PAGE_WIDTH), ylim=(PAGE_HEIGHT, 0), zorder=1)
    canvas.axis("off")
    canvas.patch.set_alpha(0)

    def text(x, y, value, size=7.6, colour=INK, weight="normal", align="left", va="center"):
        canvas.text(x, y, subscripted(value), ha=align, va=va, fontsize=size, color=colour,
                    weight=weight, linespacing=1.45)

    def rule(y, left, right, colour=RULE):
        canvas.plot([left, right], [y, y], color=colour, lw=.65, zorder=2)

    left, right = 24, PAGE_WIDTH - 20
    text(left, 19, "말초 제한을 겨냥한 목적 지향 설계 — 세 Track 모두 엄격 기준 통과 0개", 11.4,
         weight="bold")
    text(left, 36,
         "비토퍼틴(Track 1), 1차 후보 2종(Track 2), 대조 seed 2종(Track 3)에 "
         "같은 예산 2,048회씩을 적용했다. 사후 임계값 완화는 없다.", 7.2, MUTED)
    text(left, 47,
         "표시한 두 분자는 엄격 기준 통과자가 아니라 완화 풀의 Pareto 대표이며, "
         "8WFJ 포켓 기하는 점수 순위화가 아닌 사후 주석이다.", 7.2, MUTED)
    rule(57, left, right)

    physchem = {t: summary["funnel"][t]["3_physchem"] for t in TRACK_STYLE}
    text(left, 71, "A", 9.2, INK, "bold")
    text(left + 11, 71, f"1단계 통과 생성물 {len(scored):,}개의 분포", 7.4, INK)
    panel_left, panel_right = 248, right
    text(panel_left, 71, "B", 9.2, INK, "bold")
    text(panel_left + 11, 71, "근접 통과 대표 2종 · seed 대비 변화", 7.4, INK)

    axis_box = {"left": 62, "right": 232, "top": 84, "bottom": 268}
    axis = fig.add_axes([axis_box["left"] / PAGE_WIDTH,
                         1 - axis_box["bottom"] / PAGE_HEIGHT,
                         (axis_box["right"] - axis_box["left"]) / PAGE_WIDTH,
                         (axis_box["bottom"] - axis_box["top"]) / PAGE_HEIGHT], zorder=3)
    panel_a(axis, summary, scored, pareto)

    boxes = [{"left": panel_left, "right": panel_right, "top": 84,
              "structure_left": panel_left, "structure_right": panel_left + 102},
             {"left": panel_left, "right": panel_right, "top": 192,
              "structure_left": panel_left, "structure_right": panel_left + 102}]
    panel_b(canvas, text, rule, pareto, docking, seeds, boxes)
    rule(185, panel_left, panel_right)

    strict = {t: summary["funnel"][t]["6_activity_selectivity"] for t in TRACK_STYLE}
    draws = {t: summary["tracks"][t]["draws"] for t in TRACK_STYLE}
    rule(298, left, right)
    text(left, 310,
         "엄격 기준 최종 통과 · "
         + " · ".join(f"Track {i} {strict[t]}/{draws[t]:,}"
                      for i, t in enumerate(TRACK_STYLE, 1))
         + " · 물성(TPSA 90~135 Å²) 생존 "
         + " · ".join(f"{physchem[t]}개" for t in TRACK_STYLE), 7.0, INK)
    text(left, 321,
         "병목은 Track 1 DILI · Track 2 SCScore로 둘 다 seed에서 왔고, 대조 Track 3도 "
         "3단계 생존 11개가 전부 SCScore에서 멈춘다. 음영은 극성기.", 7.0, MUTED)

    buffer = io.BytesIO()
    fig.savefig(buffer, format="pdf",
                metadata={"Title": "말초 제한 목적 지향 설계", "CreationDate": None, "ModDate": None})
    plt.close(fig)
    structures = {"LO_T1_0640": "[#16](=O)(=O)[OX2H1]",
                  "LO_T2_0813": "[CX3](=O)[OX2H1]"}
    with pymupdf.open(stream=buffer.getvalue(), filetype="pdf") as page_doc:
        page = page_doc[0]
        for name, box in zip(HIGHLIGHT, boxes):
            # RDKit 결합과 원자 기호를 PDF에서 벡터로 유지한 뒤 PNG를 300dpi로 굽는다.
            svg = draw_structure(pareto.loc[name, "smiles"], structures[name])
            with pymupdf.open(stream=svg, filetype="svg") as drawing:
                vector = drawing.convert_to_pdf()
            with pymupdf.open(stream=vector, filetype="pdf") as molecule_doc:
                rect = pymupdf.Rect(box["structure_left"], box["top"] + 12,
                                    box["structure_right"], box["top"] + 96)
                page.show_pdf_page(rect, molecule_doc, 0)
        page_doc.save(HERE / "lead_optimization.pdf", garbage=4, deflate=True, no_new_id=True)
        page.get_pixmap(dpi=300, alpha=False).save(HERE / "lead_optimization.png")
    print(f"저장: {HERE / 'lead_optimization.png'} · {HERE / 'lead_optimization.pdf'}")
    print(f"단계별 통과 {len(funnel)}행 확인 · 엄격 통과 {sum(strict.values())}개")


if __name__ == "__main__":
    render()
