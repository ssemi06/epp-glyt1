"""고정 ADMET 기준 상위 세 후보의 구조, 예측값, 기준 변경 결과를 그린다."""

import argparse
import csv
import gzip
import io
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "full_library"))
from funnel_figure import INK, MUTED, RULE, TEAL, korean_font

STEM = "admet_finalists"
ENDPOINTS = ("hERG", "AMES", "DILI", "CYP3A4_Veith", "Solubility_AqSolDB")
NAMES = dict(zip(ENDPOINTS, ("hERG", "AMES", "DILI", "CYP3A4", "logS")))


def read_panel():
    with (HERE / "admet_scenario_candidates.csv").open(encoding="utf-8", newline="") as handle:
        panel = list(csv.DictReader(handle))
    selected = sorted((r for r in panel if r["scenario"] == "fixed"), key=lambda r: int(r["panel_rank"]))
    if [r["panel_rank"] for r in selected] != ["1", "2", "3"]:
        raise ValueError("Expected three ranked candidates under fixed ADMET thresholds")
    median_ranks = {r["molecule_id"]: r["panel_rank"] for r in panel if r["scenario"] == "median"}
    ids = {r["molecule_id"] for r in selected}
    with gzip.open(HERE / "admet_scenario_decisions.csv.gz", "rt", encoding="utf-8", newline="") as handle:
        audited = {r["molecule_id"]: r for r in csv.DictReader(handle) if r["molecule_id"] in ids}
    for row in selected:
        compound = row["molecule_id"]
        decision = audited[compound]
        if (decision["fixed_decision"] != "selected" or decision["qualified_rank"] != row["qualified_rank"]
                or any(float(row[k]) != float(decision[k]) for k in ENDPOINTS)):
            raise ValueError(f"Fixed candidate summary differs from the decision audit for {compound}")
        row["median_decision"] = decision["median_decision"]
        row["median_panel_rank"] = median_ranks.get(compound, "")
        row["median_failed_endpoints"] = decision["median_failed_endpoints"]
        if bool(row["median_panel_rank"]) != (row["median_decision"] == "selected"):
            raise ValueError(f"Median rank and decision differ for {compound}")
    return selected


def structure(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES {smiles}")
    rdDepictor.Compute2DCoords(mol)
    draw = rdMolDraw2D.MolDraw2DCairo(750, 420)
    options = draw.drawOptions()
    options.padding = .07
    options.fixedBondLength = 46
    options.bondLineWidth = 3.5
    draw.DrawMolecule(mol)
    draw.FinishDrawing()
    return plt.imread(io.BytesIO(draw.GetDrawingText()), format="png")


def median_result(row):
    if row["median_panel_rank"]:
        return f'{row["median_panel_rank"]}위'
    if row["median_failed_endpoints"]:
        return "제외 · " + ", ".join(NAMES[k] for k in row["median_failed_endpoints"].split("|"))
    return {"excluded_ro5": "Ro5 제외", "excluded_scaffold_cap": "골격 정원 제외",
            "retained_below_final_three": "상위 3개 밖"}[row["median_decision"]]


def render(rows, out):
    fields = list(rows[0])
    with (out / f"{STEM}.csv").open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    gate = json.loads((HERE / "admet_gate.json").read_text(encoding="utf-8"))
    thresholds = {c["endpoint"]: (c["operator"], c["value"]) for c in gate["thresholds"]}
    if any(thresholds[k] != ("lt", .5) for k in ENDPOINTS[:-1]) or thresholds[ENDPOINTS[-1]] != ("ge", -5):
        raise ValueError("Thresholds changed; update the fixed-gate figure legend")
    width, height = 650, 392
    plt.rcParams.update({"font.family": korean_font(), "pdf.fonttype": 42, "text.color": INK})
    fig = plt.figure(figsize=(width / 72, height / 72), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
    ax.axis("off")

    def label(x, y, value, size=11, **kwargs):
        ax.text(x, y, value, fontsize=size, va="center", **kwargs)

    centers = [229, 393, 557]
    title = "고정 ADMET 기준을 통과한 GlyT1 상위 세 후보"
    label(16, 19, title, 19, weight="bold")
    label(16, 44, "ChEMBL 구조를 사용해 예측 활성이 높은 순서로 비교했다. 순위는 고정 기준을 적용한 결과다.",
          10.4, color=MUTED)
    for center, row in zip(centers, rows):
        label(center, 69, f'{row["panel_rank"]}위   {row["molecule_id"]}', 12.7, weight="bold", ha="center", color=TEAL)
        ax.imshow(structure(row["smiles"]), extent=(center-77, center+77, 164, 78), aspect="auto")
    ax.hlines(167, 16, width-16, colors=RULE, linewidth=1)
    metrics = [
        ("ADMET 적용 전 순위", "qualified_rank", lambda v: f"{v}위"),
        ("RF 예측 pIC$_{50}$", "predicted_pIC50", lambda v: f"{float(v):.3f}"),
        ("hERG 차단", "hERG", lambda v: f"{float(v):.3f}"),
        ("AMES 변이원성", "AMES", lambda v: f"{float(v):.3f}"),
        ("DILI 간손상", "DILI", lambda v: f"{float(v):.3f}"),
        ("CYP3A4 억제", "CYP3A4_Veith", lambda v: f"{float(v):.3f}"),
        ("수용해도 logS", "Solubility_AqSolDB", lambda v: f"{float(v):.3f}"),
    ]
    for index, (name, key, fmt) in enumerate(metrics):
        y = 181 + index * 19
        highlight = key == "DILI"
        if highlight:
            ax.add_patch(Rectangle((16, y-9), width-32, 18, facecolor="#E5F4F1", edgecolor="none"))
        color = TEAL if highlight else INK
        weight = "bold" if highlight else "normal"
        label(22, y, name, color=color, weight=weight)
        for center, row in zip(centers, rows):
            label(center, y, fmt(row[key]), ha="center", color=color, weight=weight)
    ax.hlines(309, 16, width-16, colors=RULE, linewidth=1)
    label(22, 323, "중앙값 기준 결과", weight="bold")
    for center, row in zip(centers, rows):
        label(center, 323, median_result(row), 10.4, ha="center", weight="bold", color=TEAL if row["median_panel_rank"] else MUTED)
    ax.hlines(338, 16, width-16, colors=RULE, linewidth=1)
    label(16, 355, "고정 기준은 네 위험 항목의 예측 양성 점수 < 0.5, 예측 수용해도 logS ≥ -5이다.", 10, color=MUTED)
    label(16, 376, f'중앙값 기준은 적격 모분자 {gate["input_parents"]:,}개에서 항목별 중앙값을 계산했다. logS의 농도 단위는 mol/L이다.',
          10, color=MUTED)
    fig.savefig(out / f"{STEM}.png", dpi=300)
    fig.savefig(out / f"{STEM}.pdf", metadata={"Title": title, "CreationDate": None, "ModDate": None})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="다시 만든 그림과 표를 저장본과 대조한다")
    args = parser.parse_args()
    with TemporaryDirectory(dir=HERE) as tmp:
        stage = Path(tmp)
        render(read_panel(), stage)
        for output in stage.iterdir():
            target = HERE / output.name
            if args.check:
                if not target.is_file() or target.read_bytes() != output.read_bytes():
                    raise ValueError(f"Recomputed data differ from {target.name}")
            else:
                output.replace(target)
    print(f"{STEM}: 3 candidates, CSV/PDF/PNG")


if __name__ == "__main__":
    main()
