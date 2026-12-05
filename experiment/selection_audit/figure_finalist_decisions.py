"""Build print figures for the fixed-ADMET finalists from the recorded screening results."""

import argparse
from io import BytesIO
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

from figure_finalists import INK, MUTED, RULE, TEAL, korean_font, plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from glyt2_selectivity.figure import render as render_selectivity

# Order follows the follow-up decision. Fixed and median ranks come from the decision audit.
SUBSTRUCTURES = {
    "CHEMBL4575765": ("CN1CCCCC1", "N-메틸피페리딘"),
    "CHEMBL4931612": ("c1cccc(C(F)(F)F)c1", "트리플루오로메틸 치환 벤젠"),
    "CHEMBL3717903": ("CCCC(CCC)N", "헵탄-4-일기가 붙은 질소"),
}
SHARED_RING = Chem.MolFromSmiles("c1ccc2c(c1)CCO2")


def finalists():
    selected = pd.read_csv(HERE / "admet_finalists.csv")
    predicted = pd.read_csv(HERE.parent / "glyt2_selectivity/selectivity_scores.csv.gz",
                            usecols=["molecule_id", "glyt1_rf_pIC50", "glyt2_rf_pIC50",
                                     "delta_rf", "delta_chemprop", "delta_multitask"])
    if set(selected.molecule_id) != set(SUBSTRUCTURES) or not selected.scenario.eq("fixed").all():
        raise ValueError("The annotated structures must match the three fixed-gate candidates")
    joined = selected.merge(predicted, on="molecule_id", how="left", validate="one_to_one")
    joined = joined.set_index("molecule_id").loc[list(SUBSTRUCTURES)].reset_index()
    if (joined.filter(regex="^delta_").isna().any().any()
            or not (joined.glyt1_rf_pIC50 - joined.predicted_pIC50).abs().lt(1e-7).all()):
        raise ValueError("The recorded two-target predictions do not match the selected candidates")
    joined["highlight_smiles"] = [SUBSTRUCTURES[i][0] for i in joined.molecule_id]
    joined["highlight_ko"] = [SUBSTRUCTURES[i][1] for i in joined.molecule_id]
    joined["dihydrobenzofuran_ring"] = [Chem.MolFromSmiles(s).HasSubstructMatch(SHARED_RING)
                                         for s in joined.smiles]
    if joined.dihydrobenzofuran_ring.tolist() != [True, False, True]:
        raise ValueError("The reported shared ring differs from the supplied structures")
    return joined


def highlighted_structure(smiles, highlight_smiles):
    molecule, motif = Chem.MolFromSmiles(smiles), Chem.MolFromSmiles(highlight_smiles)
    rdDepictor.Compute2DCoords(molecule)
    atoms = molecule.GetSubstructMatch(motif)
    if not atoms:
        raise ValueError(f"{highlight_smiles} does not match {smiles}")
    bonds = [molecule.GetBondBetweenAtoms(atoms[b.GetBeginAtomIdx()], atoms[b.GetEndAtomIdx()]).GetIdx()
             for b in motif.GetBonds()]
    drawer = rdMolDraw2D.MolDraw2DCairo(850, 420)
    opts = drawer.drawOptions()
    opts.setHighlightColour((.70, .87, .83))
    opts.bondLineWidth = 3.4
    drawer.DrawMolecule(molecule, highlightAtoms=list(atoms), highlightBonds=bonds)
    drawer.FinishDrawing()
    pixels = plt.imread(BytesIO(drawer.GetDrawingText()), format="png")
    ys, xs = (pixels[:, :, :3].min(axis=2) < .97).nonzero()
    return pixels[ys.min():ys.max() + 1, xs.min():xs.max() + 1]


def decision_text(row):
    if row.median_decision == "selected" and row.median_panel_rank == 1:
        return "두 기준의 상위 3개에 모두 포함", "GlyT1·GlyT2 흡수 억제 우선 측정"
    if row.median_failed_endpoints == "AMES":
        return f"Ames 예측 {row.AMES:.3f} (고정 기준 <0.5)", "변이원성 측정"
    if row.median_failed_endpoints == "CYP3A4_Veith|Solubility_AqSolDB":
        return "CYP3A4·용해도 중앙값 기준 미달", "CYP3A4 억제·수용해도 측정"
    raise ValueError(f"Review the follow-up interpretation for {row.molecule_id}")


def whole_library_ranks(ax, width):
    area = HERE / "whole_library_model_comparison"
    comparison = pd.read_csv(area / "comparison.csv").set_index(["activity_gate", "rank_model", "admet_rule"])
    lead, = comparison.priority_id.unique()
    counts = pd.read_csv(area / "paired_uptake/same_assay_pairs.csv")
    discordant = counts.loc[counts.models_disagree]
    agreement = discordant.correct_if_discordant.value_counts()
    ax.hlines([67, 91], 1, width-1, colors=RULE, linewidth=.8)
    ax.text(2, 70.5, f"{lead} 순위 / 잔류 수", weight="bold", fontsize=9.6, va="center")
    ax.text(80, 70.5, "고정 ADMET", ha="center", va="center", weight="bold", color=TEAL, fontsize=10)
    ax.text(143, 70.5, "선별군별 ADMET 중앙값", ha="center", va="center", weight="bold", color=TEAL, fontsize=10)
    ax.text(2, 76, "활성 선별 모델", weight="bold", fontsize=9.3, va="center")
    columns = [(64, "RF", "fixed"), (96, "Chemprop", "fixed"),
               (128, "RF", "median"), (158, "Chemprop", "median")]
    for x, ranker, rule in columns:
        ax.text(x, 76, ranker + " 정렬", ha="center", va="center", fontsize=9.2, color=MUTED)
        for gate, y in (("RF", 81.6), ("Chemprop", 87.1)):
            label = rule if rule == "fixed" else gate + "_median"
            row = comparison.loc[(gate, ranker, label)]
            ax.text(x, y, f"{int(row.priority_rank):,} / {int(row.after_scaffold_cap):,}",
                    ha="center", va="center", fontsize=10.3)
    for gate, y in (("RF", 81.6), ("Chemprop", 87.1)):
        ax.text(2, y, gate, weight="bold", fontsize=9.7, va="center")
    ax.vlines([112.5], 68.5, 89.5, color=RULE, linewidth=.55)
    ax.text(2, 95, f"같은 실험의 {len(counts)}쌍 중 예측 순서가 반대인 {len(discordant)}쌍"
            f"  ·  실측 순서와 일치한 쌍  RF {agreement['RF']}  /  Chemprop {agreement['Chemprop']}",
            va="center", fontsize=9.6, color=INK)


def render(rows, out, *, whole_library=False):
    plt.rcParams.update({"font.family": korean_font(), "text.color": INK})
    width, height = 174, 99 if whole_library else 92
    fig = plt.figure(figsize=(width / 25.4, height / 25.4), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
    ax.axis("off")
    axis_centres = [width * (i + .5) / len(rows) for i in range(len(rows))]
    for center, row in zip(axis_centres, rows.itertuples()):
        median_rank = "제외" if pd.isna(row.median_panel_rank) else f"{int(row.median_panel_rank)}위"
        color = TEAL if row.median_decision == "selected" else INK
        ax.text(center, 4, row.molecule_id, ha="center", va="center", color=color,
                weight="bold", fontsize=13)
        ax.text(center, 11, f"고정 {row.panel_rank}위  ·  중앙값 {median_rank}", ha="center",
                va="center", fontsize=10, color=MUTED)
        pixels = highlighted_structure(row.smiles, row.highlight_smiles)
        h, w = pixels.shape[:2]
        scale = min(49 / w, 22 / h)
        dx, dy = w * scale / 2, h * scale / 2
        ax.imshow(pixels, extent=(center-dx, center+dx, 28+dy, 28-dy), interpolation="antialiased")
        ax.text(center, 43, row.highlight_ko, ha="center", va="center", fontsize=10.4)
        reason, measure = decision_text(row)
        ax.text(center, 54, reason, ha="center", va="center", fontsize=9.3)
        ax.text(center, 62, measure, ha="center", va="center",
                fontsize=9.7, weight="bold", color=color)
    ax.hlines([15, 48], 1, width-1, colors=RULE, linewidth=.7)
    ax.vlines([width/3, 2*width/3], 1, 65, colors=RULE, linewidth=.55)
    if whole_library:
        whole_library_ranks(ax, width)
        fig.savefig(out / "finalist_rank_comparison.png", dpi=320, metadata={"Software": "RDKit / Matplotlib"})
        plt.close(fig)
        return
    sensitivity = pd.read_csv(HERE / "priority_sensitivity.csv")
    lead, = sensitivity.priority_id.unique()
    base = sensitivity.loc[sensitivity.min_nearest_train_similarity.eq(.30)]
    strict = sensitivity.loc[sensitivity.min_nearest_train_similarity.eq(.32)]
    if not strict.priority_status.eq("below_similarity_minimum").all():
        raise ValueError("Update the interpretation of the tighter similarity cutoff")
    ax.hlines(67, 1, width-1, colors=RULE, linewidth=.8)
    ax.text(2, 72, f"{lead}의 순위", weight="bold", fontsize=11, va="center")
    for rule, center, label in (("fixed", 96, "고정 ADMET"), ("median", 147, "중앙값 ADMET")):
        ax.text(center, 72, label, weight="bold", color=TEAL, ha="center", va="center", fontsize=10)
        for model, y in (("RF", 78), ("Chemprop", 84)):
            cell = base.loc[base.admet_rule.eq(rule) & base.ranking_model.eq(model)].iloc[0]
            ax.text(center, y, f"{int(cell.priority_rank):,}위 / {cell.retained_parents:,}개",
                    ha="center", va="center", fontsize=10)
    ax.text(2, 78, "RF 순위  ·  유사도 ≥ 0.30", fontsize=9.7, va="center")
    ax.text(2, 84, "Chemprop 순위  ·  유사도 ≥ 0.30", fontsize=9.7, va="center")
    ax.text(2, 90, f"유사도 하한 0.32에서는 두 기준 모두 제외  (후보의 최근접 학습 유사도 {strict.priority_similarity.iloc[0]:.3f})",
            fontsize=9.6, color=MUTED, va="center")
    fig.savefig(out / "finalist_decisions.png", dpi=320,
                metadata={"Software": "RDKit / Matplotlib"})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="저장한 최종 후보 표와 두 그림을 다시 검산한다")
    parser.add_argument("--whole-library", action="store_true", help="전수 선별·정렬 모델과 동일 실험 측정쌍을 비교하는 그림 6을 만든다")
    args = parser.parse_args()
    rows = finalists()
    with TemporaryDirectory(dir=HERE) as tmp:
        out = Path(tmp)
        if args.whole_library:
            render(rows, out, whole_library=True)
        else:
            rows.to_csv(out / "finalist_decisions.csv", index=False, encoding="utf-8-sig", lineterminator="\n")
            render(rows, out)
            render_selectivity(rows, out / "finalist_selectivity.png")
        for artifact in out.iterdir():
            target = HERE / artifact.name
            if args.check:
                if not target.exists() or artifact.read_bytes() != target.read_bytes():
                    raise ValueError(f"Recomputed artifact differs from {target}")
            else:
                artifact.replace(target)
    print("Verified three candidate IDs, highlighted substructures, selection decisions and two-target predictions.")


if __name__ == "__main__":
    main()
