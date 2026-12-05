"""Draw the original and diversity-selected GlyT1 candidates from the saved tables."""

from io import BytesIO
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import pandas as pd
from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parent
sys.path.insert(0, str(EXPERIMENT))
from figures import BLUE, INK, TEAL, style

CORE = (0.56, 0.84, 0.78)
EXTENSION = (1.0, 0.81, 0.56)


def draw_structure(smiles, motif, core):
    mol = Chem.MolFromSmiles(smiles)
    if mol.HasSubstructMatch(motif):
        rdDepictor.GenerateDepictionMatching2DStructure(mol, motif)
    else:
        rdDepictor.Compute2DCoords(mol)
    atom_colors, bond_colors = {}, {}
    for pattern, color in ((motif, EXTENSION), (core, CORE)):
        match = mol.GetSubstructMatch(pattern)
        if match:
            atom_colors.update(dict.fromkeys(match, color))
            for bond in pattern.GetBonds():
                a, b = match[bond.GetBeginAtomIdx()], match[bond.GetEndAtomIdx()]
                bond_colors[mol.GetBondBetweenAtoms(a, b).GetIdx()] = color
    drawer = rdMolDraw2D.MolDraw2DCairo(800, 380)
    options = drawer.drawOptions()
    options.useBWAtomPalette()
    options.bondLineWidth = 2.5
    options.highlightBondWidthMultiplier = 12
    options.padding = 0.035
    drawer.DrawMolecule(mol, highlightAtoms=list(atom_colors), highlightBonds=list(bond_colors),
                        highlightAtomColors=atom_colors, highlightBondColors=bond_colors)
    drawer.FinishDrawing()
    return Image.open(BytesIO(drawer.GetDrawingText()))


def render(folder=HERE):
    folder = Path(folder)
    comparison = pd.read_csv(folder / "comparison.csv").set_index(["group", "position"])
    pairs = pd.read_csv(folder / "pairwise.csv").set_index(["group", "position_a", "position_b"])
    features = pd.read_csv(EXPERIMENT / "full_library/figures/structure_features.csv")
    motif_smiles, = features.candidate_motif_smiles.dropna().unique()
    motif = Chem.MolFromSmiles(motif_smiles)
    rdDepictor.Compute2DCoords(motif)
    evidence = json.loads((EXPERIMENT / "followup/case_study.json").read_text(encoding="utf-8"))
    core = Chem.MolFromSmarts(evidence["motifs"]["N-methylimidazole sulfonamide"]["smarts"])

    style()
    fig = plt.figure(figsize=(13.7, 7.45))
    grid = fig.add_gridspec(4, 4, left=.035, right=.975, top=.89, bottom=.105,
                            width_ratios=[1, 1, 1, .78], height_ratios=[.14, 1, .14, 1],
                            wspace=.10, hspace=.13)
    fig.suptitle("Selecting three human GlyT1 candidates", x=.035, y=.978, ha="left",
                 fontsize=21, weight="bold")
    groups = [("original", "Original selection by random forest", BLUE),
              ("diverse", "Selection by structural diversity", TEAL)]
    for index, (group, title, color) in enumerate(groups):
        header = fig.add_subplot(grid[2 * index, :])
        header.axis("off")
        header.text(0, .42, title, transform=header.transAxes, weight="bold",
                    fontsize=15, color=color, va="center")
        header.plot([0, 1], [0, 0], transform=header.transAxes, color=color, lw=1)

        for position in range(1, 4):
            row = comparison.loc[(group, position)]
            ax = fig.add_subplot(grid[2 * index + 1, position - 1])
            ax.axis("off")
            label = f"{position} · {row.molecule_id}"
            ax.text(.5, .98, label, transform=ax.transAxes, ha="center", va="top",
                    fontsize=13, weight="bold")
            structure = ax.inset_axes([0, .20, 1, .69])
            structure.imshow(draw_structure(row.smiles, motif, core))
            structure.axis("off")
            ax.text(.5, .16, f"RF {row.rf_pic50:.2f}   ·   Chemprop {row.chemprop_pic50:.2f}",
                    transform=ax.transAxes, ha="center", fontsize=11.5, weight="bold")
            ax.text(.5, .05, f"Nearest training similarity  {row.nearest_train_similarity:.3f}",
                    transform=ax.transAxes, ha="center", color="#475E69", fontsize=10)

        panel = fig.add_subplot(grid[2 * index + 1, 3])
        panel.axis("off")
        panel.text(0, .98, "Candidate pairs", transform=panel.transAxes, va="top",
                   fontsize=12, weight="bold")
        chart = panel.inset_axes([0, .20, 1, .63])
        positions = [(1, 2), (1, 3), (2, 3)]
        for y, (a, b) in enumerate(positions):
            value = pairs.loc[(group, a, b), "tanimoto"]
            chart.hlines(y, 0, 1, color="#D6E0E3", lw=1)
            chart.hlines(y, 0, value, color=color, lw=2.5)
            chart.plot(value, y, "o", color=color, ms=6)
            chart.annotate(f"{value:.3f}", (value, y), xytext=(6, 5),
                           textcoords="offset points", color=INK, fontsize=10)
        chart.set(yticks=range(3), yticklabels=[f"{a}–{b}" for a, b in positions],
                  xlim=(0, 1.08), xticks=[0, .5, 1], ylim=(2.50, -.55), xlabel="Tanimoto similarity")
        chart.spines["left"].set_visible(False)
        chart.tick_params(axis="y", length=0)

    fig.legend(handles=[Patch(facecolor=CORE, label=f"N-methylimidazole sulfonamide ({core.GetNumAtoms()} atoms)"),
                        Patch(facecolor=EXTENSION, label=f"Extension to original {motif.GetNumHeavyAtoms()}-atom motif")],
               loc="lower left", bbox_to_anchor=(.035, .018), borderaxespad=0, fontsize=9.8,
               ncol=2, columnspacing=1.25, handlelength=1.6)
    fig.text(.978, .035, "Slot 1 fixed   ·   Model scores are predicted pIC₅₀",
             ha="right", fontsize=10, color=INK)
    fig.savefig(folder / "comparison.png", dpi=210, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    render()
