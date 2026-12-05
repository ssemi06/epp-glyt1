"""Recreate report figures and their structural annotations from frozen tables."""

import json
import math
from io import BytesIO
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from PIL import Image
from matplotlib.ticker import MaxNLocator
from rdkit import Chem
from matplotlib.patches import Patch
from rdkit.Chem import Draw, Fragments, rdDepictor, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D


ROOT = Path(__file__).resolve().parent
MODEL = ROOT / "model_results"
SCREEN = ROOT / "screening"
OUT = ROOT / "figures"
INK = "#203041"
TEAL = "#007D76"
OCHRE = "#B35F06"
BLUE = "#3769A4"


def style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
        "axes.labelcolor": INK, "axes.edgecolor": "#8795A0",
        "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False,
        "axes.spines.right": False, "legend.frameon": False, "savefig.facecolor": "white",
    })


def finish(fig, name, folder=OUT):
    fig.savefig(folder / name, dpi=220, bbox_inches="tight", pad_inches=0.13)
    plt.close(fig)


def model_figure():
    predictions = pd.read_csv(MODEL / "predictions.csv").query("split == 'test'")
    metrics = pd.read_csv(MODEL / "metrics.csv").query("split == 'test'").set_index("model")
    models = [("RandomForest", "Morgan + random forest", BLUE), ("Chemprop", "Chemprop D-MPNN", TEAL)]
    values = predictions[["pIC50", "RandomForest", "Chemprop"]]
    lower, upper = math.floor(values.min().min()), math.ceil(values.max().max())
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.75), sharex=True, sharey=True, layout="constrained")
    for ax, (key, title, color) in zip(axes, models):
        ax.plot([lower, upper], [lower, upper], "--", color="#657581", lw=1, zorder=1)
        ax.scatter(predictions.pIC50, predictions[key], s=24, color=color, alpha=0.64,
                   linewidth=0.3, edgecolors="white", zorder=2)
        ax.set(xlim=(lower-0.1, upper+0.1), ylim=(lower-0.1, upper+0.1), aspect="equal",
               xlabel="Measured pIC₅₀")
        ax.set_title(title, loc="left", fontsize=12, fontweight="bold")
        ax.text(0.04, 0.95, f"Test MAE {metrics.loc[key, 'MAE']:.2f}  ·  n = {len(predictions)}",
                transform=ax.transAxes, va="top", fontsize=9,
                bbox={"facecolor": "white", "alpha": 0.88, "edgecolor": "none", "pad": 2})
        ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
        ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
    axes[0].set_ylabel("Predicted pIC₅₀")
    finish(fig, "heldout_predictions.png")


def screen_figure(representatives):
    data = pd.read_csv(SCREEN / "scored.csv")
    rules = json.loads((SCREEN / "protocol.json").read_text(encoding="utf-8"))
    cutoff = rules["min_predicted_pIC50"]
    fig, ax = plt.subplots(figsize=(8.3, 4), layout="constrained")
    ax.axhline(cutoff, color=TEAL, linestyle="--", lw=1)
    ax.axvline(rules["max_bitopertin_similarity"], color=OCHRE, linestyle=":", lw=1.3)
    for include, color, label in [(False, "#B9C2C8", "Below training-similarity cutoff"),
                                  (True, BLUE, "Meets training-similarity cutoff")]:
        group = data.loc[data.pass_nearest_train.eq(include)]
        ax.scatter(group.bitopertin_similarity, group.predicted_pIC50, c=color, s=12,
                   alpha=0.55, edgecolors="none", label=f"{label} ({len(group):,})")
    for marker, row in zip(["D", "^", "s"], representatives.itertuples(index=False)):
        ax.scatter(row.bitopertin_similarity, row.predicted_pIC50, marker=marker, s=68,
                   c="#FFD166", edgecolors=INK, linewidth=1, zorder=4, label=row.molecule_id)
    max_x = max(data.bitopertin_similarity.max(), rules["max_bitopertin_similarity"])
    ax.set(xlim=(0, min(1.04, max_x+0.065)), xlabel="Tanimoto similarity to bitopertin",
           ylabel="Predicted GlyT1 uptake inhibition (pIC₅₀)")
    ax.legend(loc="upper left", bbox_to_anchor=(1, 1), fontsize=8.3, title="Screened structures",
              title_fontsize=9, handletextpad=0.25)
    notes = (f"Activity threshold ≥ {cutoff:g}\nReference similarity ≤ {rules['max_bitopertin_similarity']:.2f}"
             f"\nTraining similarity ≥ {rules['min_nearest_train_similarity']:.2f}")
    ax.text(1.025, 0.12, notes, transform=ax.transAxes, fontsize=8.4, linespacing=1.5)
    finish(fig, "external_screen.png")


def structure_figure(representatives, screen=SCREEN, folder=OUT, shared_smiles=None):
    ref = pd.read_csv(screen / "reference.csv").assign(role="reference")
    rows = pd.concat([ref, representatives.assign(role="representative")], ignore_index=True)
    common_color = (0.58, 0.85, 0.80)
    substituent_color = (1.0, 0.82, 0.53)
    template = Chem.MolFromSmiles(shared_smiles) if shared_smiles else None
    if template is not None:
        # Other selections can contain different chemotypes; only label a motif shared by the set.
        if len(representatives) and all(Chem.MolFromSmiles(s).HasSubstructMatch(template)
                                        for s in representatives.smiles):
            rdDepictor.Compute2DCoords(template)
        else:
            template = None
    cols = min(2, len(rows))
    fig, axes = plt.subplots(math.ceil(len(rows)/cols), cols, squeeze=False,
                             figsize=((4.5 if template is not None else 3.7)*cols,
                                      2.5*math.ceil(len(rows)/cols)),
                             layout="constrained")
    counts = []
    for ax in axes.flat:
        ax.axis("off")
    for ax, row in zip(axes.flat, rows.itertuples(index=False)):
        mol = Chem.MolFromSmiles(row.smiles)
        matched = ()
        if template is not None and row.role == "representative":
            # Map the actual template bonds: two atoms in the match can still have an extra bond.
            mapping = dict(rdDepictor.GenerateDepictionMatching2DStructure(mol, template))
            matched = tuple(mapping[i] for i in range(template.GetNumAtoms()))
            if matched not in mol.GetSubstructMatches(template, uniquify=False):
                raise ValueError(f"Shared substructure mismatch for {row.molecule_id}")
            core_atoms = set(matched)
            core_bonds = {
                mol.GetBondBetweenAtoms(mapping[b.GetBeginAtomIdx()], mapping[b.GetEndAtomIdx()]).GetIdx()
                for b in template.GetBonds()
            }
            atom_colors = {a.GetIdx(): common_color if a.GetIdx() in core_atoms else substituent_color
                           for a in mol.GetAtoms()}
            bond_colors = {b.GetIdx(): common_color if b.GetIdx() in core_bonds else substituent_color
                           for b in mol.GetBonds()}
            drawer = rdMolDraw2D.MolDraw2DCairo(900, 360)
            options = drawer.drawOptions()
            options.useBWAtomPalette()
            options.fillHighlights = True
            options.highlightBondWidthMultiplier = 14
            drawer.DrawMolecule(mol, highlightAtoms=list(atom_colors), highlightBonds=list(bond_colors),
                                highlightAtomColors=atom_colors, highlightBondColors=bond_colors)
            drawer.FinishDrawing()
            ax.imshow(Image.open(BytesIO(drawer.GetDrawingText())))
        else:
            ax.imshow(Draw.MolToImage(mol, size=(720, 355)))
        label = "Bitopertin" if row.role == "reference" else f"Candidate {int(row.rank)}"
        ax.set_title(f"{label}   ·   {row.molecule_id}", loc="left", fontweight="bold", fontsize=10)
        counts.append({
            "role": row.role, "molecule_id": row.molecule_id, "formula": rdMolDescriptors.CalcMolFormula(mol),
            "aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(mol),
            "aliphatic_rings": rdMolDescriptors.CalcNumAliphaticRings(mol),
            "amide_groups": Fragments.fr_amide(mol), "ether_groups": Fragments.fr_ether(mol),
            "nitrile_groups": Fragments.fr_nitrile(mol), "sulfonamide_groups": Fragments.fr_sulfonamd(mol),
            "sulfone_groups": Fragments.fr_sulfone(mol), "scaffold": row.scaffold,
        })
        if template is not None:
            counts[-1].update({
                "candidate_motif_smiles": shared_smiles,
                "candidate_motif_present": mol.HasSubstructMatch(template),
                "highlighted_motif_atoms": len(matched),
                "highlighted_substituent_atoms": mol.GetNumHeavyAtoms() - len(matched) if matched else 0,
            })
    if template is not None:
        fig.legend(handles=[
            Patch(facecolor=common_color, label=f"Shared motif ({template.GetNumHeavyAtoms()} heavy atoms)"),
            Patch(facecolor=substituent_color, label="Substituents outside the shared motif"),
        ], loc="outside lower center", ncols=2, fontsize=9)
    pd.DataFrame(counts).to_csv(folder / "structure_features.csv", index=False)
    finish(fig, "structures.png", folder)


def main():
    style()
    OUT.mkdir(exist_ok=True)
    representatives = pd.read_csv(SCREEN / "representatives.csv").sort_values("rank")
    model_figure()
    screen_figure(representatives)
    structure_figure(representatives)


if __name__ == "__main__":
    main()
