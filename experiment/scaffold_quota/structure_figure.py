"""Draw each W13 candidate with its own highlighted and isolated Murcko scaffold."""

import csv
import gzip
import io
import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.Scaffolds import MurckoScaffold

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "full_library"))
from funnel_figure import INK, MUTED, RULE, TEAL, korean_font


def panel():
    with (HERE / "representatives.csv").open(encoding="utf-8", newline="") as handle:
        selected = sorted((r for r in csv.DictReader(handle) if r["scenario"] == "ro5_cap3"),
                          key=lambda r: int(r["panel_rank"]))
    ids = {r["molecule_id"] for r in selected}
    if len(ids) != 3 or [r["panel_rank"] for r in selected] != ["1", "2", "3"]:
        raise ValueError("Expected three primary ranked candidates")
    with gzip.open(HERE.parent / "full_library/selection/qualified.csv.gz", "rt",
                   encoding="utf-8", newline="") as handle:
        parents = {r["molecule_id"]: r for r in csv.DictReader(handle) if r["molecule_id"] in ids}
    for row in selected:
        parent = parents[row["molecule_id"]]
        if row["scaffold"] != parent["scaffold"]:
            raise ValueError(f"Stored scaffold keys differ for {row['molecule_id']}")
        yield row, parent["smiles"]


def extract(parent, expected):
    rdDepictor.Compute2DCoords(parent)
    for atom in parent.GetAtoms():
        atom.SetIntProp("_parentIndex", atom.GetIdx())
    scaffold = MurckoScaffold.GetScaffoldForMol(parent)
    Chem.RemoveStereochemistry(scaffold)
    if Chem.MolToSmiles(scaffold, isomericSmiles=False) != expected:
        raise ValueError("Extracted Murcko scaffold differs from the stored grouping key")
    atoms = [atom.GetIntProp("_parentIndex") for atom in scaffold.GetAtoms()]
    matches = parent.GetSubstructMatches(scaffold, useChirality=False, uniquify=False)
    if tuple(atoms) not in matches:
        raise ValueError("Extracted atom indices do not form a typed scaffold embedding")
    bonds = []
    for bond in scaffold.GetBonds():
        original = parent.GetBondBetweenAtoms(atoms[bond.GetBeginAtomIdx()], atoms[bond.GetEndAtomIdx()])
        if original is None or original.GetBondType() != bond.GetBondType():
            raise ValueError("Bond identity changed in the reported scaffold")
        bonds.append(original.GetIdx())
    # Preserve the same orientation when drawing the scaffold in isolation.
    coords = Chem.Conformer(scaffold.GetNumAtoms())
    coords.Set3D(False)
    for core_index, parent_index in enumerate(atoms):
        coords.SetAtomPosition(core_index, parent.GetConformer().GetAtomPosition(parent_index))
    scaffold.RemoveAllConformers()
    scaffold.AddConformer(coords)
    return scaffold, atoms, bonds


def molecule_image(mol, atoms=(), bonds=()):
    draw = rdMolDraw2D.MolDraw2DCairo(1440, 560)
    opt = draw.drawOptions()
    opt.useBWAtomPalette()
    opt.padding = .055
    opt.fixedBondLength = 84
    opt.fixedFontSize = 46
    opt.bondLineWidth = 5
    opt.highlightBondWidthMultiplier = 8
    shade = (.55, .85, .80)
    draw.DrawMolecule(mol, highlightAtoms=list(atoms), highlightBonds=list(bonds),
                      highlightAtomColors=dict.fromkeys(atoms, shade),
                      highlightBondColors=dict.fromkeys(bonds, shade),
                      highlightAtomRadii=dict.fromkeys(atoms, .29))
    draw.FinishDrawing()
    return plt.imread(io.BytesIO(draw.GetDrawingText()), format="png")


def render(directory):
    title = "GlyT1 후보별 Bemis–Murcko 골격"
    width, height = 792, 490
    plt.rcParams.update({"font.family": korean_font(), "pdf.fonttype": 42, "text.color": INK})
    fig = plt.figure(figsize=(width / 72, height / 72), facecolor="white")
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, width), ylim=(height, 0))
    ax.axis("off")
    ax.text(22, 35, title, fontsize=23, weight="bold")
    ax.text(22, 59, "왼쪽의 청록색 원자와 결합이 오른쪽에 표시한 골격을 이룬다. 각 쌍의 구조는 같은 방향에서 그렸다.",
            fontsize=12, color=MUTED)
    ax.text(22, 90, "최종 후보", fontsize=12, weight="bold")
    ax.text(309, 90, "표준화한 모분자", fontsize=13, weight="bold", ha="center", color=TEAL)
    ax.text(613, 90, "추출된 골격", fontsize=13, weight="bold", ha="center")
    row_height = 124
    ax.plot([22, width - 22], [100, 100], color=RULE, lw=1)
    checks = []
    for index, (row, smiles) in enumerate(panel()):
        parent = Chem.MolFromSmiles(smiles)
        start = 101 + index * row_height
        core, atoms, bonds = extract(parent, row["scaffold"])
        ax.text(22, start + 40, f"{row['panel_rank']}위", fontsize=11, color=MUTED)
        ax.text(22, start + 60, row["molecule_id"], fontsize=13, weight="bold")
        ax.text(22, start + 82, f"골격 중원자 {len(atoms)}개", fontsize=10.5)
        ax.text(22, start + 98, f"골격 결합 {len(bonds)}개", fontsize=10.5)
        ax.plot([22, width - 22], [start + row_height - 1] * 2, color=RULE, lw=.75)
        for left, right, image in [
            (149, 467, molecule_image(parent, atoms, bonds)),
            (469, 768, molecule_image(core)),
        ]:
            inset = fig.add_axes((left / width, 1 - (start + row_height - 3) / height,
                                  (right - left) / width, (row_height - 5) / height))
            inset.imshow(image)
            inset.axis("off")
        checks.append({"panel_rank": row["panel_rank"], "molecule_id": row["molecule_id"],
                       "parent_smiles": smiles, "scaffold": row["scaffold"],
                       "parent_heavy_atoms": parent.GetNumHeavyAtoms(), "scaffold_heavy_atoms": len(atoms),
                       "parent_bonds": parent.GetNumBonds(), "scaffold_bonds": len(bonds),
                       "highlight_parent_atom_indices_0based": " ".join(map(str, atoms)),
                       "highlight_parent_bond_indices_0based": " ".join(map(str, bonds))})
    fig.savefig(directory / "scaffold_structures.pdf", dpi=300,
                metadata={"Title": title, "CreationDate": None, "ModDate": None})
    fig.savefig(directory / "scaffold_structures.png", dpi=300)
    plt.close(fig)
    with (directory / "structure_checks.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=checks[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(checks)


if __name__ == "__main__":
    with TemporaryDirectory(dir=HERE) as tmp_dir:
        folder = Path(tmp_dir)
        render(folder)
        for name in ("scaffold_structures.pdf", "scaffold_structures.png", "structure_checks.csv"):
            os.replace(folder / name, HERE / name)
