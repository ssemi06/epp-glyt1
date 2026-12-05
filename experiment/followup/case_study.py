"""Draw the rank-one candidate, its measured training neighbor, and bitopertin."""
from io import BytesIO
import json
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import pandas as pd
from PIL import Image
from rdkit import Chem, DataStructs
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parent
FULL = EXPERIMENT / "full_library"
sys.path.insert(0, str(FULL))
from select_features import MORGAN, make_reference_data

NEIGHBOR_COLOR = (0.50, 0.84, 0.79)
REFERENCE_COLOR = (1.00, 0.79, 0.46)
PATTERNS = {
    "N-methylimidazole sulfonamide": ("[CH3]n1cnc(S(=O)(=O)N)c1", "neighbor"),
    "Trifluoromethylphenyl": ("FC(F)(F)c1ccccc1", "neighbor"),
    "N-acylpiperazine": ("O=C-N1CCNCC1", "reference"),
}


def exact_motifs(mols):
    matches = {role: {} for role in mols}
    for name, (smarts, partner) in PATTERNS.items():
        query = Chem.MolFromSmarts(smarts)
        for role, mol in mols.items():
            found = mol.GetSubstructMatches(query)
            if len(found) != int(role in {"candidate", partner}):
                raise ValueError(f"Unexpected number of matches for {name} in {role}")
            if found:
                atoms = found[0]
                bonds = [mol.GetBondBetweenAtoms(atoms[b.GetBeginAtomIdx()], atoms[b.GetEndAtomIdx()]).GetIdx()
                         for b in query.GetBonds()]
                matches[role][name] = {"atoms": list(atoms), "bonds": bonds}
    return matches


def case_data():
    selection = FULL / "selection"
    reps = pd.read_csv(selection / "representatives_all_models.csv").sort_values("rank")
    candidate = reps.iloc[0]
    assert candidate["rank"] == 1 and candidate.molecule_id == "CHEMBL1314552"
    split = pd.read_csv(EXPERIMENT / "model_results/splits.csv").set_index("molecule_id")
    reference = pd.read_csv(selection / "reference.csv").iloc[0]
    ids = {"candidate": candidate.molecule_id, "neighbor": candidate.nearest_train_id,
           "reference": reference.molecule_id}
    neighbor = split.loc[ids["neighbor"]]
    assert ids["neighbor"] == "CHEMBL4532784" and neighbor.split == "train"
    smiles = {"candidate": candidate.smiles, "neighbor": neighbor.smiles, "reference": reference.smiles}
    mols = {role: Chem.MolFromSmiles(s) for role, s in smiles.items()}
    fps = {role: MORGAN.GetFingerprint(mol) for role, mol in mols.items()}
    train_ids, train_and_reference_fps = make_reference_data()
    sim = DataStructs.BulkTanimotoSimilarity(fps["candidate"], train_and_reference_fps[:-1])
    nearest = [c for c, s in zip(train_ids, sim) if s == max(sim)]
    if nearest != [ids["neighbor"]] or len(train_ids) != (split.split == "train").sum():
        raise ValueError("Training neighbor or its uniqueness changed")
    pairs = []
    for a, b in (("candidate", "neighbor"), ("candidate", "reference"), ("neighbor", "reference")):
        bits_a, bits_b = set(fps[a].GetOnBits()), set(fps[b].GetOnBits())
        intersection, union = len(bits_a & bits_b), len(bits_a | bits_b)
        tanimoto = DataStructs.TanimotoSimilarity(fps[a], fps[b])
        assert math.isclose(tanimoto, intersection / union)
        pairs.append({"roles": [a, b], "molecule_ids": [ids[a], ids[b]], "tanimoto": tanimoto,
                      "shared_on_bits": intersection, "union_on_bits": union})
    assert math.isclose(pairs[0]["tanimoto"], candidate.nearest_train_similarity)
    assert math.isclose(pairs[1]["tanimoto"], candidate.bitopertin_similarity)
    records = pd.read_csv(EXPERIMENT / "data/measurement_audit.csv")
    used = records[(records.molecule_id == ids["neighbor"]) & (records.first_exclusion == "included")]
    assert len(used) == 1
    raw = used.iloc[0]
    assert (raw.standard_relation, raw.standard_units, raw.standard_type) == ("=", "nM", "IC50")
    assert math.isclose(9 - math.log10(float(raw.standard_value)), neighbor.pIC50, abs_tol=1e-8)
    matches = exact_motifs(mols)
    meta = {"rank_one_predictions_pIC50": {"RF": candidate.predicted_pIC50, "Chemprop": candidate.chemprop_pIC50},
            "nearest_train_measurement": {"pIC50": neighbor.pIC50, "IC50_nM": float(raw.standard_value),
                                          "assay_id": raw.assay_id, "document_id": raw.document_id,
                                          "activity_id": int(raw.activity_id)},
            "molecules": {r: {"molecule_id": ids[r], "parent_smiles": s, "heavy_atoms": mols[r].GetNumHeavyAtoms()}
                          for r, s in smiles.items()},
            "training_parent_count": len(train_ids), "tied_training_neighbors": nearest,
            "fingerprint": "Unweighted binary Morgan, radius 2, 2048 bits, achiral, standardized parents.",
            "pairwise_fingerprint_similarity": pairs,
            "depiction": "The three manually chosen exact SMARTS below label local motifs. Colored bonds and atoms "
                         "belong to these matches; other atoms can still share features. The Tanimoto score uses "
                         "the entire parent, independently of the drawing choices. Atom and bond indices are "
                         "zero-based in the supplied parent SMILES.",
            "motifs": {n: {"smarts": s, "candidate_compared_to": r} for n, (s, r) in PATTERNS.items()},
            "motif_matches": matches}
    return mols, meta


def molecule_panel(mol, matches):
    colors, bond_colors = {}, {}
    for name, match in matches.items():
        color = NEIGHBOR_COLOR if PATTERNS[name][1] == "neighbor" else REFERENCE_COLOR
        colors.update(dict.fromkeys(match["atoms"], color))
        bond_colors.update(dict.fromkeys(match["bonds"], color))
    drawer = rdMolDraw2D.MolDraw2DCairo(740, 490)
    options = drawer.drawOptions()
    options.useBWAtomPalette()
    options.padding = 0.06
    options.bondLineWidth = 2.2
    options.maxFontSize = 26
    options.highlightRadius = 0.26
    drawer.DrawMolecule(mol, highlightAtoms=list(colors), highlightBonds=list(bond_colors),
                        highlightAtomColors=colors, highlightBondColors=bond_colors)
    drawer.FinishDrawing()
    return Image.open(BytesIO(drawer.GetDrawingText()))


def plot(mols, meta):
    matches = meta["motif_matches"]
    rdDepictor.Compute2DCoords(mols["candidate"])
    for role, pattern in (("neighbor", "N-methylimidazole sulfonamide"), ("reference", "N-acylpiperazine")):
        # Align the paired motifs to the same positions in candidate coordinates.
        mapping = list(zip(matches["candidate"][pattern]["atoms"], matches[role][pattern]["atoms"]))
        rdDepictor.GenerateDepictionMatching2DStructure(mols[role], mols["candidate"], mapping)
    scores = meta["rank_one_predictions_pIC50"]
    observed = meta["nearest_train_measurement"]
    neighbor_sim, ref_sim = (p["tanimoto"] for p in meta["pairwise_fingerprint_similarity"][:2])
    panels = [
        ("neighbor", "Nearest training molecule", f"Measured pIC₅₀ {observed['pIC50']:.2f}   ·   IC₅₀ {observed['IC50_nM']:.2f} nM",
         f"Tanimoto to candidate   {neighbor_sim:.3f}", "Sulfonyl-linked piperazine"),
        ("candidate", "Rank-one candidate", f"Predicted pIC₅₀   ·   RF {scores['RF']:.2f}   /   Chemprop {scores['Chemprop']:.2f}",
         "Selected by random forest", "Sulfonyl-linked piperidine and phenyl-substituted piperazine"),
        ("reference", "Bitopertin", "Reference compound",
         f"Tanimoto to candidate   {ref_sim:.3f}", "Pyridyl-substituted piperazine"),
    ]
    ink = "#203041"
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.15))
    fig.subplots_adjust(left=.018, right=.985, top=.81, bottom=.235, wspace=.035)
    for ax, (role, title, status, score_note, structure_note) in zip(axes, panels):
        ax.axis("off")
        ax.imshow(molecule_panel(mols[role], matches[role]), aspect="auto")
        ax.text(.5, 1.18, title, transform=ax.transAxes, ha="center", fontsize=15, weight="bold", color=ink)
        ax.text(.5, 1.085, meta["molecules"][role]["molecule_id"], transform=ax.transAxes,
                ha="center", fontsize=12.5, color=ink)
        ax.text(.5, -.005, status, transform=ax.transAxes, ha="center", fontsize=11.2, color=ink, weight="bold")
        ax.text(.5, -.095, score_note, transform=ax.transAxes, ha="center", fontsize=10.2, color=ink)
        ax.text(.5, -.175, structure_note, transform=ax.transAxes, ha="center", fontsize=9, color="#445966")
    fig.legend(handles=[Patch(facecolor=NEIGHBOR_COLOR, label="Candidate + training neighbor motifs"),
                        Patch(facecolor=REFERENCE_COLOR, label="Candidate + bitopertin motif")],
               loc="lower center", bbox_to_anchor=(.5, .026), ncol=2, frameon=False, fontsize=11)
    fig.savefig(HERE / "case_structures.png", dpi=190, facecolor="white", bbox_inches="tight", pad_inches=.15)
    plt.close(fig)


if __name__ == "__main__":
    molecules, evidence = case_data()
    plot(molecules, evidence)
    (HERE / "case_study.json").write_text(json.dumps(evidence, indent=2) + "\n", encoding="utf-8")
