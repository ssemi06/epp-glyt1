"""Compare the original three leads and the highest-ranked generated, release-unmatched leads."""
from io import BytesIO
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdDepictor, rdFMCS
from rdkit.Chem.Draw import rdMolDraw2D
from PIL import Image

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from figures import INK, finish, style

T2 = ["glyt2_rf_pIC50", "glyt2_chemprop_pIC50", "delta_rf", "delta_chemprop", "delta_multitask"]
ADMET = ["Solubility_AqSolDB", "Caco2_Wang", "hERG", "CYP3A4_Veith"]
MATCHED_COLOR = (.67, .86, .81)
DIFFERENT_COLOR = (.99, .78, .53)


def diagram(parent, candidates):
    panels = pd.concat([parent.iloc[:1], candidates], ignore_index=True)
    seed = Chem.MolFromSmiles(panels.iloc[0].smiles)
    rdDepictor.Compute2DCoords(seed)
    style()
    ncols = 2 if len(panels) > 1 else 1
    fig, axes = plt.subplots((len(panels)+ncols-1)//ncols, ncols, figsize=(5.2*ncols, 3.35*((len(panels)+ncols-1)//ncols)), squeeze=False)
    for ax in axes.flat:
        ax.axis("off")
    common = []
    for i, row in enumerate(panels.itertuples()):
        ax = axes.flat[i]
        mol = Chem.MolFromSmiles(row.smiles) if i else seed
        match = tuple(range(mol.GetNumAtoms()))
        timed_out = False
        if i:
            result = rdFMCS.FindMCS([seed, mol], atomCompare=rdFMCS.AtomCompare.CompareElements,
                                   bondCompare=rdFMCS.BondCompare.CompareOrderExact, ringMatchesRingOnly=True,
                                   completeRingsOnly=True, timeout=10)
            query = Chem.MolFromSmarts(result.smartsString)
            match = mol.GetSubstructMatch(query)
            if len(match) != result.numAtoms:
                raise ValueError("Shared fragment does not map to a generated parent")
            atom_map = list(zip(seed.GetSubstructMatch(query), match, strict=True))
            alignment = rdDepictor.ConstrainedDepictionParams()
            alignment.alignOnly = True
            rdDepictor.GenerateDepictionMatching2DStructure(mol, seed, atom_map, params=alignment)
            timed_out = result.canceled
        matched = set(match)
        all_atoms = list(range(mol.GetNumAtoms()))
        colors = {a: MATCHED_COLOR if a in matched else DIFFERENT_COLOR for a in all_atoms}
        drawer = rdMolDraw2D.MolDraw2DCairo(690, 325)
        drawer.DrawMolecule(mol, highlightAtoms=all_atoms if i else [],
                            highlightBonds=[], highlightAtomColors=colors if i else {})
        drawer.FinishDrawing()
        ax.imshow(Image.open(BytesIO(drawer.GetDrawingText())))
        label = "Seed" if i == 0 else f"Generated rank {i}"
        ax.set_title(f"{label}   {row.molecule_id}", fontsize=11, color=INK, fontweight="bold", loc="left")
        common.append({"molecule_id": row.molecule_id, "heavy_atoms": mol.GetNumHeavyAtoms(),
                       "mapped_atoms_shared_with_seed": len(match), "search_timed_out": timed_out})
    fig.subplots_adjust(left=.035, right=.98, top=.90, bottom=.10, wspace=.10, hspace=.25)
    fig.text(.035,.025,"Generated structures: green atoms map to a common substructure with the seed; orange atoms are outside this match.",fontsize=9,color=INK)
    finish(fig, "generated_structures.png", HERE)
    pd.DataFrame(common).to_csv(HERE / "shared_substructures.csv", index=False)


def main():
    seed_table = pd.read_csv(EXP / "full_library/selection/representatives_all_models.csv",
                             usecols=["qualified_rank", "molecule_id", "smiles", "predicted_pIC50", "chemprop_pIC50"]).sort_values("qualified_rank")
    seed_table = seed_table.merge(pd.read_csv(HERE / "chembl_benchmark.csv.gz", usecols=["molecule_id", "sa_score"]),
                                  on="molecule_id", validate="one_to_one")
    old = seed_table.merge(pd.read_csv(EXP / "glyt2_selectivity/representatives.csv", usecols=["molecule_id", *T2]),
                           on="molecule_id", validate="one_to_one")
    old = old.merge(pd.read_csv(EXP / "admet_full/predictions.csv.gz", usecols=["molecule_id", *ADMET]),
                    on="molecule_id", validate="one_to_one")
    chosen = pd.read_csv(HERE / "novel_representatives.csv")
    details = pd.read_csv(HERE / "profiles.csv.gz", usecols=["molecule_id", *T2, *ADMET])
    new = chosen.merge(details, on="molecule_id", validate="one_to_one", sort=False)
    if len(old) != 3 or len(new) != len(chosen) or len(new) > 3 or old.molecule_id.iloc[0] != "CHEMBL1314552":
        raise ValueError("Unexpected number or identity of comparison structures")
    columns = ["molecule_id", "smiles", "predicted_pIC50", "chemprop_pIC50", "sa_score", *T2, *ADMET]
    combined = pd.concat([old[columns].assign(cohort="ChEMBL", cohort_rank=range(1, len(old)+1)),
                          new[columns].assign(cohort="generated_release_unmatched", cohort_rank=range(1, len(new)+1))])
    if not np.isfinite(combined.select_dtypes("number")).all().all():
        raise ValueError("Comparison lacks a numeric prediction")
    combined.to_csv(HERE / "lead_profiles.csv", index=False)
    diagram(old, new)


if __name__ == "__main__":
    main()
