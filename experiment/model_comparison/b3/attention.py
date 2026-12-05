"""Render the last atom-to-molecule attention coefficients for the three original leads."""

import json
import sys
from io import BytesIO

import numpy as np
import pandas as pd
import torch
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, Normalize
from PIL import Image
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D
from torch_geometric.data import Batch

from attentivefp import EXPERIMENT, HERE, configure, digest, forward, load_fitted, molecular_graphs

sys.path.insert(0, str(EXPERIMENT))
from figures import finish, plt, style


@torch.inference_mode()
def readout(model, graph, steps):
    # PyG constructs one directed edge from each atom to the molecule in its readout.
    batch = Batch.from_data_list([graph])
    coefficients = []
    def capture(module, args, output):
        indices = args[0]
        if not torch.equal(indices[0], torch.arange(graph.num_nodes)) or torch.any(indices[1] != 0):
            raise ValueError("Unexpected atom order or readout destination.")
        if output.shape != (graph.num_nodes, 1):
            raise ValueError("Expected one attention head per atom.")
        coefficients.append(output[:, 0].detach().clone())
    base = forward(model, batch)
    hook = model.mol_conv.register_edge_update_forward_hook(capture)
    try:
        observed = forward(model, batch)
    finally:
        hook.remove()
    if not torch.equal(base, observed) or len(coefficients) != steps:
        raise ValueError("Readout capture disagrees with the unmodified model.")
    weights = torch.stack(coefficients)
    if not torch.isfinite(weights).all() or (weights < 0).any() or not torch.allclose(
            weights.sum(dim=1), torch.ones(steps), atol=1e-6, rtol=0):
        raise ValueError("Attention weights do not sum to one per readout step.")
    return observed.item(), weights[-1].numpy()


def main():
    configure()
    model, feat, checkpoint = load_fitted(HERE)
    model.eval()
    path = EXPERIMENT / "full_library/selection/representatives_all_models.csv"
    leads = pd.read_csv(path).sort_values("qualified_rank")
    rows, scores = [], []
    for lead in leads.itertuples(index=False):
        molecule = Chem.MolFromSmiles(lead.smiles)
        graph, = molecular_graphs([lead.smiles], feat)
        estimate, weight = readout(model, graph, model.num_timesteps)
        rows.extend({"molecule_id": lead.molecule_id, "input_smiles": lead.smiles,
                     "atom_index_0based": atom.GetIdx(), "element": atom.GetSymbol(),
                     "readout_step": model.num_timesteps, "attention_weight": float(weight[atom.GetIdx()])}
                    for atom in molecule.GetAtoms())
        scores.append({"molecule_id": lead.molecule_id, "atoms": graph.num_nodes,
                       "attention_sum": float(weight.sum(dtype=float)),
                       "uniform_weight": 1 / graph.num_nodes,
                       "min_weight": float(weight.min()), "max_weight": float(weight.max()),
                       "max_relative_departure_from_uniform": float(np.abs(weight.astype(float) * graph.num_nodes - 1).max()),
                       "predicted_pIC50": estimate * checkpoint["scale"] + checkpoint["mean"]})
    raw = pd.DataFrame(rows)
    raw.to_csv(HERE / "candidate_attention.csv", index=False)
    audit = {"checkpoint_sha256": digest(HERE / "checkpoint.pt"), "representatives_sha256": digest(path),
             "atom_order": "Zero-based RDKit atom indices in the saved input SMILES.",
             "readout_step": model.num_timesteps, "readout_steps": model.num_timesteps,
             "interpretation": "Single-head normalized incoming coefficients to the molecule node in the final readout iteration. Atom embeddings already encode neighbors. Weights have no sign of effect and are not chemical binding evidence.",
             "molecules": scores}
    (HERE / "attention_audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")

    style()
    cmap = LinearSegmentedColormap.from_list("readout", ["#f5f1e7", "#e5bb75", "#ac591e"])
    norm = Normalize(0, raw.attention_weight.max())
    fig, axes = plt.subplots(1, len(leads), figsize=(11, 3.9))
    for ax, row, score in zip(axes, leads.itertuples(index=False), scores, strict=True):
        mol = Chem.MolFromSmiles(row.smiles)
        values = raw.loc[raw.molecule_id.eq(row.molecule_id)]
        colors = {r.atom_index_0based: tuple(cmap(norm(r.attention_weight))[:3])
                  for r in values.itertuples(index=False)}
        drawer = rdMolDraw2D.MolDraw2DCairo(750, 425)
        drawer.drawOptions().useBWAtomPalette()
        drawer.DrawMolecule(mol, highlightAtoms=list(colors), highlightBonds=[], highlightAtomColors=colors)
        drawer.FinishDrawing()
        ax.imshow(Image.open(BytesIO(drawer.GetDrawingText())))
        ax.axis("off")
        ax.set_title(f"{row.molecule_id}   ·   predicted pIC₅₀ {score['predicted_pIC50']:.2f}", loc="left", fontsize=11)
    fig.subplots_adjust(left=.02, right=.99, top=.79, bottom=.22, wspace=.04)
    fig.suptitle("AttentiveFP atom weights in the final molecular readout", x=.018, ha="left", weight="bold")
    cax = fig.add_axes([.31,.12,.38,.029])
    bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    bar.set_label(f"Atom attention at step {model.num_timesteps}  ·  Within-molecule sum = 1", fontsize=9)
    finish(fig, "candidate_attention.png", HERE)


if __name__ == "__main__":
    main()

