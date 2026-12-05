"""Plot the experimental and CNNscore rank-1 ALX-5407 poses in the 8WFJ frame."""

import csv
import gzip
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "docking_validation_followup"
STRUCTURE = SOURCE / "second_structure"
sys.path[:0] = [str(HERE.parent), str(SOURCE), str(HERE.parent / "week3_docking")]
from figures import BLUE, OCHRE, finish, style
from second_structure.assess import alx_pose_rmsds
from assess_pose import read_poses
from prepare_structure import cif_rows


def validated_poses():
    native_file = STRUCTURE / "alx5407_native.sdf"
    docked_file = SOURCE / "poses" / "8wfj_alx5407.sdf"
    native, = read_poses(native_file)
    docked = read_poses(docked_file)
    scores = [float(pose.GetProp("CNNscore")) for pose in docked]
    if len(scores) != 10 or scores[0] <= max(scores[1:]):
        raise ValueError("Expected ten poses with a unique top CNNscore at mode 1")

    with gzip.open(STRUCTURE / "8wfj.cif.gz", "rt", encoding="utf-8") as stream:
        atoms = cif_rows(stream.read(), "atom_site")
    deposited = [a for a in atoms if a["pdbx_PDB_model_num"] == "1"
                 and a["auth_asym_id"] == "A" and a["auth_seq_id"] == "701"
                 and a["label_comp_id"] == "W5F" and a["type_symbol"] != "H"]
    coords = np.array([[float(a[f"Cartn_{axis}"]) for axis in "xyz"] for a in deposited])
    if (len(deposited) != 29 or [a["type_symbol"] for a in deposited] !=
            [atom.GetSymbol() for atom in native.GetAtoms()] or
            not np.array_equal(coords, native.GetConformer().GetPositions())):
        raise ValueError("Native heavy atoms must match the original 8WFJ coordinates exactly")

    rmsd = alx_pose_rmsds(native_file, docked_file)[0]
    with (SOURCE / "pose_validation.csv").open(encoding="utf-8-sig", newline="") as stream:
        archived, = [r for r in csv.DictReader(stream) if r["job"] == "8wfj_alx5407" and r["mode"] == "1"]
    if (abs(scores[0] - float(archived["CNNscore"])) > 1e-8 or
            abs(rmsd - float(archived["rmsd_A"])) > 1e-6):
        raise ValueError("The archived mode 1 score or receptor-frame RMSD does not match")
    return native, docked[0], rmsd, scores[0]


def render():
    native, top, rmsd, score = validated_poses()
    style()
    fig, axes = plt.subplots(1, 2, figsize=(9.3, 4.2), sharex=True)
    fig.subplots_adjust(left=.10, right=.98, top=.73, bottom=.17, wspace=.28)
    fig.suptitle("ALX-5407 redocking in human GlyT1 (8WFJ)", x=.045, y=.98,
                 ha="left", fontsize=16, fontweight="bold")
    fig.text(.045, .866, f"3D heavy-atom RMSD {rmsd:.3f} Å   ·   29 heavy atoms   ·   CNNscore {score:.3f}")
    legend = []
    for ligand, label, color, line, width, marker, filled in (
        (native, "Cryo-EM pose (3.35 Å resolution)", BLUE, "solid", 2.5, "o", True),
        (top, "GNINA pose (CNNscore rank 1)", OCHRE, "dashed", 1.7, "s", False),
    ):
        xyz = ligand.GetConformer().GetPositions()
        bonds = np.array([(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in ligand.GetBonds()])
        for ax, vertical in zip(axes, (1, 2)):
            xy = xyz[:, [0, vertical]]
            ax.add_collection(LineCollection(xy[bonds], colors=color, linewidths=width,
                                             linestyles=line, zorder=2 if filled else 3))
            ax.scatter(*xy.T, marker=marker, s=14, edgecolors=color, linewidths=.8,
                       facecolors=color if filled else "none", zorder=4)
            ax.update_datalim(xy)
        legend.append(Line2D([], [], label=label, color=color, linestyle=line, lw=width,
                             marker=marker, markerfacecolor=color if filled else "none", markersize=4))
    for ax, vertical in zip(axes, ("Y", "Z")):
        ax.autoscale_view()
        ax.margins(x=.07, y=.12)
        ax.set(aspect="equal", xlabel="PDB X (Å)", ylabel=f"PDB {vertical} (Å)")
        ax.xaxis.set_major_locator(MultipleLocator(4))
        ax.yaxis.set_major_locator(MultipleLocator(4))
    fig.legend(handles=legend, loc="upper left", bbox_to_anchor=(.036, .843), ncol=2,
               handlelength=2.6, columnspacing=2)
    fig.text(.045, .025, "Orthogonal projections of the deposited receptor frame. RMSD uses all three axes without fitting the ligands.",
             fontsize=8.5)
    finish(fig, "redocking_pose_overlay.png", HERE)
    print(f"Verified native vs mmCIF: 29 identical heavy-atom coordinates; "
          f"CNNscore {score:.10f}; receptor-frame RMSD {rmsd:.12f} Å.")


if __name__ == "__main__":
    render()
