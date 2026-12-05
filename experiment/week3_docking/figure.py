"""Show real GNINA pose recovery, same-assay controls and week-1 candidate scores."""

import argparse
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from figures import BLUE, INK, OCHRE, TEAL, finish, style
from assess_pose import read_poses


def overlay(ax, native, top_pose):
    xyz = native.GetConformer().GetPositions()
    origin = xyz.mean(axis=0)
    # One orthographic camera from the native molecule; apply it unchanged to both poses.
    _, _, axes = np.linalg.svd(xyz - origin, full_matrices=False)
    basis = axes[:2].T
    for axis in basis.T:
        if axis[np.abs(axis).argmax()] < 0:
            axis *= -1
    for mol, color, linewidth, linestyle, opacity in (
            (native, TEAL, 3.1, "solid", .85), (top_pose, OCHRE, 1.7, "dashed", 1.0)):
        screen = (mol.GetConformer().GetPositions() - origin) @ basis
        lines = [screen[[b.GetBeginAtomIdx(), b.GetEndAtomIdx()]] for b in mol.GetBonds()]
        ax.add_collection(LineCollection(lines, colors=color, linewidths=linewidth,
                                         linestyles=linestyle, alpha=opacity))
        ax.scatter(*screen.T, s=8, color=color, linewidth=0)
    ax.autoscale()
    ax.margins(.12)
    ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")


def render(folder=HERE):
    folder = Path(folder)
    table = pd.read_csv(folder / "top_poses.csv")
    summary = json.loads((folder / "summary.json").read_text(encoding="utf8"))
    native, = read_poses(HERE / "structure/iclepertin_native.sdf")
    top_pose = read_poses(folder / "poses/iclepertin.sdf")[0]
    style()
    fig = plt.figure(figsize=(13.2, 4.7))
    grid = fig.add_gridspec(1, 3, left=.04, right=.982, bottom=.22, top=.72,
                            width_ratios=[1.05, 1, 1], wspace=.54)
    chem, controls, candidates = (fig.add_subplot(grid[0, i]) for i in range(3))
    fig.suptitle("Can docking distinguish measured GlyT1 inhibitors?", x=.04, y=.978,
                 ha="left", fontsize=17, fontweight="bold")
    chem.set_title("Iclepertin redocking", loc="left", fontweight="bold", fontsize=12, pad=25)
    overlay(chem, native, top_pose)
    chem.legend(handles=[
        Line2D([], [], color=TEAL, linewidth=3.1, label="9J8D native"),
        Line2D([], [], color=OCHRE, linewidth=1.7, linestyle="--", label="GNINA pose 1"),
    ], loc="upper left", bbox_to_anchor=(0, 1.075), ncols=2, borderaxespad=0, fontsize=9,
                handlelength=1.5, columnspacing=1.2)
    chem.text(.0, -.09, f"Pose 1 RMSD  {summary['redocking_top_pose_rmsd_A']:.2f} Å",
              transform=chem.transAxes, fontweight="bold", fontsize=10)
    chem.text(.0, -.19, "Heavy atoms in the same receptor frame", transform=chem.transAxes,
              color="#536675", fontsize=9)

    controls.set_title("Measured uptake controls", loc="left", fontweight="bold", fontsize=12, pad=25)
    control_rows = table.loc[table.role.isin(["strong", "weak"])]
    ticklabels = []
    for y, (_, pair) in enumerate(control_rows.groupby("control_pair", sort=True)):
        strong, weak = pair.set_index("role").loc[["strong", "weak"]].itertuples()
        controls.plot([strong.CNNaffinity, weak.CNNaffinity], [y - .075, y + .075],
                      color="#ABB9C1", linewidth=1.6, zorder=1)
        controls.scatter(strong.CNNaffinity, y - .075, marker="o", s=68, color=TEAL, edgecolor="white", zorder=3)
        controls.scatter(weak.CNNaffinity, y + .075, marker="D", s=48, color=OCHRE, edgecolor="white", zorder=3)
        ticklabels.append(f"{strong.observed_ic50_nM:.0f} / {weak.observed_ic50_nM:.0f} nM")
    controls.set(yticks=range(len(ticklabels)), yticklabels=ticklabels, ylim=(2.62, -.62))
    controls.legend(handles=[
        Line2D([], [], marker="o", linestyle="", color=TEAL, label="Strong"),
        Line2D([], [], marker="D", linestyle="", color=OCHRE, label="Weak"),
    ], loc="upper left", bbox_to_anchor=(0, 1.075), ncols=2, borderaxespad=0, handlelength=.7,
                    columnspacing=1.2, fontsize=9)

    candidates.set_title("Week 1 candidates", loc="left", fontweight="bold", fontsize=12, pad=25)
    view_label = "Five distinct parents" if summary["both_gates_pass"] else "Exploratory scores for five parents"
    candidates.text(0, 1.035, view_label, transform=candidates.transAxes, fontsize=9, color="#536675")
    selection = table.loc[table.role.eq("candidate")]
    positions = np.arange(len(selection))
    candidates.scatter(selection.CNNaffinity, positions, s=65, color=BLUE, edgecolor="white", zorder=3)
    candidates.set(yticks=positions, yticklabels=selection.molecule_id, ylim=(len(selection) - .38, -.62))
    xmin, xmax = table.CNNaffinity.min(), table.CNNaffinity.max()
    pad = max((xmax - xmin) * .12, .12)
    for ax in (controls, candidates):
        ax.set(xlim=(xmin - pad, xmax + pad), xlabel="GNINA CNNaffinity")
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
        ax.tick_params(axis="y", length=0, labelsize=9)
        ax.grid(axis="x", color="#E0E5E9", linewidth=.75)
        ax.set_axisbelow(True)
        ax.spines["left"].set_visible(False)

    fig.text(.04, .04, f"Top CNNscore pose per ligand. Stronger controls scored higher in "
             f"{summary['strong_above_weak']} of 9 comparisons ({summary['tied']} ties). "
             f"AUROC {summary['control_auc']:.2f}.",
             fontsize=10, color=INK)
    finish(fig, "docking_validation.png", folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=HERE,
                        help="Folder containing GNINA poses and tables produced by analyze.py.")
    render(parser.parse_args().run_dir)
