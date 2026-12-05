"""Plot structural recovery and fixed-coordinate scoring from saved GNINA results."""

import argparse
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from figures import BLUE, INK, OCHRE, TEAL, finish, style


def render(folder=HERE):
    folder = Path(folder)
    poses = pd.read_csv(folder / "pose_validation.csv")
    summary = pd.read_csv(folder / "structural_summary.csv").set_index("job")
    fixed = pd.read_csv(folder / "fixed_scores.csv")
    threshold = json.loads((HERE / "protocol.json").read_text(encoding="utf8"))["top_pose_max_rmsd_A"]
    previous = pd.read_csv(HERE.parent / "week3_docking/pose_scores.csv")
    previous_top = previous.loc[previous.molecule_id.eq("iclepertin") & previous["mode"].eq(1), "native_rmsd_A"].item()

    style()
    fig, (recovery, diagnostic) = plt.subplots(1, 2, figsize=(11.2, 4.7),
                                              gridspec_kw={"width_ratios": [1.48, 1]})
    fig.subplots_adjust(left=.075, right=.97, top=.79, bottom=.20, wspace=.36)
    fig.suptitle("Human GlyT1 docking validation", x=.016, ha="left", y=.99,
                 fontsize=17, fontweight="bold")
    for job, label, color, shape, offset in (
            ("9j8d_iclepertin", "9J8D · iclepertin", TEAL, "o", -.06),
            ("8wfj_alx5407", "8WFJ · ALX-5407", BLUE, "s", .06)):
        points = poses.loc[poses.job.eq(job)].sort_values("mode")
        if points.empty or points.iloc[0]["mode"] != 1 or len(points) != summary.loc[job, "n_modes"]:
            raise ValueError(f"Missing structural validation results for {job}")
        recovery.scatter(points["mode"] + offset, points.rmsd_A, s=47, color=color, marker=shape,
                         edgecolors="white", linewidths=.6, label=label, zorder=4)
        nearest = points.loc[points.rmsd_A.idxmin()]
        if abs(nearest.rmsd_A - threshold) < .04:
            recovery.annotate(f"{nearest.rmsd_A:.3f} Å",
                              (nearest["mode"] + offset, nearest.rmsd_A), xytext=(13, -18),
                              textcoords="offset points", fontsize=8.5, color=color,
                              arrowprops={"arrowstyle": "-", "color": color, "linewidth": .7})
    recovery.scatter([1], [previous_top], s=63, marker="x", linewidths=1.7, color=INK,
                     label="Week 3 · 9J8D rank 1", zorder=5)
    recovery.axhspan(0, threshold, color=TEAL, alpha=.065, zorder=0)
    recovery.axhline(threshold, color=TEAL, linewidth=1, ls="--", zorder=1)
    xmax = int(poses["mode"].max())
    recovery.text(xmax + .27, threshold, f"{threshold:g} Å", color=TEAL, ha="right", va="bottom",
                  fontsize=9, bbox={"facecolor": "white", "edgecolor": "none", "pad": 1, "alpha": .84})
    recovery.set(xlabel="GNINA pose rank by CNNscore", ylabel="Heavy-atom RMSD to experiment (Å)",
                 xlim=(.5, xmax + .5), xticks=range(1, xmax + 1),
                 ylim=(0, 1.16 * max(poses.rmsd_A.max(), previous_top, threshold)))
    recovery.yaxis.set_major_locator(MaxNLocator(nbins=6))
    recovery.set_title("Recovery of the experimental pose", loc="left", fontweight="bold", pad=10)
    recovery.legend(loc="upper left", bbox_to_anchor=(-.02, -.18), ncols=3, handlelength=1,
                    columnspacing=1, handletextpad=.35, borderaxespad=0, fontsize=8.5)
    recovery.grid(axis="y", color="#DEE5EA", linewidth=.7)
    recovery.set_axisbelow(True)

    order = ["native_9J8D", *(f"archived_mode_{i}" for i in range(1, 6))]
    fixed = fixed.set_index("pose").loc[order]
    diagnostic.axhspan(-.48, .48, color=OCHRE, alpha=.065)
    for y, (_, row) in enumerate(fixed.iterrows()):
        color = OCHRE if y == 0 else BLUE
        diagnostic.hlines(y, 0, row.CNNscore, color=color, alpha=.46, linewidth=1.5, zorder=2)
        diagnostic.scatter(row.CNNscore, y, color=color, s=47, edgecolor="white", linewidth=.6, zorder=3)
        right = row.CNNscore < .91
        diagnostic.annotate(f"{row.CNNscore:.3f}", (row.CNNscore, y),
                            xytext=(6 if right else -6, 0), textcoords="offset points",
                            ha="left" if right else "right", va="center", fontsize=9, color=INK)
    diagnostic.set(yticks=range(len(fixed)), yticklabels=["Experimental", *(f"Week 3 pose {i}" for i in range(1, 6))],
                   ylim=(len(fixed) - .55, -.55), xlim=(0, 1.02), xlabel="CNNscore at fixed coordinates")
    diagnostic.spines["left"].set_visible(False)
    diagnostic.tick_params(axis="y", length=0)
    diagnostic.grid(axis="x", color="#DEE5EA", linewidth=.7)
    diagnostic.set_axisbelow(True)
    diagnostic.set_title("9J8D · six fixed iclepertin poses", loc="left", fontweight="bold", pad=10)
    native_rank = int(fixed.loc["native_9J8D", "fixed_score_rank"])
    diagnostic.text(0, -.18, f"Experimental pose ranks {native_rank} of {len(fixed)} by CNNscore.",
                    color=INK, fontsize=9, transform=diagnostic.transAxes, va="top")
    finish(fig, "validation.png", folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=HERE)
    render(parser.parse_args().run_dir)
