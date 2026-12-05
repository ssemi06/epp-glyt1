"""Evaluate the frozen F-1 control gate on raw 8WFJ GNINA search outputs."""

import argparse
import hashlib
import json
import sys
from itertools import combinations, product
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
WEEK3 = EXP / "week3_docking"
FOLLOWUP = EXP / "docking_validation_followup"
sys.path.insert(0, str(WEEK3))
sys.path.insert(0, str(EXP))
from docking_8wfj.run_gnina import verify
from figures import INK, OCHRE, TEAL, finish, plt, style
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
from week3_docking.analyze import pose_scores


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def comparison_rows(control_scores, strong_ids):
    strong = control_scores.loc[control_scores.molecule_id.isin(strong_ids)]
    weak = control_scores.loc[~control_scores.molecule_id.isin(strong_ids)]
    rows = []
    for a, b in product(strong.itertuples(index=False), weak.itertuples(index=False)):
        delta = a.CNNaffinity - b.CNNaffinity
        rows.append({
            "strong_id": a.molecule_id, "weak_id": b.molecule_id,
            "strong_pair": a.pair, "weak_pair": b.pair, "matched_pair": a.pair == b.pair,
            "delta_CNNaffinity": delta, "auc_credit": 1.0 if delta > 0 else 0.5 if delta == 0 else 0.0,
        })
    return pd.DataFrame(rows)


def gate_metrics(comparisons, protocol):
    auc = float(comparisons.auc_credit.mean())
    matched = comparisons.loc[comparisons.matched_pair]
    wins = int(matched.delta_CNNaffinity.gt(0).sum())
    passed = wins >= protocol["required_matched_wins"] and auc >= protocol["minimum_control_auc"]
    return {"auc": auc, "matched_wins": wins, "functional_gate_passed": passed}


def label_permutations(controls, protocol):
    """Enumerate both unrestricted 2+2 assignments and the subset preserving one of each per pair."""
    actual = frozenset(controls.loc[controls.role.eq("strong"), "molecule_id"])
    rows = []
    for labels in combinations(controls.molecule_id, 2):
        comparisons = comparison_rows(controls, labels)
        paired = bool(controls.loc[controls.molecule_id.isin(labels), "pair"].is_unique)
        rows.append({
            "assigned_strong_1": labels[0], "assigned_strong_2": labels[1],
            "observed_labels": frozenset(labels) == actual, "preserves_pairs": paired,
            **gate_metrics(comparisons, protocol),
        })
    permutations = pd.DataFrame(rows)
    observed, = permutations.loc[permutations.observed_labels, "auc"]
    diagnostics = {}
    for name, table in [("unrestricted", permutations), ("within_pairs", permutations.loc[permutations.preserves_pairs])]:
        diagnostics[name] = {
            "assignments": len(table), "auc_at_least_observed": int(table.auc.ge(observed).sum()),
            "auc_one_sided_fraction": float(table.auc.ge(observed).mean()),
            "auc_at_least_cutoff": int(table.auc.ge(protocol["minimum_control_auc"]).sum()),
            "joint_pass_assignments": int(table.functional_gate_passed.sum()),
        }
    return permutations, diagnostics


def plot_controls(controls, comparisons, summary, folder):
    style()
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.4, 3.6), layout="constrained",
                                      gridspec_kw={"width_ratios": [1.15, 1]})
    for i, row in enumerate(controls.itertuples(index=False)):
        color = TEAL if row.role == "strong" else OCHRE
        left.scatter(row.CNNaffinity, i, color=color, s=60, zorder=3)
        left.annotate(f"{row.CNNaffinity:.3f}", (row.CNNaffinity, i),
                      xytext=(7, 0), textcoords="offset points", va="center", fontsize=9)
    left.set_yticks(range(len(controls)), [
        f"{r.molecule_id}  ·  {r.ic50_nM:g} nM" for r in controls.itertuples(index=False)
    ], fontsize=8)
    left.set_ylim(len(controls) - 0.5, -0.5)
    lo, hi = controls.CNNaffinity.min(), controls.CNNaffinity.max()
    span = max(hi - lo, 0.5)
    left.set_xlim(lo - 0.15 * span, hi + 0.43 * span)
    left.axhline(1.5, color="#CCD3D6", linewidth=1)
    left.set(xlabel="Top-pose CNNaffinity (higher favors strong)")
    left.set_title("Measured IC₅₀ and docking score", loc="left", weight="bold", fontsize=11)
    left.grid(axis="x", color="#E5E9EC", zorder=0)

    for label, color in [("Strong control", TEAL), ("Weak control", OCHRE)]:
        left.scatter([], [], color=color, label=label, s=36)
    left.legend(loc="upper left", bbox_to_anchor=(0, -0.18), ncol=2, fontsize=8, borderaxespad=0)
    strong = controls.loc[controls.role.eq("strong"), "molecule_id"].tolist()
    weak = controls.loc[controls.role.eq("weak"), "molecule_id"].tolist()
    credits = comparisons.pivot(index="strong_id", columns="weak_id", values="auc_credit").loc[strong, weak]
    right.imshow(credits, vmin=0, vmax=1, cmap=ListedColormap(["#F1D7BC", "#E5E9EC", "#BADEDA"]))
    for r in comparisons.itertuples(index=False):
        x, y = weak.index(r.weak_id), strong.index(r.strong_id)
        if r.matched_pair:
            right.add_patch(Rectangle((x - 0.46, y - 0.46), 0.92, 0.92, ec=INK, lw=1.6, fill=False))
        right.text(x, y, f"{r.delta_CNNaffinity:+.3f}", ha="center", va="center", weight="bold")
    right.set_xticks(range(2), weak, fontsize=8)
    right.set_yticks(range(2), strong, fontsize=8)
    right.set_ylabel("Strong control")
    right.set_title("CNNaffinity difference (strong − weak)", loc="left", weight="bold", fontsize=11)
    right.set_xlabel("Weak control   ·   Outline = matched pair", fontsize=9)
    fig.suptitle(f"8WFJ functional controls    |    AUROC {summary['auc']:.3f}    ·    "
                 f"{summary['matched_wins']} / 2 matched wins", ha="left", x=0.01, weight="bold", fontsize=13)
    finish(fig, "validation.png", folder)


def read_searches(run_dir, protocol, panel):
    manifest = verify(run_dir)
    controls = panel.set_index("molecule_id")
    flags = protocol["flags"]
    search = {k + "_angstrom": [flags[flags.index(f"--{k}_{axis}") + 1] for axis in "xyz"]
              for k in ["center", "size"]}
    search["num_modes"] = flags[flags.index("--num_modes") + 1]
    rows = []
    for job in manifest["jobs"]:
        identifier = job["id"]
        if identifier in controls.index:
            path = FOLLOWUP / "controls" / controls.loc[identifier, "sdf_file"]
        else:
            path = WEEK3 / "panels" / f"{identifier}.sdf"
        modes = pose_scores(run_dir, identifier, path, search)
        if len(modes) != job["sdf_records"]:
            raise ValueError(f"Pose count differs from manifest for {identifier}")
        rows.extend(modes)
    return pd.DataFrame(rows)


def evaluate(run_dir=HERE):
    run_dir = Path(run_dir)
    protocol = json.loads((HERE / "protocol.json").read_text(encoding="utf-8"))
    panel_path = FOLLOWUP / "controls/panel.csv"
    structure_path = FOLLOWUP / "structural_summary.csv"
    for path in [panel_path, structure_path]:
        if sha256(path) != protocol["sources_sha256"][path.relative_to(EXP).as_posix()]:
            raise ValueError(f"Archived evidence changed: {path}")
    panel = pd.read_csv(panel_path).rename(columns={"control_pair": "pair"})
    frozen = pd.DataFrame(protocol["controls"])
    pd.testing.assert_frame_equal(panel[frozen.columns], frozen)
    archived = pd.read_csv(structure_path).set_index("job").loc["8wfj_alx5407"]
    if archived.top_rmsd_A > protocol["top_pose_max_rmsd_A"] or not archived.top_pose_pass:
        raise ValueError("Archived 8WFJ structural prerequisite not satisfied")
    poses = read_searches(run_dir, protocol, panel)
    top = poses.loc[poses["mode"].eq(1)].drop(columns="mode")
    controls = panel[["molecule_id", "pair", "role", "ic50_nM"]].merge(
        top, on="molecule_id", validate="one_to_one", sort=False).sort_values(["pair", "role"])
    strong = controls.loc[controls.role.eq("strong"), "molecule_id"]
    comparisons = comparison_rows(controls, strong)
    summary = gate_metrics(comparisons, protocol)
    permutations, diagnostics = label_permutations(controls, protocol)
    candidates = top.loc[top.molecule_id.isin(protocol["candidate_budget"])].copy()
    if len(candidates) and not summary["functional_gate_passed"]:
        raise ValueError("Candidate searches occurred without a passing functional gate")
    if summary["functional_gate_passed"]:
        stage = "complete" if len(candidates) == len(protocol["candidate_budget"]) else "pending"
    else:
        stage = "stopped_by_functional_gate"
    summary.update({
        "receptor": "8WFJ", "archived_structural_top_rmsd_A": float(archived.top_rmsd_A),
        "control_docked": len(controls), "control_pose_count": int(poses.molecule_id.isin(controls.molecule_id).sum()),
        "strong_weak_comparisons": len(comparisons), "score_ties": int(comparisons.auc_credit.eq(0.5).sum()),
        "minimum_control_auc": protocol["minimum_control_auc"], "required_matched_wins": protocol["required_matched_wins"],
        "permutations": diagnostics, "candidate_stage": stage, "candidate_docked": len(candidates),
        "candidate_pose_count": int(poses.molecule_id.isin(candidates.molecule_id).sum()),
        "candidate_ids_docked": candidates.molecule_id.tolist(),
    })
    poses.to_csv(run_dir / "pose_scores.csv", index=False)
    controls.to_csv(run_dir / "control_top_poses.csv", index=False)
    comparisons.to_csv(run_dir / "control_comparisons.csv", index=False)
    permutations.to_csv(run_dir / "label_permutations.csv", index=False)
    if len(candidates):
        candidates.to_csv(run_dir / "candidate_top_poses.csv", index=False)
    plot_controls(controls, comparisons, summary, run_dir)
    (run_dir / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=HERE, help="Directory containing gnina_runs.json, logs and poses")
    print(json.dumps(evaluate(parser.parse_args().run_dir), indent=2, allow_nan=False))
