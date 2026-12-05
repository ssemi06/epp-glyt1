"""Evaluate 9J8D cognate redocking before opening the two-receptor control panel."""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolAlign

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
F2 = EXP / "docking_engine_comparison"
FOLLOWUP = EXP / "docking_validation_followup"
SOURCE = EXP / "week3_docking/structure"
NATIVE = "iclepertin"

sys.path.insert(0, str(EXP))
from docking_ensemble.run_vina import verify as verify_stage
from docking_engine_comparison.assess import native_pose_rows as alx_rows
from docking_engine_comparison.assess import read_json, require, vina_search
from figures import BLUE, INK, OCHRE, TEAL, finish, plt, style
from week3_docking.assess_pose import pose_rmsds, read_poses


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def search_records(folder, job):
    # Let the shared Vina parser verify all mode IDs, atom types and stdout scores.
    for name, base in (("ligand", HERE), ("receptor", HERE), ("pose", folder), ("log", folder)):
        file = job[name]
        require(sha256(base / file["path"]) == file["sha256"], f"Checksum differs for {file['path']}")
    ligand = {**job["ligand"], "path": str((HERE / job["ligand"]["path"]).resolve())}
    records, template = vina_search(folder, {**job, "ligand": ligand})
    require(len(records) == job["mode_count"], f"Wrong number of modes for {job['id']}")
    return records, template


def native_rows(folder):
    manifest = read_json(folder / "native_engine_manifest.json")
    job, = manifest["jobs"]
    require(job["id"] == NATIVE, "Expected the cognate iclepertin redocking job")
    records, template = search_records(folder, job)
    source = read_json(SOURCE / "manifest.json")
    for name in ("iclepertin_input.sdf", "iclepertin_native.sdf"):
        require(sha256(SOURCE / name) == source["outputs_sha256"][name], f"9J8D input changed: {name}")
    prep = read_json(HERE / "preparation_manifest.json")
    atom_map = HERE / "inputs/atom_map.tsv"
    require(sha256(atom_map) == prep["outputs_sha256"]["inputs/atom_map.tsv"], "9J8D atom map changed")
    mapping = pd.read_csv(atom_map, sep="\t")
    mapping = mapping.loc[mapping.molecule_id.eq(NATIVE) & ~mapping.element.isin(["H", "D"])]
    with (SOURCE / "iclepertin_input.sdf").open("rb") as stream:
        start, = Chem.ForwardSDMolSupplier(stream, removeHs=False)
    reference, = read_poses(SOURCE / "iclepertin_native.sdf")
    base = Chem.RemoveHs(start)
    identity = Chem.MolToSmiles(reference)
    require(Chem.MolToSmiles(base) == identity and Chem.MolToInchiKey(reference) == source["inchi_key"],
            "Iclepertin identity or supplied stereochemistry differs from deposited ligand")
    heavy_indices = [a.GetIdx() for a in start.GetAtoms() if a.GetAtomicNum() != 1]
    lookup = {idx: i for i, idx in enumerate(heavy_indices)}
    require(len(mapping) == len(lookup) == reference.GetNumAtoms() == source["native_heavy_atoms"]
            and set(mapping.sdf_index) == set(lookup) and mapping.pdbqt_serial.is_unique,
            "Expected a bijection over every iclepertin heavy atom")
    for atom in mapping.itertuples():
        require(atom.element == start.GetAtomWithIdx(atom.sdf_index).GetSymbol() and
                np.allclose(start.GetConformer().GetPositions()[atom.sdf_index],
                            template[atom.pdbqt_serial][1], rtol=0, atol=.00055),
                f"Element or input position differs for PDBQT serial {atom.pdbqt_serial}")
    rows = []
    for mode, energy, atoms in records:
        pose = Chem.Mol(base)
        conf = pose.GetConformer()
        for atom in mapping.itertuples():
            conf.SetAtomPosition(lookup[atom.sdf_index], atoms[atom.pdbqt_serial][1])
        Chem.AssignStereochemistryFrom3D(pose, replaceExistingTags=True)
        require(Chem.MolToSmiles(pose) == identity, f"Iclepertin stereochemistry differs in mode {mode}")
        rmsd = rdMolAlign.CalcRMS(pose, reference, maxMatches=1000000, symmetrizeConjugatedTerminalGroups=True)
        rows.append({"engine": "vina", "mode": mode, "affinity_kcal_mol": energy, "rmsd_A": rmsd})
    return rows


def native_rmsds(run_dir):
    """Native 9J8D heavy-atom RMSDs in original Vina order, without ligand fitting."""
    return [row["rmsd_A"] for row in native_rows(Path(run_dir))]


def native_gate(folder, poses, cutoff):
    rows = list(poses)
    top, best = rows[0], min(rows, key=lambda r: r["rmsd_A"])
    job, = read_json(folder / "native_engine_manifest.json")["jobs"]
    gate = {"structural_pass": top["rmsd_A"] <= cutoff, "top_rmsd_A": top["rmsd_A"],
            "cutoff_A": cutoff, "best_mode": best["mode"], "best_rmsd_A": best["rmsd_A"],
            "modes": len(rows), "modes_within_cutoff": sum(r["rmsd_A"] <= cutoff for r in rows),
            "native_pose_sha256": job["pose"]["sha256"], "protocol_sha256": sha256(HERE / "protocol.json")}
    write_json(folder / "native_gate.json", gate)
    return gate


def structural_comparison(new):
    ligand_9j8d = FOLLOWUP / "poses/9j8d_iclepertin.sdf"
    gnina = read_poses(ligand_9j8d)
    scores = [p.GetDoubleProp("CNNscore") for p in gnina]
    require(scores == sorted(scores, reverse=True), "9J8D GNINA archive is not sorted by CNNscore")
    gnina_9j8d = [{"engine": "gnina", "mode": mode, "affinity_kcal_mol": mol.GetDoubleProp("minimizedAffinity"),
                   "rmsd_A": rmsd} for mode, (mol, rmsd) in enumerate(
                       zip(gnina, pose_rmsds(SOURCE / "iclepertin_native.sdf", ligand_9j8d), strict=True), 1)]
    prev = pd.read_csv(FOLLOWUP / "pose_validation.csv").query("job == '9j8d_iclepertin'")
    require(np.allclose(prev.rmsd_A, [r["rmsd_A"] for r in gnina_9j8d], atol=1e-8, rtol=0),
            "Archived 9J8D GNINA RMSDs differ")
    alx_job, = [j for j in read_json(F2 / "engine_manifest.json")["jobs"] if j["id"] == "ALX-5407"]
    records, template = vina_search(F2, alx_job)
    alx = alx_rows(records, template, pd.read_csv(F2 / "inputs/atom_map.tsv", sep="\t"))
    archived = pd.read_csv(F2 / "pose_validation.csv")
    pd.testing.assert_frame_equal(alx, archived, check_exact=False, atol=1e-8, rtol=0)
    current = pd.DataFrame([*new, *gnina_9j8d]).assign(receptor="9J8D", ligand="iclepertin")
    alx = alx.assign(receptor="8WFJ", ligand="ALX-5407")
    return pd.concat([current, alx], ignore_index=True)[["receptor", "ligand", "engine", "mode",
                                                        "affinity_kcal_mol", "rmsd_A"]]


def summarize_structures(frame, cutoff):
    rows = []
    for (receptor, ligand, engine), group in frame.groupby(["receptor", "ligand", "engine"], sort=False):
        top, best = group.iloc[0], group.loc[group.rmsd_A.idxmin()]
        rows.append({"receptor": receptor, "ligand": ligand, "engine": engine, "modes": len(group),
                     "top_rmsd_A": top.rmsd_A, "best_mode": int(best["mode"]), "best_rmsd_A": best.rmsd_A,
                     "modes_within_cutoff": int((group.rmsd_A <= cutoff).sum()),
                     "top_pose_pass": bool(top.rmsd_A <= cutoff)})
    return pd.DataFrame(rows)

def control_panel(protocol):
    panel = pd.read_csv(FOLLOWUP / "controls/panel.csv").rename(columns={"control_pair": "pair"})
    panel = panel[["molecule_id", "pair", "role", "ic50_nM"]]
    pairs = panel.pivot(index="pair", columns="role", values="molecule_id")[["strong", "weak"]]
    require(len(panel) == 4 and set(panel.molecule_id) == set(protocol["controls"])
            and pairs.values.tolist() == protocol["criteria"]["pairs"], "Four controls or paired labels differ")
    return panel


def compare_controls(folder, controls, protocol):
    jobs = read_json(folder / "controls_engine_manifest.json")["jobs"]
    require(len(jobs) == len(controls) and {j["id"] for j in jobs} == set(controls.molecule_id),
            "Incomplete 9J8D control jobs")
    current = {}
    for j in jobs:
        records, _ = search_records(folder, j)
        current[j["id"]] = records[0][1]
    previous = pd.read_csv(F2 / "control_scores.csv").set_index("molecule_id")
    f2jobs = {j["id"]: j for j in read_json(F2 / "engine_manifest.json")["jobs"]}
    data = controls.set_index("molecule_id").copy()
    data["vina_9j8d_kcal_mol"] = pd.Series(current)
    data["vina_8wfj_kcal_mol"] = [vina_search(F2, f2jobs[key])[0][0][1] for key in data.index]
    require(np.allclose(data.vina_8wfj_kcal_mol, previous.loc[data.index, "vina_affinity_kcal_mol"]),
            "8WFJ control energies differ from the F-2 archive")
    data["rank_9j8d"] = data.vina_9j8d_kcal_mol.rank(method="average")
    data["rank_8wfj"] = data.vina_8wfj_kcal_mol.rank(method="average")
    data["ensemble_mean_rank"] = (data.rank_9j8d + data.rank_8wfj) / 2
    data["rank_ensemble"] = data.ensemble_mean_rank.rank(method="average")
    data["measured_rank"] = data.ic50_nM.rank(method="average")
    data.to_csv(folder / "control_scores.csv")
    decisions, metrics = [], {}
    settings = protocol["criteria"]
    for key, column in [("9J8D", "rank_9j8d"), ("8WFJ", "rank_8wfj"), ("ensemble", "rank_ensemble")]:
        comparisons = []
        for strong in data.query("role == 'strong'").itertuples():
            for weak in data.query("role == 'weak'").itertuples():
                gap = getattr(weak, column) - getattr(strong, column)
                comparisons.append({"method": key, "strong_id": strong.Index, "weak_id": weak.Index,
                                    "matched_pair": strong.pair == weak.pair, "rank_gap_weak_minus_strong": gap,
                                    "auc_credit": float(gap > 0) + .5 * (gap == 0)})
        auc = np.mean([c["auc_credit"] for c in comparisons]).item()
        wins = sum(c["matched_pair"] and c["auc_credit"] == 1 for c in comparisons)
        rho = data[column].corr(data.measured_rank, method="spearman")
        metrics[key] = {"auc": auc, "matched_wins": int(wins), "matched_pairs": 2,
                        "score_ties": sum(c["auc_credit"] == .5 for c in comparisons),
                        "spearman_pIC50": None if pd.isna(rho) else float(rho),
                        "functional_pass": auc >= settings["minimum_control_auc"] and wins == settings["required_matched_wins"]}
        decisions.extend(comparisons)
    archived = read_json(F2 / "summary.json")["methods"]["vina"]
    require(metrics["8WFJ"]["auc"] == archived["auc"] and metrics["8WFJ"]["matched_wins"] == archived["matched_wins"],
            "Archived 8WFJ control metrics differ")
    pd.DataFrame(decisions).to_csv(folder / "comparisons.csv", index=False)
    pd.DataFrame.from_dict(metrics, orient="index").to_csv(folder / "metrics.csv", index_label="method")
    between = data.rank_9j8d.corr(data.rank_8wfj, method="spearman")
    return metrics, (None if pd.isna(between) else float(between))


def draw(mode_data, cutoff, folder):
    style()
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), sharex=True, sharey=True, layout="constrained")
    for ax, (receptor, group) in zip(axes, mode_data.groupby("receptor", sort=False), strict=True):
        ax.axhline(cutoff, color=OCHRE, ls="--", lw=1.2)
        for key, marker, color in (("vina", "o", TEAL), ("gnina", "s", BLUE)):
            rows = group.loc[group.engine.eq(key)]
            label = "Vina" if key == "vina" else "GNINA"
            ax.plot(rows["mode"], rows.rmsd_A, marker=marker, ms=4, ls="-", lw=1.0, color=color,
                    label=f"{label}   {rows.iloc[0].rmsd_A:.2f} Å")
            ax.scatter([1], [rows.iloc[0].rmsd_A], s=45, marker=marker, color=color,
                       edgecolors=INK, linewidths=.7, zorder=5)
        ax.legend(title="Mode 1 RMSD", loc="upper center", bbox_to_anchor=(.5, -.18),
                  ncol=2, fontsize=8, title_fontsize=8)
        ax.set(xlabel="Engine-reported mode", xticks=sorted(group["mode"].unique()), ylim=(0, float(mode_data.rmsd_A.max()) * 1.09))
        ax.grid(axis="y", alpha=.2)
        ax.set_title(f"{receptor}   ·   {group.iloc[0].ligand}", loc="left", fontsize=12, weight="bold")
    axes[0].set_ylabel("Fixed-frame heavy-atom RMSD (Å)")
    axes[1].text(.98, cutoff, f"{cutoff:g} Å cutoff", ha="right", va="bottom", fontsize=8.5,
                 color=OCHRE, transform=axes[1].get_yaxis_transform())
    fig.suptitle("Cognate ligand recovery in two GlyT1 structures", x=.01, ha="left",
                 fontsize=15, weight="bold")
    finish(fig, "comparison.png", folder)


def evaluate(folder, native_only=False):
    folder = Path(folder)
    protocol = read_json(HERE / "protocol.json")
    for prior in protocol["prior_inputs"]:
        require(sha256(EXP.parent / prior["path"]) == prior["sha256"], f"Prior file changed: {prior['path']}")
    settings = protocol["criteria"]
    verify_stage(folder, "native")
    new = native_rows(folder)
    gate = native_gate(folder, new, settings["top_pose_max_rmsd_A"])
    if native_only:
        return gate
    controls = control_panel(protocol)
    has_manifest = (folder / "controls_engine_manifest.json").exists()
    expected_raw = {f"{key}.pdbqt" for key in controls.molecule_id} if has_manifest else set()
    raw_files = {p.name for p in (folder / "poses").glob("*.pdbqt")} - {f"{NATIVE}.pdbqt"}
    require(raw_files == expected_raw and (gate["structural_pass"] or not has_manifest),
            "Stored control outputs disagree with the native gate or manifest")
    if gate["structural_pass"] and not has_manifest:
        raise RuntimeError("9J8D passed the structural gate; the four control searches must finish before assessment.")
    metrics, between = None, None
    if has_manifest:
        verify_stage(folder, "controls")
        metrics, between = compare_controls(folder, controls, protocol)
    status = "evaluated" if has_manifest else "not_run_structural_gate_failed"
    controls.assign(docked_9j8d=has_manifest, status=status).to_csv(folder / "control_decisions.csv", index=False)
    modes = structural_comparison(new)
    modes.to_csv(folder / "structural_modes.csv", index=False)
    summarize_structures(modes, gate["cutoff_A"]).to_csv(folder / "structural_summary.csv", index=False)
    draw(modes, gate["cutoff_A"], folder)
    summary = {"native_gate": gate, "controls_docked": len(controls) if has_manifest else 0, "candidates_docked": 0,
               "functional_status": status, "ensemble_metrics": metrics["ensemble"] if has_manifest else None,
               "between_receptor_spearman": between, "methods": metrics}
    write_json(folder / "summary.json", summary)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=HERE)
    parser.add_argument("--native-only", action="store_true")
    args = parser.parse_args()
    print(json.dumps(evaluate(args.run_dir, args.native_only), indent=2, allow_nan=False))

