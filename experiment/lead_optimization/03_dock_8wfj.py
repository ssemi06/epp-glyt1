"""Step 3: Run 8WFJ GNINA v1.1 on Pareto top 3-5 per track and record pocket geometry check only (no score ranking)."""
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from datetime import datetime, timezone
from uuid import uuid4

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
DOCK_DIR = OUT / "docking_8wfj"
sys.path.insert(0, str(EXP))
sys.path.insert(0, str(EXP / "docking_8wfj_67"))
sys.path.insert(0, str(EXP / "week3_docking"))

import run_gnina as runner
from docking_8wfj.inspect_site import CONTACT_A, pocket_contacts, receptor_heavy_atoms
from docking_8wfj_expanded.prepare_inputs import prepare as prepare_ligand_sdf
from week3_docking.assess_pose import read_poses

PROTOCOL_PATH = EXP / "docking_8wfj" / "protocol.json"
RECEPTOR = EXP / "docking_validation_followup" / "second_structure" / "receptor.pdb"
NATIVE_SDF = EXP / "docking_validation_followup" / "second_structure" / "alx5407_native.sdf"
POCKET_PROTOCOL = EXP / "docking_8wfj_disagreement" / "decision_protocol.json"
CACHE = Path(os.environ["LOCALAPPDATA"]) / "GlyT1Dock"
SCRATCH_NAME = "lead_optimization_8wfj"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_qemu_gnina(jobs: dict[str, dict], plan: dict, workers: int, ram_mb: int) -> dict:
    DOCK_DIR.mkdir(parents=True, exist_ok=True)
    if sha256(CACHE / "disk/gnina") != plan["binary_sha256"]:
        raise ValueError("Cached GNINA binary checksum differs")

    manifest_path = DOCK_DIR / "gnina_runs.json"
    records = {}
    if manifest_path.is_file():
        saved = json.loads(manifest_path.read_text(encoding="utf-8"))
        for row in saved.get("jobs", []):
            mid = row["id"]
            if mid in jobs and row.get("exit_code") == 0:
                try:
                    checks = runner.archive.evidence(jobs[mid], DOCK_DIR)
                    if all(row.get(k) == v for k, v in checks.items()):
                        records[mid] = row
                except Exception:
                    pass

    remaining = {k: v for k, v in jobs.items() if k not in records}
    if not remaining:
        print(f"All {len(jobs)} 8WFJ GNINA jobs already verified.", flush=True)
        return records

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + uuid4().hex[:8]
    scratch = CACHE / SCRATCH_NAME / stamp
    scratch.mkdir(parents=True, exist_ok=True)
    bundle = runner.bundle_guest(CACHE, scratch, remaining, workers)
    qemu = CACHE / "vm/qemu-portable/qemu-system-x86_64.exe"
    command = [
        str(qemu), "-L", str(qemu.parent / "share"), "-machine", "pc", "-accel", "tcg,thread=multi",
        "-cpu", "max", "-m", str(ram_mb), "-smp", str(workers * 2),
        "-drive", "file=fat:disk,format=raw,if=virtio,readonly=on",
        "-drive", "file=swap_pool.raw,if=virtio,format=raw,snapshot=on",
        "-display", "none", "-no-reboot", "-net", "none", "-serial", "stdio", "-monitor", "none",
        "-kernel", str(CACHE / "vmlinuz"), "-initrd", str(bundle),
        "-append", "console=ttyS0 rdinit=/queue-init quiet panic=1",
    ]
    print(f"Launching QEMU GNINA for {len(remaining)} ligands ({workers} workers, {ram_mb} MB RAM)...", flush=True)
    t0 = time.perf_counter()
    errors = {}
    with (scratch / "console.log").open("w", encoding="utf-8", buffering=1) as stream, subprocess.Popen(
        command, cwd=CACHE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        encoding="utf-8", errors="replace", creationflags=subprocess.CREATE_NO_WINDOW
    ) as proc:
        key, payload, done = None, [], False
        for line in proc.stdout:
            line = line.rstrip("\r\n")
            stream.write(line + "\n")
            if line.startswith("__RESULT__ "):
                _, key, start, end, code = line.split()
                payload = []
            elif key is not None and line == "__END__ " + key:
                try:
                    record = runner.checkpoint(payload, jobs[key], DOCK_DIR, scratch, int(start), int(end), int(code))
                    records[key] = record
                    runner.replace_json(manifest_path, {
                        "binary_release": plan["release"],
                        "binary_sha256": plan["binary_sha256"],
                        "archive_protocol_sha256": runner.archive.PROTOCOL_SHA256,
                        "thread_env": plan["thread_env"],
                        "runtime": "Linux x86_64 QEMU TCG, two guest CPUs per ligand",
                        "jobs": list(records.values()),
                    })
                    print(f"Docked {len(records)}/{len(jobs)}: {key} ({record['elapsed_guest_seconds']}s)", flush=True)
                except Exception as exc:
                    errors[key] = str(exc)
                    print(f"Failed {key}: {exc}", flush=True)
                key, payload = None, []
            elif key is not None:
                payload.append(line)
            elif line == "__ALL_DONE__":
                done = True
        exit_code = proc.wait()
    bundle.unlink(missing_ok=True)
    print(f"QEMU finished in {time.perf_counter() - t0:.1f}s (exit={exit_code}, done={done}, ok={len(records)}/{len(jobs)})", flush=True)
    if errors:
        print(f"Docking errors: {errors}", flush=True)
    return records


def evaluate_pocket_geometry(pose_sdf: Path, center: np.ndarray, half_size: np.ndarray,
                             protein: np.ndarray, residues: list, reference: set, native_xyz: np.ndarray,
                             rules: dict) -> dict:
    with pose_sdf.open("rb") as handle:
        mol = next(Chem.ForwardSDMolSupplier(handle, sanitize=False, removeHs=False), None)
    if mol is None or mol.GetNumConformers() != 1:
        raise ValueError("Mode 1 pose unreadable")
    heavy_idx = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    xyz = mol.GetConformer().GetPositions()[heavy_idx]
    if not heavy_idx or not np.isfinite(xyz).all():
        raise ValueError("Nonfinite heavy-atom coordinates")
    overrun = max(0.0, float((np.abs(xyz - center) - half_size).max()))
    contacts, closest = pocket_contacts(xyz, protein, residues)
    common = sorted(reference & contacts)
    shared = len(common)
    centroid_dist = float(np.linalg.norm(xyz.mean(axis=0) - native_xyz.mean(axis=0)))

    min_shared = rules["min_shared_native_residues"]
    min_dist = rules["min_protein_ligand_heavy_distance_A"]
    max_overrun = rules["max_box_overrun_A"]

    fails = []
    if shared < min_shared:
        fails.append(f"shared_residues<{min_shared}")
    if closest < min_dist:
        fails.append(f"closest_heavy_A<{min_dist}")
    if overrun > max_overrun:
        fails.append(f"box_overrun_A>{max_overrun}")
    meets = len(fails) == 0
    return {
        "shared_native_residues": shared,
        "native_pocket_residues": len(reference),
        "shared_residue_ids": " ".join(f"{c}/{aa}{n}{i}" for c, n, i, aa in common),
        "closest_protein_ligand_heavy_A": round(closest, 4),
        "heavy_atom_centroid_distance_to_native_A": round(centroid_dist, 4),
        "max_box_overrun_A": round(overrun, 4),
        "meets_pocket_geometry": meets,
        "geometry_note": "PASS_POCKET_GEOMETRY" if meets else "FAIL(" + "|".join(fails) + ")",
    }


def main():
    t_start = time.perf_counter()
    pareto = pd.read_csv(OUT / "pareto_front.csv", keep_default_na=False)
    selected = pareto.loc[pareto["selected_for_docking"].astype(str).str.lower().eq("true")].copy().reset_index(drop=True)
    if selected.empty:
        raise ValueError("No Pareto candidates marked selected_for_docking=True")

    plan = json.loads(PROTOCOL_PATH.read_text(encoding="utf-8"))
    if sha256(PROTOCOL_PATH) != runner.archive.PROTOCOL_SHA256 or sha256(RECEPTOR) != plan["receptor_sha256"]:
        raise ValueError("8WFJ protocol or receptor checksum mismatch")

    pocket_proto = json.loads(POCKET_PROTOCOL.read_text(encoding="utf-8-sig"))
    rules = pocket_proto["pocket_rule"]

    inputs_dir = DOCK_DIR / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)

    jobs = {}
    prep_status = {}
    for idx, row in enumerate(selected.itertuples(index=False), start=1):
        mid = row.molecule_id
        data = {
            "molecule_id": mid,
            "smiles": row.smiles,
            "scaffold": row.scaffold,
            "panel_position": idx,
            "qualified_rank": idx,
            "predicted_pIC50": row.rf_glyt1_pic50,
            "newly_represented_at_0_50": "",
        }
        try:
            rec = prepare_ligand_sdf(data, inputs_dir=inputs_dir)
            ligand_path = inputs_dir / f"{mid}.sdf"
            jobs[mid] = {
                "id": mid,
                "ligand": str(ligand_path),
                "receptor": str(RECEPTOR),
                "type": "search",
                "flags": plan["flags"],
            }
            prep_status[mid] = {"ok": True, "geometry_method": rec["geometry_method"], "sdf_sha256": rec["sdf_sha256"]}
        except Exception as exc:
            prep_status[mid] = {"ok": False, "error": str(exc)}

    workers = min(4, max(1, len(jobs)))
    ram_mb = max(2048, workers * 768)
    records = run_qemu_gnina(jobs, plan, workers=workers, ram_mb=ram_mb) if jobs else {}

    # Pocket geometry evaluation (existing 8WFJ rule, mode 1 only, NO score ranking)
    flags = plan["flags"]
    center = np.array([float(flags[flags.index(f"--center_{a}") + 1]) for a in "xyz"])
    half_size = np.array([float(flags[flags.index(f"--size_{a}") + 1]) for a in "xyz"]) / 2.0
    native, = read_poses(NATIVE_SDF)
    native_xyz = native.GetConformer().GetPositions()
    protein, residues = receptor_heavy_atoms()
    reference, _ = pocket_contacts(native_xyz, protein, residues)
    if len(reference) != rules["native_contact_residues_expected"]:
        raise ValueError("Native ALX-5407 pocket contact count mismatch")

    check_rows = []
    for row in selected.itertuples(index=False):
        mid = row.molecule_id
        base = {
            "track": row.track,
            "pareto_source": row.pareto_source,
            "pareto_order_by_bbb": int(row.pareto_order_by_bbb),
            "molecule_id": mid,
            "seed_id": row.seed_id,
            "smiles": row.smiles,
            "BBB_Martins": round(float(row.BBB_Martins), 4),
            "rf_glyt1_pic50": round(float(row.rf_glyt1_pic50), 4),
            "chemprop_glyt1_pic50": round(float(row.chemprop_glyt1_pic50), 4),
        }
        if not prep_status[mid]["ok"]:
            check_rows.append({
                **base,
                "docking_status": "unassessable_prep_failed",
                "shared_native_residues": "",
                "native_pocket_residues": len(reference),
                "closest_protein_ligand_heavy_A": "",
                "heavy_atom_centroid_distance_to_native_A": "",
                "max_box_overrun_A": "",
                "meets_pocket_geometry": False,
                "geometry_note": f"UNASSESSABLE(prep:{prep_status[mid]['error']})",
                "shared_residue_ids": "",
            })
            continue
        if mid not in records:
            check_rows.append({
                **base,
                "docking_status": "unassessable_docking_failed",
                "shared_native_residues": "",
                "native_pocket_residues": len(reference),
                "closest_protein_ligand_heavy_A": "",
                "heavy_atom_centroid_distance_to_native_A": "",
                "max_box_overrun_A": "",
                "meets_pocket_geometry": False,
                "geometry_note": "UNASSESSABLE(gnina_failed)",
                "shared_residue_ids": "",
            })
            continue
        pose_path = DOCK_DIR / "poses" / f"{mid}.sdf"
        geom = evaluate_pocket_geometry(pose_path, center, half_size, protein, residues, reference, native_xyz, rules)
        check_rows.append({
            **base,
            "docking_status": "assessed_mode1",
            "shared_native_residues": geom["shared_native_residues"],
            "native_pocket_residues": geom["native_pocket_residues"],
            "closest_protein_ligand_heavy_A": geom["closest_protein_ligand_heavy_A"],
            "heavy_atom_centroid_distance_to_native_A": geom["heavy_atom_centroid_distance_to_native_A"],
            "max_box_overrun_A": geom["max_box_overrun_A"],
            "meets_pocket_geometry": geom["meets_pocket_geometry"],
            "geometry_note": geom["geometry_note"],
            "shared_residue_ids": geom["shared_residue_ids"],
        })

    check_df = pd.DataFrame(check_rows)
    check_df.to_csv(OUT / "docking_8wfj_check.csv", index=False)

    # Update summary.json
    summary_path = OUT / "summary.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    by_track = {}
    for track, grp in check_df.groupby("track", sort=False):
        by_track[track] = {
            "pareto_source": str(grp["pareto_source"].iloc[0]),
            "docked_attempted": int(len(grp)),
            "assessed": int(grp["docking_status"].eq("assessed_mode1").sum()),
            "meets_pocket_geometry": int(grp["meets_pocket_geometry"].astype(bool).sum()),
            "failed_pocket_geometry": int((grp["docking_status"].eq("assessed_mode1") & ~grp["meets_pocket_geometry"].astype(bool)).sum()),
            "unassessable": int(grp["docking_status"].ne("assessed_mode1").sum()),
            "molecules": grp[[
                "molecule_id", "meets_pocket_geometry", "shared_native_residues",
                "closest_protein_ligand_heavy_A", "max_box_overrun_A", "geometry_note"
            ]].to_dict("records"),
        }
    summary["docking_8wfj"] = {
        "status": "complete",
        "receptor": "8WFJ",
        "engine": plan["release"],
        "pocket_rule": rules,
        "scoring_rank_policy": "Pocket geometry pass/fail annotation only; no docking-score ranking performed.",
        "by_track": by_track,
    }
    summary["runtime"]["docking_8wfj_wall_seconds"] = round(time.perf_counter() - t_start, 2)
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Step 3 completed in {summary['runtime']['docking_8wfj_wall_seconds']}s", flush=True)
    print(check_df[["track", "molecule_id", "meets_pocket_geometry", "shared_native_residues",
                    "closest_protein_ligand_heavy_A", "max_box_overrun_A", "geometry_note"]].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
