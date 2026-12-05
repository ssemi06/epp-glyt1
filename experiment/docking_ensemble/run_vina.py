"""Run the frozen 9J8D docking experiment with the F-2 Windows Vina binary."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from docking_engine_comparison import run_vina as f2

NATIVE = "iclepertin"
CONTROLS = tuple(key for key in f2.LIGANDS if key != "ALX-5407")
INPUTS = {NATIVE: "inputs/iclepertin.pdbqt", **{
    key: f"../docking_engine_comparison/inputs/{key}.pdbqt" for key in CONTROLS}}
RECEPTOR = "inputs/receptor.pdbqt"
BINARY = "../docking_engine_comparison/bin/vina_1.2.7_win.exe"
PARAMETERS = {**f2.PARAMETERS, "center_x": 100.009, "center_y": 110.370, "center_z": 108.0845}
CUTOFF_A = 2.0
PROTOCOL_SHA256 = "78a73e3cbd747c0ddaef5ab7abfbbe799410355be432a469f612cafcc9280c89"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def manifest_path(output, stage):
    return output / f"{stage}_engine_manifest.json"


def stage_ids(stage):
    return (NATIVE,) if stage == "native" else CONTROLS


def arguments():
    args = ["--receptor", "receptor.pdbqt", "--ligand", "ligand.pdbqt", "--out", "pose.pdbqt"]
    for name, value in PARAMETERS.items():
        args.extend([f"--{name}", str(value)])
    return args


def provenance():
    artifacts = {
        "executable": f2.artifact(HERE, BINARY),
        "protocol": f2.artifact(HERE, "protocol.json"),
        "runner": f2.artifact(HERE, "run_vina.py"),
        "shared_runner": f2.artifact(HERE, "../docking_engine_comparison/run_vina.py"),
        "preparation": f2.artifact(HERE, "preparation_manifest.json"),
    }
    if artifacts["executable"]["sha256"] != f2.BINARY_HASH or artifacts["protocol"]["sha256"] != PROTOCOL_SHA256:
        raise ValueError("Executable or protocol differs from the locked run.")
    return artifacts


def prepared_input(path, manifest, manifest_key):
    item = f2.artifact(HERE, path)
    if item["sha256"] != manifest["outputs_sha256"][manifest_key]:
        raise ValueError(f"PDBQT differs from its preparation record: {path}")
    return item


def inputs(stage):
    prep = read_json(HERE / "preparation_manifest.json")
    receptor = prepared_input(RECEPTOR, prep, RECEPTOR)
    if stage == "controls":
        prep = read_json(f2.ROOT / "preparation_manifest.json")
    ligands = {key: prepared_input(INPUTS[key], prep, f"inputs/{key}.pdbqt") for key in stage_ids(stage)}
    return receptor, ligands


def native_permission(output):
    # Recheck raw native coordinates. The assessment also verifies pose atom identities.
    from docking_ensemble.assess import native_rmsds

    verify(output, "native")
    top = float(native_rmsds(output)[0])
    gate = read_json(output / "native_gate.json")
    native = read_json(manifest_path(output, "native"))["jobs"][0]
    if (gate["native_pose_sha256"] != native["pose"]["sha256"]
            or gate["protocol_sha256"] != PROTOCOL_SHA256
            or gate["structural_pass"] is not True
            or gate["cutoff_A"] != CUTOFF_A
            or not math.isclose(gate["top_rmsd_A"], top, rel_tol=0, abs_tol=1e-8)
            or not 0 <= top <= CUTOFF_A):
        raise ValueError(f"Native pose does not authorize controls (rank-1 RMSD {top:.6f} Å).")
    return f2.artifact(output, "native_gate.json")


def search(key, receptor, ligand, stage):
    pose_path = f"poses/{key}.pdbqt"
    log_path = f"logs/{key}.log"
    args = arguments()
    # The Windows release CLI requires ASCII-local file names.
    with tempfile.TemporaryDirectory(prefix="vina-f3-") as tmp:
        work = Path(tmp)
        shutil.copyfile(HERE / receptor["path"], work / "receptor.pdbqt")
        shutil.copyfile(HERE / ligand["path"], work / "ligand.pdbqt")
        started = datetime.now(timezone.utc).isoformat()
        timer = time.perf_counter()
        completed = subprocess.run([str(f2.BINARY), *args], cwd=work, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, check=False)
        elapsed = time.perf_counter() - timer
        if completed.returncode:
            raise RuntimeError(f"Vina exit {completed.returncode} for {key}:\n"
                               + completed.stdout.decode("utf-8", errors="replace"))
        (stage / log_path).write_bytes(completed.stdout)
        shutil.copyfile(work / "pose.pdbqt", stage / pose_path)
    scores = f2.modes(stage / pose_path, stage / log_path)
    return {"id": key, "ligand": ligand, "receptor": receptor, "pose": f2.artifact(stage, pose_path),
            "log": f2.artifact(stage, log_path), "command_arguments": args, "started_utc": started,
            "exit_code": 0, "elapsed_seconds": round(elapsed, 3), "mode_count": len(scores),
            "best_affinity_kcal_mol": scores[0]}


def verify(output, stage):
    record = read_json(manifest_path(output, stage))
    fixed = provenance()
    if (record["stage"] != stage or record["parameters"] != PARAMETERS
            or record["engine"]["executable"] != fixed.pop("executable")
            or record["engine"]["version"] != f2.VERSION
            or any(record[name] != item for name, item in fixed.items())):
        raise ValueError("Engine or input provenance differs from the experiment.")
    if stage == "controls" and native_permission(output) != record["native_gate"]:
        raise ValueError("Control run's native gate differs from the current native result.")
    receptor, ligands = inputs(stage)
    if [j["id"] for j in record["jobs"]] != list(ligands):
        raise ValueError("Jobs differ from the staged run.")
    for job in record["jobs"]:
        key = job["id"]
        pose = f"poses/{key}.pdbqt"
        log = f"logs/{key}.log"
        if (job["ligand"] != ligands[key] or job["receptor"] != receptor
                or job["pose"] != f2.artifact(output, pose) or job["log"] != f2.artifact(output, log)
                or job["command_arguments"] != arguments() or job["exit_code"] != 0):
            raise ValueError(f"Input, output or CLI command differs for {key}.")
        scores = f2.modes(output / pose, output / log)
        if job["mode_count"] != len(scores) or job["best_affinity_kcal_mol"] != scores[0]:
            raise ValueError(f"Score or mode count differs for {key}.")
    return record


def run(output, stage, workers):
    output.mkdir(exist_ok=True, parents=True)
    if manifest_path(output, stage).is_file():
        return verify(output, stage)
    provenance_items = provenance()
    gate = native_permission(output) if stage == "controls" else None
    receptor, ligands = inputs(stage)
    version = subprocess.check_output([str(f2.BINARY), "--version"], text=True).strip()
    if version != f2.VERSION:
        raise ValueError(f"Unexpected Vina version: {version}")
    count = min(workers, len(ligands))
    timer = time.perf_counter()
    started = datetime.now(timezone.utc).isoformat()
    with tempfile.TemporaryDirectory(dir=output, prefix=f".{stage}-") as tmp:
        stage_dir = Path(tmp)
        for dirname in ["poses", "logs"]:
            (stage_dir / dirname).mkdir()
        with ThreadPoolExecutor(max_workers=count) as pool:
            jobs = list(pool.map(lambda key: search(key, receptor, ligands[key], stage_dir), ligands))
        record = {"stage": stage, "engine": {"version": version, "executable": provenance_items.pop("executable"),
                  "release_asset_url": f2.RELEASE, "platform": "Windows x86-64"},
                  **provenance_items, "parameters": PARAMETERS, "native_gate": gate, "concurrent_jobs": count,
                  "started_utc": started, "elapsed_seconds": round(time.perf_counter() - timer, 3), "jobs": jobs}
        manifest_path(stage_dir, stage).write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        for dirname in ["poses", "logs"]:
            (output / dirname).mkdir(exist_ok=True)
            for path in (stage_dir / dirname).iterdir():
                path.replace(output / dirname / path.name)
        manifest_path(stage_dir, stage).replace(manifest_path(output, stage))
    return verify(output, stage)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("native", "controls"), default="native")
    parser.add_argument("--output-dir", type=Path, default=HERE)
    parser.add_argument("--jobs", type=int, choices=range(1, 5), default=min(4, max(1, (os.cpu_count() or 2) // 2)))
    parser.add_argument("--verify", action="store_true", help="Check the selected stage without a new search")
    options = parser.parse_args()
    output = options.output_dir.resolve()
    result = verify(output, options.stage) if options.verify else run(output, options.stage, options.jobs)
    for job in result["jobs"]:
        print(f"{job['id']} | {job['mode_count']} modes | {job['best_affinity_kcal_mol']:.3f} kcal/mol "
              f"| {job['elapsed_seconds']:.2f} s")
