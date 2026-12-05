"""Verify the follow-up GNINA jobs or replay them with the archived Linux binary."""

import argparse
import csv
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "week3_docking"))
from run_docking import GNINA_RELEASE, GNINA_SHA256, THREAD_ENV, digest


def load_jobs():
    rows = json.loads((HERE / "jobs.json").read_text(encoding="utf-8"))["jobs"]
    jobs = {row["id"]: row for row in rows}
    if len(jobs) != len(rows):
        raise ValueError("Each GNINA job needs a unique id")
    return jobs


def sdf_records(path):
    contents = path.read_text(encoding="utf-8").replace("\r\n", "\n")
    if not contents.rstrip().endswith("$$$$"):
        raise ValueError(f"Incomplete SDF: {path}")
    return [r for r in re.split(r"^\$\$\$\$[ \t]*\n?", contents, flags=re.M) if r.strip()]


def check_command(job, log_text):
    command, = [line.split() for line in log_text.splitlines() if line.startswith("Commandline:")]
    expected = [str(value) for value in job["flags"]]
    if "gnina v1.1" not in log_text or ("--score_only" in command) != (job["type"] == "fixed_pose_diagnostic"):
        raise ValueError(f"Different binary or search mode in {job['id']}")
    if "--local_only" in command or "--minimize" in command:
        raise ValueError("Minimization is outside the registered modes")
    for i, key in enumerate(expected):
        if not key.startswith("--"):
            continue
        if command.count(key) != 1:
            raise ValueError(f"{job['id']}: missing or duplicated {key}")
        if key in {"--no_gpu", "--score_only"}:
            continue
        actual, wanted = command[command.index(key) + 1], expected[i + 1]
        matches = actual == wanted if key in {"--cnn", "--cnn_scoring"} else float(actual) == float(wanted)
        if not matches:
            raise ValueError(f"{job['id']}: different {key}")


def evidence(job, results):
    key = job["id"]
    receptor, ligand = HERE / job["receptor"], HERE / job["ligand"]
    pose, log = results / "poses" / (key + ".sdf"), results / "logs" / (key + ".log")
    log_text = log.read_text(encoding="utf-8")
    check_command(job, log_text)
    records = sdf_records(pose)
    scores = []
    for rec in records:
        values = {}
        for prop in ("CNNscore", "CNNaffinity", "minimizedAffinity"):
            value, = re.findall(r"^>[^\n]*<" + prop + r">[^\n]*\n([^\n]+)", rec, flags=re.M)
            values[prop] = float(value.strip())
        if not all(map(math.isfinite, values.values())):
            raise ValueError(f"{key}: nonfinite pose score")
        scores.append(values["CNNscore"])
    if job["type"] == "fixed_pose_diagnostic":
        names = lambda molecules: [m.splitlines()[0].strip() for m in molecules]
        if names(records) != names(sdf_records(ligand)):
            raise ValueError(f"{key}: fixed geometry records changed order or name")
        logged = [float(v) for v in re.findall(r"^CNNscore:\s*([.0-9eE+-]+)", log_text, re.M)]
        if len(logged) != len(scores) or any(abs(a-b) > 0.000006 for a, b in zip(scores, logged)):
            raise ValueError(f"{key}: fixed-pose scores differ from GNINA's log")
    else:
        modes = job["flags"][job["flags"].index("--num_modes") + 1]
        if not 1 <= len(records) <= int(modes) or scores != sorted(scores, reverse=True):
            raise ValueError(f"{key}: unexpected pose count or rank order")
    return {"id": key, "type": job["type"], "settings": job["flags"], "sdf_records": len(records),
            "receptor_sha256": digest(receptor), "ligand_sha256": digest(ligand),
            "pose_sha256": digest(pose), "log_sha256": digest(log)}


def save_manifest(results, job_ids, times, runtime):
    jobs = load_jobs()
    records = [{**evidence(jobs[key], results), **times[key]} for key in job_ids]
    manifest = {"binary_release": GNINA_RELEASE, "binary_sha256": GNINA_SHA256, "thread_env": THREAD_ENV,
                "runtime": runtime, "jobs": records}
    for key in job_ids:
        if jobs[key]["type"] == "fixed_pose_diagnostic":
            save_fixed_scores(jobs[key], results)
            manifest["fixed_scores_sha256"] = digest(results / "diagnostics/engine_fixed_scores.csv")
    (results / "gnina_runs.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def heavy_atoms(block):
    lines = block.splitlines()
    if "V2000" not in lines[3]:
        raise ValueError("Expected an MDL V2000 record")
    count = int(lines[3][:3])
    return [(line[31:34].strip(), tuple(float(line[i:i + 10]) for i in (0, 10, 20)))
            for line in lines[4:4 + count] if line[31:34].strip() not in {"H", "D", "T"}]


def save_fixed_scores(job, results):
    original = sdf_records(HERE / job["ligand"])
    scored = sdf_records(results / "poses" / (job["id"] + ".sdf"))
    if len(original) != len(scored):
        raise ValueError("Score-only output has a different number of input records")
    rows = []
    for before, after in zip(original, scored):
        name = before.splitlines()[0].strip()
        if name != after.splitlines()[0].strip():
            raise ValueError(f"Score-only title mismatch for {name}")
        initial, returned = heavy_atoms(before), heavy_atoms(after)
        if len(initial) != len(returned):
            raise ValueError(f"Score-only heavy-atom count changed for {name}")
        # Match identical-element atoms in the unchanged receptor frame. This
        # verifies emitted coordinates even when conversion reorders atoms.
        used = set()
        displacements = []
        for element, xyz in initial:
            distance, index = min((math.dist(xyz, output_xyz), i) for i, (symbol, output_xyz)
                                  in enumerate(returned) if symbol == element and i not in used)
            used.add(index)
            displacements.append(distance)
        if max(displacements) > 0.001:
            raise ValueError(f"Score-only heavy atom moved by >0.001 Å in {name}")
        row = {"pose": name}
        for prop in ("CNNscore", "CNNaffinity"):
            value, = re.findall(r"^>[^\n]*<" + prop + r">[^\n]*\n([^\n]+)", after, re.M)
            row[prop] = value.strip()
        row["heavy_atoms"] = len(initial)
        row["max_coordinate_delta_A"] = max(displacements)
        rows.append(row)
    target = results / "diagnostics/engine_fixed_scores.csv"
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def rerun(binary, results, job_ids):
    if digest(binary) != GNINA_SHA256:
        raise ValueError("The executable differs from the archived official GNINA v1.1")
    jobs = load_jobs()
    times = {}
    for subdir in ("logs", "poses"):
        (results / subdir).mkdir(exist_ok=True, parents=True)
    for key in job_ids:
        job = jobs[key]
        start = time.monotonic()
        with tempfile.TemporaryDirectory(dir=results) as temp:
            pose, log = Path(temp) / "out.sdf", Path(temp) / "out.log"
            args = [str(binary), "-r", str((HERE / job["receptor"]).resolve()),
                    "-l", str((HERE / job["ligand"]).resolve()), *map(str, job["flags"]), "-o", str(pose)]
            with log.open("wb") as stream:
                completed = subprocess.run(args, stdout=stream, stderr=subprocess.STDOUT, env={**os.environ, **THREAD_ENV})
            if completed.returncode or not pose.is_file() or not pose.read_bytes().rstrip().endswith(b"$$$$"):
                log.replace(results / "logs" / (key + ".failed.log"))
                raise RuntimeError(f"{key} did not finish; see its failed log")
            pose.replace(results / "poses" / (key + ".sdf"))
            log.replace(results / "logs" / (key + ".log"))
        times[key] = {"exit_code": completed.returncode, "elapsed_seconds": round(time.monotonic() - start, 2)}
    save_manifest(results, job_ids, times, "Native Linux, sequential wall-clock time.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, help="Run GNINA v1.1 on Linux. The default operation verifies the archive.")
    parser.add_argument("--run-dir", type=Path, help="Directory containing logs/ and poses/. New calculations default to replay/.")
    parser.add_argument("--job", action="append", choices=sorted(load_jobs()), help="Run just this registered job (repeatable).")
    options = parser.parse_args()
    if options.binary:
        rerun(options.binary.resolve(), options.run_dir or HERE / "replay", options.job or list(load_jobs()))
    else:
        base = options.run_dir or HERE
        saved = json.loads((base / "gnina_runs.json").read_text(encoding="utf-8"))
        if saved["binary_sha256"] != GNINA_SHA256 or saved["thread_env"] != THREAD_ENV:
            raise ValueError("The runtime signature differs from the expected GNINA experiment")
        jobs = load_jobs()
        if base.resolve() == HERE and {row["id"] for row in saved["jobs"]} != set(jobs):
            raise ValueError("The archive does not cover the registered jobs")
        if "fixed_scores_sha256" in saved and digest(base / "diagnostics/engine_fixed_scores.csv") != saved["fixed_scores_sha256"]:
            raise ValueError("The verified fixed-pose diagnostic table was modified")
        for archived in saved["jobs"]:
            expected = evidence(jobs[archived["id"]], base)
            if archived["exit_code"] != 0 or any(value != archived[k] for k, value in expected.items()):
                raise ValueError(f"Archived hashes or evidence changed: {archived['id']}")
        print(f"Verified {len(saved['jobs'])} GNINA jobs.")
