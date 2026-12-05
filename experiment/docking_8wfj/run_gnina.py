"""Verify archived F-1 global searches or replay a stage with the official Linux GNINA v1.1."""

import argparse
import importlib.util
import json
import os
import re
import subprocess
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "docking_validation_followup"
PROTOCOL_SHA256 = "cbb4298c096fe1d7c7edc1d955a3a932a42f7bf005774a8b31a56ae148f775c6"


def module_from_file(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


previous = module_from_file("previous_gnina_validation", PREVIOUS / "run_gnina.py")


def inputs():
    plan_file = HERE / "protocol.json"
    if previous.digest(plan_file) != PROTOCOL_SHA256:
        raise ValueError("The frozen F-1 protocol has changed.")
    plan = json.loads(plan_file.read_text(encoding="utf-8"))
    rec = PREVIOUS / "second_structure/receptor.pdb"
    if previous.digest(rec) != plan["receptor_sha256"]:
        raise ValueError("The frozen receptor has changed.")
    jobs = {}
    for control in plan["controls"]:
        key = control["molecule_id"]
        ligand = PREVIOUS / "controls" / (key + ".sdf")
        jobs[key] = (ligand, control["sdf_sha256"])
    for key in plan["candidate_budget"]:
        name = "week3_docking/panels/" + key + ".sdf"
        jobs[key] = (HERE.parent / name, plan["sources_sha256"][name])
    for key, (ligand, expected) in jobs.copy().items():
        if previous.digest(ligand) != expected:
            raise ValueError(f"The frozen ligand has changed: {key}")
        jobs[key] = {"id": key, "ligand": str(ligand), "receptor": str(rec),
                     "type": "search", "flags": plan["flags"]}
    return plan, jobs


def evidence(job, directory):
    result = previous.evidence(job, directory)
    key = job["id"]
    blocks = previous.sdf_records(directory / "poses" / (key + ".sdf"))
    log = (directory / "logs" / (key + ".log")).read_text(encoding="utf8")
    command, = [line.split() for line in log.splitlines() if line.startswith("Commandline:")]
    options = [token for token in command if token.startswith("--") or token in ("-r", "-l", "-o")]
    expected = [str(token) for token in job["flags"] if str(token).startswith("--")]
    if options != ["-r", "-l", *expected, "-o"]:
        raise ValueError(f"{key}: the search command contains different GNINA options")
    # Confirm pose identity and every reported mode against GNINA's rounded log table.
    rows = re.findall(r"^\s*(\d+) +(-?[\d.]+) +-?[\d.]+ +(-?[\d.]+) +(-?[\d.]+)\s*$", log, re.M)
    title = Path(job["ligand"]).read_text(encoding="utf8").splitlines()[0].strip()
    if len(rows) != len(blocks):
        raise ValueError(f"{key}: SDF and log mode counts differ")
    for index, (block, (rank, energy, cnn, affinity)) in enumerate(zip(blocks, rows), start=1):
        if block.splitlines()[0].strip() != title or int(rank) != index:
            raise ValueError(f"{key}: pose order or ligand title differs")
        for tag, rounded, tolerance in (("minimizedAffinity", energy, .00501),
                                       ("CNNscore", cnn, .00005001), ("CNNaffinity", affinity, .0005001)):
            value, = re.findall(r"^>[^\n]*<" + tag + r">[^\n]*\n([^\n]+)", block, re.M)
            if abs(float(rounded) - float(value)) > tolerance:
                raise ValueError(f"{key}: {tag} differs from log on mode {rank}")
    return result


def control_ids(plan):
    return [row["molecule_id"] for row in plan["controls"]]


def verify(directory):
    plan, jobs = inputs()
    saved = json.loads((directory / "gnina_runs.json").read_text(encoding="utf8"))
    signature = (saved["protocol_sha256"], saved["binary_sha256"], saved["thread_env"])
    if signature != (PROTOCOL_SHA256, plan["binary_sha256"], plan["thread_env"]):
        raise ValueError("GNINA, frozen plan or thread settings differ")
    keys = [row["id"] for row in saved["jobs"]]
    if keys not in (control_ids(plan), control_ids(plan) + plan["candidate_budget"]):
        raise ValueError("Manifest must contain the complete controls or controls plus registered candidates")
    frozen = datetime.fromisoformat(plan["frozen_utc"])
    finishes = []
    for row in saved["jobs"]:
        checks = evidence(jobs[row["id"]], directory)
        if row["exit_code"] != 0 or any(row[name] != value for name, value in checks.items()):
            raise ValueError(f"Evidence differs for {row['id']}")
        prefix = "guest_" if "guest_start_utc" in row else ""
        start = datetime.fromisoformat(row[prefix + "start_utc"])
        end = datetime.fromisoformat(row[prefix + "finish_utc"])
        elapsed = (end - start).total_seconds()
        if not frozen <= start <= end or abs(elapsed - row["elapsed_seconds"]) > 0.001:
            raise ValueError(f"Timing does not agree with the frozen plan or the run duration: {row['id']}")
        if row["id"] in plan["candidate_budget"]:
            if start < max(finishes):
                raise ValueError("Candidate search started before the controls finished")
        else:
            finishes.append(end)
    return saved


def check_candidate_gate(directory):
    saved = verify(directory)
    assessment = module_from_file("f1_control_assessment", HERE / "assess.py")
    if not assessment.evaluate(directory)["functional_gate_passed"]:
        raise ValueError("The frozen control criteria did not pass. Candidate docking is closed.")
    return saved


def utc(epoch):
    return datetime.fromtimestamp(epoch, timezone.utc).isoformat()


def native_run(binary, directory, jobs, keys, env):
    timing = {}
    for subdir in ("logs", "poses"):
        (directory / subdir).mkdir(exist_ok=True, parents=True)
    for key in keys:
        job = jobs[key]
        pose, log = directory / "poses" / (key + ".sdf"), directory / "logs" / (key + ".log")
        cmd = [str(binary), "-r", job["receptor"], "-l", job["ligand"], *map(str, job["flags"]), "-o", str(pose)]
        start = time.time()
        with log.open("wb") as stream:
            completed = subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT, env={**os.environ, **env})
        end = time.time()
        if completed.returncode:
            details = log.read_text(encoding="utf8", errors="replace")[-2500:]
            raise RuntimeError(f"{key} failed with exit {completed.returncode}: {details}")
        timing[key] = {"elapsed_seconds": round(end - start, 3), "exit_code": 0,
                       "start_utc": utc(start), "finish_utc": utc(end)}
    return timing


def guest_times(path, keys, plan):
    raw = json.loads(path.read_text(encoding="utf8"))
    if set(raw) != set(keys):
        raise ValueError("The QEMU timing file does not cover the full requested stage.")
    timing = {}
    frozen = datetime.fromisoformat(plan["frozen_utc"]).timestamp()
    for key, row in raw.items():
        start, end = row["guest_start_unix"], row["guest_finish_unix"]
        if (row["code"] != 0 or not row["success"] or not frozen <= start <= end
                or end - start != row["elapsed_guest_seconds"]):
            raise ValueError(f"{key}: inconsistent QEMU timing or failed job")
        timing[key] = {"exit_code": 0, "elapsed_seconds": end - start,
                       "guest_start_utc": utc(start), "guest_finish_utc": utc(end)}
    return timing


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, help="Official Linux GNINA v1.1 executable")
    parser.add_argument("--run-dir", type=Path, help="Results directory (new native runs default to replay/)")
    parser.add_argument("--stage", choices=["controls", "candidates"], default="controls")
    parser.add_argument("--guest-timing", type=Path, help="Import already computed QEMU SDFs/logs with guest timing JSON")
    args = parser.parse_args()
    directory = (args.run_dir or (HERE / "replay" if args.binary else HERE)).resolve()
    if args.binary is None:
        if args.guest_timing:
            parser.error("--guest-timing requires --binary")
        print(f"Verified {len(verify(directory)['jobs'])} F-1 global searches.")
        return
    plan, jobs = inputs()
    binary = args.binary.resolve()
    if previous.digest(binary) != plan["binary_sha256"]:
        raise ValueError("The provided binary differs from the frozen GNINA release.")
    directory.mkdir(parents=True, exist_ok=True)
    manifest = directory / "gnina_runs.json"
    saved = verify(directory) if manifest.is_file() else {"binary_release": previous.GNINA_RELEASE,
        "binary_sha256": plan["binary_sha256"], "thread_env": plan["thread_env"],
        "protocol_sha256": PROTOCOL_SHA256, "jobs": []}
    keys = control_ids(plan) if args.stage == "controls" else plan["candidate_budget"]
    if all(key in {row["id"] for row in saved["jobs"]} for key in keys):
        print(f"Stage {args.stage} is already complete and verified.")
        return
    if args.stage == "candidates":
        check_candidate_gate(directory)
    runtime = ("Linux GNINA v1.1, QEMU TCG x86_64 guest, parallel jobs, 2 CPUs per ligand and guest elapsed seconds."
               if args.guest_timing else "Native Linux GNINA v1.1 CPU, sequential jobs, wall-clock elapsed seconds.")
    with tempfile.TemporaryDirectory(dir=directory) as temp:
        staging = Path(temp)
        if args.guest_timing:
            source = directory
            timing = guest_times(args.guest_timing, keys, plan)
        else:
            source = staging
            timing = native_run(binary, source, jobs, keys, plan["thread_env"])
        records = [{**evidence(jobs[key], source), **timing[key], "runtime": runtime} for key in keys]
        if source == staging:
            for folder in ("logs", "poses"):
                (directory / folder).mkdir(exist_ok=True)
                for output in (source / folder).iterdir():
                    output.replace(directory / folder / output.name)
        saved["jobs"].extend(records)
        saved["runtime"] = " ".join(dict.fromkeys(row["runtime"] for row in saved["jobs"]))
        (staging / manifest.name).write_text(json.dumps(saved, indent=2) + "\n", encoding="utf8")
        (staging / manifest.name).replace(manifest)
    print(f"Verified {len(verify(directory)['jobs'])} F-1 global searches.")


if __name__ == "__main__":
    main()
