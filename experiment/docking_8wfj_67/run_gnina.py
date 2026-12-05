"""Run the exploratory 67-molecule screen on the local Windows QEMU GNINA cache."""
import argparse
import base64
import csv
import importlib.util
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import time
from datetime import datetime, timezone
from uuid import uuid4

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / "docking_8wfj"
RECEPTOR = HERE.parent / "docking_validation_followup/second_structure/receptor.pdb"
spec = importlib.util.spec_from_file_location("archive_8wfj", ARCHIVE / "run_gnina.py")
archive = importlib.util.module_from_spec(spec)
spec.loader.exec_module(archive)
digest = archive.previous.digest


def utc():
    return datetime.now(timezone.utc).isoformat()


def replace_json(path, content):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(content, indent=2) + "\n", encoding="utf-8")
    for attempt in range(10):
        try:
            tmp.replace(path)
            return
        except PermissionError:
            if attempt == 9:
                raise
            time.sleep(0.1)


def inputs(cohort=HERE):
    plan = json.loads((ARCHIVE / "protocol.json").read_text(encoding="utf-8"))
    if digest(ARCHIVE / "protocol.json") != archive.PROTOCOL_SHA256 or digest(RECEPTOR) != plan["receptor_sha256"]:
        raise ValueError("8WFJ reference protocol or receptor hash changed")
    candidates = cohort / "candidates.csv"
    expected = 67
    if cohort != HERE:
        selection = json.loads((cohort / "selection.json").read_text(encoding="utf-8"))
        if digest(candidates) != selection["candidate_csv_sha256"]:
            raise ValueError("The prepared candidate table differs from its selection manifest")
        expected = selection.get("n_ready", selection["n_new"])
    with candidates.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    jobs = {}
    for row in rows:
        key = row["molecule_id"]
        ligand = cohort / "inputs" / (key + ".sdf")
        if not re.fullmatch(r"CHEMBL\d+", key) or key in jobs or digest(ligand) != row["sdf_sha256"]:
            raise ValueError(f"Invalid ligand identity or checksum: {key}")
        jobs[key] = {"id": key, "ligand": str(ligand), "receptor": str(RECEPTOR),
                     "type": "search", "flags": plan["flags"]}
    if not jobs or len(jobs) != expected:
        raise ValueError(f"Expected {expected} verified ligand inputs")
    return plan, jobs


def add_cpio(stream, index, name, data, mode):
    encoded_name = name.encode("ascii") + b"\0"
    fields = (index, mode, 0, 0, 1, 0, len(data), 0, 0, 0, 0, len(encoded_name), 0)
    header = b"070701" + b"".join(f"{v:08x}".encode() for v in fields)
    stream.write(header + encoded_name + b"\0" * (-(len(header) + len(encoded_name)) % 4))
    stream.write(data + b"\0" * (-len(data) % 4))


def bundle_guest(cache, scratch, jobs, workers):
    bundle = scratch / "queue.cpio"
    with (cache / "production.cpio").open("rb") as template, bundle.open("wb") as stream:
        shutil.copyfileobj(template, stream)
        stream.write(b"\0" * (-stream.tell() % 4))
        add_cpio(stream, 84000, "queue", b"", 0o40755)
        add_cpio(stream, 84001, "queue/receptor.pdb", RECEPTOR.read_bytes(), 0o100644)
        add_cpio(stream, 84002, "queue/ids", " ".join(jobs).encode(), 0o100644)
        add_cpio(stream, 84003, "queue/limit", str(workers).encode(), 0o100644)
        add_cpio(stream, 84004, "queue-init", (HERE / "guest_queue.sh").read_bytes().replace(b"\r\n", b"\n"), 0o100755)
        for n, (key, job) in enumerate(jobs.items()):
            name = f"queue/{key}.sdf"
            args = ["/mntbin/gnina", "-r", "/queue/receptor.pdb", "-l", "/" + name,
                    *map(str, job["flags"]), "-o", f"/tmp/{key}.sdf"]
            add_cpio(stream, 84100 + n * 2, name, Path(job["ligand"]).read_bytes(), 0o100644)
            add_cpio(stream, 84101 + n * 2, f"queue/{key}.cmd", ("exec " + shlex.join(args) + "\n").encode(), 0o100644)
        add_cpio(stream, 84100 + 2 * len(jobs), "TRAILER!!!", b"", 0)
    return bundle


def checkpoint(lines, job, out, scratch, started, finished, code):
    key = job["id"]
    split = lines.index(f"__SDF__ {key}")
    if code:
        raise RuntimeError(f"GNINA exited with code {code}")
    for folder in ("logs", "poses"):
        (scratch / folder).mkdir(exist_ok=True)
        (out / folder).mkdir(exist_ok=True)
    log_path = scratch / "logs" / (key + ".log")
    pose_path = scratch / "poses" / (key + ".sdf")
    log_path.write_text("\n".join(lines[:split]) + "\n", encoding="utf-8", newline="\n")
    pose_path.write_bytes(base64.b64decode("".join(lines[split + 1:]), validate=True))
    record = archive.evidence(job, scratch)
    # Scratch and repository can reside on different volumes.
    for path in (pose_path, log_path):
        target = out / path.parent.name / path.name
        pending = target.with_suffix(".tmp")
        shutil.copyfile(path, pending)
        pending.replace(target)
    return {**record, "exit_code": code, "guest_start_unix": started, "guest_finish_unix": finished,
            "elapsed_guest_seconds": finished - started, "host_verified_utc": utc()}


def run(cache, out, workers, ram_mb, *, cohort=HERE, scratch_name="exploratory_67"):
    plan, jobs = inputs(cohort)
    cohort_metadata = {} if cohort == HERE else {"candidate_csv_sha256": digest(cohort / "candidates.csv")}
    if cohort_metadata:
        snapshots = out / "selection_batches"
        snapshots.mkdir(exist_ok=True)
        snapshot = snapshots / (cohort_metadata["candidate_csv_sha256"] + ".csv")
        if not snapshot.exists():
            tmp = snapshot.with_suffix(".tmp")
            shutil.copyfile(cohort / "candidates.csv", tmp)
            tmp.replace(snapshot)
        if digest(snapshot) != cohort_metadata["candidate_csv_sha256"]:
            raise ValueError("Frozen candidate table changed during startup")
    if digest(cache / "disk/gnina") != plan["binary_sha256"]:
        raise ValueError("Cached GNINA binary checksum differs")
    manifest = out / "gnina_runs.json"
    records = {}
    if manifest.exists():
        saved = json.loads(manifest.read_text(encoding="utf-8"))
        if (saved["binary_sha256"] != plan["binary_sha256"]
                or saved["archive_protocol_sha256"] != archive.PROTOCOL_SHA256):
            raise ValueError("Recorded run configuration differs")
        if cohort_metadata and saved.get("candidate_csv_sha256") != cohort_metadata["candidate_csv_sha256"]:
            old_hash = saved["candidate_csv_sha256"]
            if not re.fullmatch("[a-f0-9]{64}", old_hash):
                raise ValueError("Invalid previous selection hash")
            old_table = snapshots / (old_hash + ".csv")
            if digest(old_table) != old_hash:
                raise ValueError("Previous frozen selection table differs")
            with old_table.open(newline="", encoding="utf-8") as stream:
                old_rows = list(csv.DictReader(stream))
            with snapshot.open(newline="", encoding="utf-8") as stream:
                new_rows = list(csv.DictReader(stream))
            old_ids = {row["molecule_id"] for row in old_rows}
            if len(old_rows) >= len(new_rows) or [r for r in new_rows if r["molecule_id"] in old_ids] != old_rows:
                raise ValueError("A new batch may add prepared molecules but cannot change an earlier input")
        for row in saved["jobs"]:
            checks = archive.evidence(jobs[row["id"]], out)
            if row["id"] in records or row["exit_code"] or any(row[k] != v for k, v in checks.items()):
                raise ValueError(f"Checkpoint failed integrity checks: {row['id']}")
            records[row["id"]] = row
    remaining = {k: v for k, v in jobs.items() if k not in records}
    if not remaining:
        print(f"All {len(jobs)} validated results are complete.", flush=True)
        return
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + uuid4().hex[:8]
    scratch = cache / scratch_name / stamp
    scratch.mkdir(parents=True)
    bundle = bundle_guest(cache, scratch, remaining, workers)
    qemu = cache / "vm/qemu-portable/qemu-system-x86_64.exe"
    command = [str(qemu), "-L", str(qemu.parent / "share"), "-machine", "pc", "-accel", "tcg,thread=multi",
               "-cpu", "max", "-m", str(ram_mb), "-smp", str(workers * 2),
               "-drive", "file=fat:disk,format=raw,if=virtio,readonly=on",
               "-drive", "file=swap_pool.raw,if=virtio,format=raw,snapshot=on",
               "-display", "none", "-no-reboot", "-net", "none", "-serial", "stdio", "-monitor", "none",
               "-kernel", str(cache / "vmlinuz"), "-initrd", str(bundle),
               "-append", "console=ttyS0 rdinit=/queue-init quiet panic=1"]
    session = {"host_started_utc": utc(), "host_pid": os.getpid(), "workers": workers,
               "ram_mb": ram_mb, "scratch": str(scratch), "candidate_count": len(remaining)}
    active, errors = {}, {}
    with (scratch / "console.log").open("w", encoding="utf-8", buffering=1) as stream, subprocess.Popen(
            command, cwd=cache, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
            encoding="utf-8", errors="replace", creationflags=subprocess.CREATE_NO_WINDOW) as proc:
        session["guest_pid"] = proc.pid
        def status():
            progress = {**session, "updated_utc": utc(), "verified": len(records), "active": active,
                        "errors": errors, "planned": len(jobs)}
            replace_json(scratch / "status.json", progress)
            if cohort != HERE:
                replace_json(out / "progress.json", progress)
        status()
        print(f"QEMU PID {proc.pid} using {workers} parallel jobs. Runtime: {scratch}", flush=True)
        key, payload, done = None, [], False
        for line in proc.stdout:
            line = line.rstrip("\r\n")
            stream.write(line + "\n")
            if line.startswith("__RESULT__ "):
                _, key, start, end, code = line.split()
                payload = []
            elif key is not None and line == "__END__ " + key:
                try:
                    record = checkpoint(payload, jobs[key], out, scratch, int(start), int(end), int(code))
                    records[key] = record
                    replace_json(manifest, {**cohort_metadata, "binary_release": plan["release"], "binary_sha256": plan["binary_sha256"],
                                 "archive_protocol_sha256": archive.PROTOCOL_SHA256, "thread_env": plan["thread_env"],
                                 "runtime": "Linux x86_64 QEMU TCG, two guest CPUs per ligand", "jobs": list(records.values())})
                    print(f"{utc()} verified {len(records)}/{len(jobs)} {key}", flush=True)
                except (ValueError, RuntimeError, OSError) as exc:
                    errors[key] = str(exc)
                    if cohort != HERE:
                        failures = out / "failed"
                        failures.mkdir(exist_ok=True)
                        (failures / f"{key}-{stamp}.txt").write_text(
                            f"GNINA exit {code}; verification: {exc}\n" + "\n".join(payload), encoding="utf-8")
                    print(f"Failed {key}: {exc}", flush=True)
                active.pop(key, None)
                status()
                key = None
                payload = []
            elif key is not None:
                payload.append(line)
            elif line.startswith("__START__ "):
                active[line.split()[1]] = {"started_utc": utc(), "progress_stars": 0}
                status()
            elif line.startswith("__PROGRESS__ "):
                _, job_id, stars = line.split()
                if job_id in active:
                    active[job_id]["progress_stars"] = max(0, int(stars) - 1)
                    status()
            elif line == "__ALL_DONE__":
                done = True
        exit_code = proc.wait()
        status()
    if exit_code or not done or len(records) != len(jobs):
        raise RuntimeError(f"Verified {len(records)}/{len(jobs)}, QEMU exit {exit_code}; see {scratch}")
    bundle.unlink()


def main():
    import msvcrt
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path(os.environ["LOCALAPPDATA"]) / "GlyT1Dock")
    parser.add_argument("--workers", type=int, choices=range(1, 10), default=7)
    parser.add_argument("--ram-mb", type=int, default=4608)
    args = parser.parse_args()
    scratch_root = args.cache / "exploratory_67"
    scratch_root.mkdir(exist_ok=True)
    with (scratch_root / "runner.lock").open("a+b") as lock:
        lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        run(args.cache, HERE, args.workers, args.ram_mb)


if __name__ == "__main__":
    main()
