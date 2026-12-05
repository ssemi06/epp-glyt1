"""Run or resume the 40 selected 8WFJ GNINA searches with a frozen interpretation plan."""
import argparse
import csv
import ctypes
from ctypes import wintypes
from contextlib import redirect_stderr, redirect_stdout
import json
import msvcrt
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parent.parent
sys.path.insert(0, str(EXPERIMENT / "docking_8wfj_67"))
import run_gnina as gnina

SOURCE = HERE.parent / "candidates.csv"
SOURCE_HASH = "f216a6381b3a367b4cf81453cb57646d7baba611136d69927aebe289f18d307a"
SELECTION = HERE.parent / "selection.json"
SELECTION_HASH = "2ec1460f9ca8b0d47d9dd1eb9fb2e6bb6c7f2c81494a47cc34d2b20033879db1"
CACHE = Path(os.environ["LOCALAPPDATA"]) / "GlyT1Dock"
SCOPE = "disagreement_8wfj"


def checked_inputs():
    protocol, jobs = gnina.inputs(HERE)
    if gnina.digest(SOURCE) != SOURCE_HASH or gnina.digest(SELECTION) != SELECTION_HASH:
        raise ValueError("The original candidate list or its selection rule has changed.")
    with SOURCE.open(encoding="utf-8-sig", newline="") as stream:
        source = list(csv.DictReader(stream))
    with (HERE / "candidates.csv").open(encoding="utf-8-sig", newline="") as stream:
        prepared = list(csv.DictReader(stream))
    structures = {row["molecule_id"]: row["smiles"] for row in source}
    actual = {row["molecule_id"]: row["smiles"] for row in prepared}
    if len(source) != 40 or len(structures) != 40 or structures != actual or set(jobs) != set(structures):
        raise ValueError("Source IDs/structures do not match the 40 prepared searches.")
    return protocol, jobs


def check_other_guests():
    # A supervisor may have died while its guest remained active.
    command = ("Get-CimInstance Win32_Process -Filter \"Name = 'qemu-system-x86_64.exe'\" "
               "| Where-Object { $_.CommandLine -like '*GlyT1Dock*' } | Select-Object -ExpandProperty ProcessId")
    result = subprocess.run(["powershell.exe", "-NoProfile", "-NonInteractive", "-Command", command],
                            capture_output=True, text=True, check=True, creationflags=subprocess.CREATE_NO_WINDOW)
    if result.stdout.strip():
        raise RuntimeError("A GlyT1 docking guest is already running, PID " + result.stdout.strip())


def verify_outputs(protocol, jobs):
    manifest = json.loads((HERE / "gnina_runs.json").read_text(encoding="utf-8"))
    records = manifest["jobs"]
    if (len(records) != len(jobs) or {row["id"] for row in records} != set(jobs)
            or manifest["archive_protocol_sha256"] != gnina.archive.PROTOCOL_SHA256
            or manifest["binary_sha256"] != protocol["binary_sha256"]
            or manifest["thread_env"] != protocol["thread_env"]
            or manifest["candidate_csv_sha256"] != gnina.digest(HERE / "candidates.csv")):
        raise ValueError("GNINA manifest differs from the frozen cohort or protocol.")
    for row in records:
        actual = gnina.archive.evidence(jobs[row["id"]], HERE)
        if row["exit_code"] or any(row[key] != value for key, value in actual.items()):
            raise ValueError(f"Raw pose or log discrepancy for {row['id']}.")
    return sum(row["sdf_records"] for row in records)


def supervise(workers, ram_mb, criteria):
    runtime = CACHE / SCOPE
    runtime.mkdir(parents=True, exist_ok=True)
    with (runtime / "runner.lock").open("a+b") as lock:
        lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        protocol, jobs = checked_inputs()
        check_other_guests()
        status_file = HERE / "run_status.json"
        criteria_hash = gnina.digest(criteria)
        previous = json.loads(status_file.read_text(encoding="utf-8")) if status_file.exists() else {}
        if previous and previous["decision_protocol_sha256"] != criteria_hash:
            raise ValueError("The interpretation plan changed since the original run.")
        power = ctypes.WinDLL("kernel32", use_last_error=True).SetThreadExecutionState
        power.argtypes, power.restype = [wintypes.DWORD], wintypes.DWORD
        now = gnina.utc()
        state = {"started_utc": previous.get("started_utc", now), "session_started_utc": now,
                 "supervisor_pid": os.getpid(), "workers": workers, "ram_mb": ram_mb,
                 "source_candidates_sha256": SOURCE_HASH, "source_selection_sha256": SELECTION_HASH,
                 "decision_protocol": criteria.name, "decision_protocol_sha256": criteria_hash,
                 "prepared_candidates_sha256": gnina.digest(HERE / "candidates.csv"),
                 "planned": len(jobs), "stage": "running", "sleep_hold": bool(power(0x80000001))}
        try:
            for attempt, count in enumerate((workers, max(1, workers - 1)), start=1):
                state.update(attempt=attempt, active_workers=count, updated_utc=gnina.utc())
                gnina.replace_json(status_file, state)
                try:
                    gnina.run(CACHE, HERE, count, ram_mb, cohort=HERE, scratch_name=SCOPE)
                    break
                except RuntimeError as exc:
                    if attempt == 2:
                        raise
                    state["first_attempt_error"] = str(exc)
                    check_other_guests()
            poses = verify_outputs(protocol, jobs)
            if gnina.digest(criteria) != criteria_hash:
                raise ValueError("The pre-run interpretation plan changed during docking.")
            state.update(stage="complete", verified=len(jobs), poses=poses)
        except Exception as exc:
            state.update(stage="failed", error=repr(exc))
            progress_file = HERE / "progress.json"
            if progress_file.is_file():
                progress = json.loads(progress_file.read_text(encoding="utf-8"))
                state.update(verified=progress["verified"], errors=progress["errors"])
            raise
        finally:
            power(0x80000000)
            state.update(sleep_hold=False, finished_utc=gnina.utc(), updated_utc=gnina.utc())
            gnina.replace_json(status_file, state)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=range(1, 10), default=4)
    parser.add_argument("--ram-mb", type=int, default=2304)
    parser.add_argument("--criteria", type=Path, required=True)
    parser.add_argument("--log", type=Path)
    args = parser.parse_args()
    if args.log:
        with args.log.open("a", encoding="utf-8", buffering=1) as log:
            with redirect_stderr(log), redirect_stdout(log):
                supervise(args.workers, args.ram_mb, args.criteria.resolve(strict=True))
    else:
        supervise(args.workers, args.ram_mb, args.criteria.resolve(strict=True))
