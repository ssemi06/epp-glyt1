"""Supervise the replacement GNINA job and combine the two new batches with the original 67."""
import argparse
import ctypes
from ctypes import wintypes
import importlib.util
import json
import msvcrt
import os
from pathlib import Path
import subprocess
import sys
import time
from uuid import uuid4

HERE = Path(__file__).resolve().parent
MAIN = HERE.parent
spec = importlib.util.spec_from_file_location("primary_batch", MAIN / "launch.py")
primary = importlib.util.module_from_spec(spec)
spec.loader.exec_module(primary)
runner = primary.runner
SCOPE = "exploratory_expanded_replacement"
RUNTIME = primary.CACHE / SCOPE
KEY = "CHEMBL1160156"
FAILED = "CHEMBL195"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def await_primary():
    # The original supervisor's attached watcher performs a final verification of the 511 main jobs.
    # Wait for that specific process instance before publishing the 579-member ranking.
    state_path = primary.RUNTIME / "resolution_watcher.json"
    if state_path.is_file():
        state = read_json(state_path)
        with (primary.RUNTIME / "resolution_watcher.lock").open("a+b") as watcher_lock:
            watcher_lock.seek(0)
            try:
                msvcrt.locking(watcher_lock.fileno(), msvcrt.LK_NBLCK, 1)
            except OSError:
                watcher_alive = True
            else:
                watcher_alive = False
        if watcher_alive and state["stage"] in ("waiting", "finalizing"):
            kernel = ctypes.WinDLL("kernel32", use_last_error=True)
            kernel.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
            kernel.OpenProcess.restype = wintypes.HANDLE
            kernel.WaitForSingleObject.argtypes = (wintypes.HANDLE, wintypes.DWORD)
            kernel.WaitForSingleObject.restype = wintypes.DWORD
            kernel.CloseHandle.argtypes = (wintypes.HANDLE,)
            handle = kernel.OpenProcess(0x100000, False, state["watcher_pid"])
            if handle:
                try:
                    if kernel.WaitForSingleObject(handle, 0xFFFFFFFF):
                        raise ctypes.WinError(ctypes.get_last_error())
                finally:
                    kernel.CloseHandle(handle)
            elif ctypes.get_last_error() != 87:
                raise ctypes.WinError(ctypes.get_last_error())
    state_path = primary.RUNTIME / "supervisor.json"
    while True:
        state = read_json(state_path) if state_path.is_file() else {}
        if state.get("stage") in ("complete", "complete_with_input_failure"):
            return
        if state.get("stage") in ("failed", "awaiting_validated_input"):
            raise RuntimeError(f"Primary batch ended in {state['stage']}; review {state_path}")
        time.sleep(30)


def verify_final():
    _, original, main = primary.validate_panel()
    ranked_ids = original | main | {KEY}
    manifests = [(primary.PREVIOUS, original), (MAIN, main), (HERE, {KEY})]
    pose_count = 0
    for directory, expected in manifests:
        runs = read_json(directory / "gnina_runs.json")["jobs"]
        if len(runs) != len(expected) or {r["id"] for r in runs if not r["exit_code"]} != expected:
            raise ValueError(f"Manifest does not match actual cohort {directory.name}")
        pose_count += sum(r["sdf_records"] for r in runs)
    summary = read_json(MAIN / "summary.json")
    ranking = primary.read_rows(MAIN / "ranking.csv")
    audit = primary.read_rows(MAIN / "docking_audit.csv")
    if (len(original) != 67 or len(main) != 511 or len(ranked_ids) != 579
            or len(ranking) != 579 or {r["molecule_id"] for r in ranking} != ranked_ids
            or len(audit) != 580 or {r["molecule_id"] for r in audit} != ranked_ids | {FAILED}
            or {r["molecule_id"] for r in audit if r["outcome"] == "input_geometry_failed"} != {FAILED}
            or not primary.resolved_unavailable({FAILED}) or summary.get("status") != "complete_with_replacement"
            or summary.get("ligands") != 579 or summary.get("new_ligands") != 512
            or summary.get("audit_ligands") != 580 or summary.get("scaffolds") != 536
            or summary.get("replacement_ids") != [KEY] or summary.get("unavailable_ids") != [FAILED]
            or summary.get("poses") != pose_count or summary.get("ranking_sha256") != runner.digest(MAIN / "ranking.csv")):
        raise ValueError("Combined ranking, audit, counts or hashes differ from the replacement plan")
    return pose_count


def supervise(args):
    state = {"supervisor_pid": os.getpid(), "started_utc": runner.utc(), "workers": 1,
             "ram_mb": args.ram_mb, "replacement_id": KEY, "unavailable_id": FAILED,
             "primary_planned": 511, "replacement_planned": 1, "requested_new": 512}
    state_file = MAIN / "combined_progress.json"
    with (RUNTIME / "runner.lock").open("a+b") as lock:
        lock.seek(0)
        try:
            msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError:
            print("The replacement supervisor is already running.", flush=True)
            return
        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        power = kernel.SetThreadExecutionState
        power.argtypes, power.restype = (wintypes.DWORD,), wintypes.DWORD
        try:
            requested, original, main = primary.validate_panel()
            selection = read_json(HERE / "selection.json")
            if (KEY in requested | original or requested - main != {FAILED}
                    or not primary.resolved_unavailable({FAILED})
                    or [r["molecule_id"] for r in primary.read_rows(HERE / "candidates.csv")] != [KEY]
                    or selection["n_new"] != 1 or selection["n_ready"] != 1):
                raise ValueError("Replacement cohort or unavailable molecule differs")
            state.update(stage="docking_replacement", sleep_hold=bool(power(0x80000001)))
            runner.replace_json(state_file, state)
            for attempt in range(2):
                try:
                    runner.run(primary.CACHE, HERE, 1, args.ram_mb, cohort=HERE, scratch_name=SCOPE)
                    break
                except RuntimeError:
                    if attempt:
                        raise
            power(0x80000000)
            state.update(stage="replacement_verified_waiting_for_main", replacement_verified=1,
                         sleep_hold=False, updated_utc=runner.utc())
            runner.replace_json(state_file, state)
            await_primary()
            with (primary.RUNTIME / "runner.lock").open("a+b") as main_lock:
                main_lock.seek(0)
                msvcrt.locking(main_lock.fileno(), msvcrt.LK_LOCK, 1)
                state.update(stage="combining_all_batches", updated_utc=runner.utc())
                runner.replace_json(state_file, state)
                subprocess.run([sys.executable, "-B", str(MAIN / "summarize.py"), "--with-replacement"],
                               cwd=MAIN, check=True, creationflags=subprocess.CREATE_NO_WINDOW)
                poses = verify_final()
                state.update(stage="complete_with_replacement", verified_new=512, combined_ligands=579,
                             audited_ligands=580, combined_poses=poses, finished_utc=runner.utc())
                runner.replace_json(state_file, state)
        except Exception as exc:
            state.update(stage="failed", reason=repr(exc), finished_utc=runner.utc(), sleep_hold=False)
            runner.replace_json(state_file, state)
            raise
        finally:
            power(0x80000000)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--foreground", action="store_true")
    parser.add_argument("--ram-mb", type=int, default=1792)
    args = parser.parse_args()
    RUNTIME.mkdir(exist_ok=True)
    if args.foreground:
        supervise(args)
        return
    log = RUNTIME / f"supervisor-{uuid4().hex[:12]}.log"
    with log.open("xb") as stream:
        child = subprocess.Popen([sys.executable, "-B", "-u", str(Path(__file__).resolve()), "--foreground",
                                  "--ram-mb", str(args.ram_mb)], cwd=HERE, stdin=subprocess.DEVNULL,
                                 stdout=stream, stderr=subprocess.STDOUT,
                                 creationflags=subprocess.DETACHED_PROCESS | subprocess.CREATE_NEW_PROCESS_GROUP)
    print(f"Replacement launcher {child.pid}, log {log}")


if __name__ == "__main__":
    main()
