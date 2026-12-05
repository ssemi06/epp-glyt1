"""Keep Windows awake during a GNINA batch, resume once after an exit, and verify the final ranking."""
import argparse
import csv
import ctypes
from ctypes import wintypes
import hashlib
import json
import msvcrt
import os
from pathlib import Path
import subprocess
import sys

from run_gnina import HERE, replace_json, utc


def wait_for_pid(kernel, pid):
    # Holding the handle follows this instance even if Windows reuses its process ID.
    handle = kernel.OpenProcess(0x00100000, False, pid)
    if not handle:
        error = ctypes.get_last_error()
        if error == 87:
            return
        raise ctypes.WinError(error)
    try:
        if kernel.WaitForSingleObject(handle, 0xffffffff):
            raise ctypes.WinError(ctypes.get_last_error())
    finally:
        kernel.CloseHandle(handle)


def checkpoint_count():
    path = HERE / "gnina_runs.json"
    if not path.exists():
        return 0
    data = json.loads(path.read_text(encoding="utf-8"))
    return len({r["id"] for r in data["jobs"] if r["exit_code"] == 0})


def verify_summary():
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    ranking = HERE / "ranking.csv"
    with ranking.open(encoding="utf-8", newline="") as f:
        ranked = list(csv.DictReader(f))
    with (HERE / "pose_scores.csv").open(encoding="utf-8", newline="") as f:
        modes = list(csv.DictReader(f))
    if (summary["ligands"] != 67 or summary["scaffolds"] != 24
            or len({r["molecule_id"] for r in ranked}) != 67 or len(ranked) != 67
            or summary["poses"] != len(modes) or not 67 <= len(modes) <= 670
            or summary["ranking_sha256"] != hashlib.sha256(ranking.read_bytes()).hexdigest()):
        raise ValueError("Final ranking, pose count, cohort size or hash verification failed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("session", type=Path, help="The live guest's scratch directory")
    args = parser.parse_args()
    session = args.session.resolve()
    cache = session.parent.parent
    original = json.loads((session / "status.json").read_text(encoding="utf-8"))
    state_file = session / "watcher.json"
    state = {"watcher_pid": os.getpid(), "created_utc": utc(), "session": str(session)}
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
    kernel.OpenProcess.restype = wintypes.HANDLE
    kernel.WaitForSingleObject.argtypes = (wintypes.HANDLE, wintypes.DWORD)
    kernel.WaitForSingleObject.restype = wintypes.DWORD
    kernel.CloseHandle.argtypes = (wintypes.HANDLE,)
    kernel.SetThreadExecutionState.argtypes = (wintypes.DWORD,)
    kernel.SetThreadExecutionState.restype = wintypes.DWORD
    continuous, system_required = 0x80000000, 0x1
    with (session.parent / "watcher.lock").open("a+b") as lock:
        lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        if not kernel.SetThreadExecutionState(continuous | system_required):
            raise ctypes.WinError(ctypes.get_last_error())
        try:
            state.update(stage="monitoring", idle_sleep_held=True)
            replace_json(state_file, state)
            wait_for_pid(kernel, original["host_pid"])
            wait_for_pid(kernel, original["guest_pid"])
            count = checkpoint_count()
            if count < 67:
                # A smaller pool also relieves memory if a guest failed under load.
                retry_workers = max(1, original["workers"] - 2)
                state.update(stage="retrying", original_verified=count, retry_workers=retry_workers)
                replace_json(state_file, state)
                with (session / "retry.log").open("w", encoding="utf-8") as f:
                    cmd = [sys.executable, "-B", "-u", str(HERE / "run_gnina.py"), "--cache", str(cache),
                           "--workers", str(retry_workers), "--ram-mb", str(original["ram_mb"])]
                    result = subprocess.run(cmd, cwd=HERE, stdout=f, stderr=subprocess.STDOUT,
                                            creationflags=subprocess.CREATE_NO_WINDOW)
                if result.returncode or checkpoint_count() != 67:
                    raise RuntimeError(f"One retry ended with {checkpoint_count()}/67. See {session / 'retry.log'}")
            state["stage"] = "summarizing"
            replace_json(state_file, state)
            with (session / "summarize.log").open("w", encoding="utf-8") as log:
                subprocess.run([sys.executable, "-B", str(HERE / "summarize.py")], check=True, cwd=HERE,
                               stdout=log, stderr=subprocess.STDOUT, creationflags=subprocess.CREATE_NO_WINDOW)
            verify_summary()
            state.update(stage="complete", verified=67, finished_utc=utc())
        except Exception as exc:
            state.update(stage="failed", reason=str(exc), finished_utc=utc())
            raise
        finally:
            kernel.SetThreadExecutionState(continuous)
            state["idle_sleep_held"] = False
            replace_json(state_file, state)


if __name__ == "__main__":
    main()
