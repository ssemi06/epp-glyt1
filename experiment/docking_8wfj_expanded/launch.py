"""Launch or resume the 512 new 8WFJ GNINA searches with Windows background supervision."""
import argparse
import csv
import ctypes
from ctypes import wintypes
import importlib.util
import json
import msvcrt
import os
from pathlib import Path
import subprocess
import sys
from uuid import uuid4

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "docking_8wfj_67"
sys.path.insert(0, str(PREVIOUS))
import run_gnina as runner

CACHE = Path(os.environ["LOCALAPPDATA"]) / "GlyT1Dock"
SCOPE = "exploratory_expanded"
RUNTIME = CACHE / SCOPE
PANEL = HERE.parent / "docking_selection_design/recommended_panel.csv"


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def validate_panel():
    panel = read_rows(PANEL)
    original = {r["molecule_id"] for r in read_rows(PREVIOUS / "candidates.csv")}
    expected = [r["molecule_id"] for r in panel if r["docking_status"] == "proposed_new"]
    inputs = [r["molecule_id"] for r in read_rows(HERE / "candidates.csv")]
    retained = [r["molecule_id"] for r in panel if r["docking_status"] == "already_docked"]
    selected = json.loads((HERE / "selection.json").read_text(encoding="utf-8"))
    ready = set(inputs)
    missing = set(expected) - ready
    if (len(original) != 67 or len(panel) != 579 or len(set(expected)) != 512
            or len(retained) != 67 or set(retained) != original or original.intersection(expected)
            or inputs != [key for key in expected if key in ready] or selected["n_new"] != len(expected)
            or selected.get("n_ready", len(expected)) != len(inputs) or selected["n_total"] != len(panel)
            or missing - {"CHEMBL195"}):
        raise ValueError("Prepared input identities must match the frozen 579-member panel")
    return set(expected), original, ready


def resolved_unavailable(missing):
    path = HERE / "preparation_resolution.json"
    if not path.is_file():
        return False
    resolution = json.loads(path.read_text(encoding="utf-8"))
    return resolution.get("final") is True and set(resolution.get("unavailable_ids", [])) == missing


def verify_result(expected_new, original, unavailable):
    runs = json.loads((HERE / "gnina_runs.json").read_text(encoding="utf-8"))["jobs"]
    if len(runs) != len(expected_new) or {r["id"] for r in runs if not r["exit_code"]} != expected_new:
        raise ValueError("The successful GNINA checkpoints do not match the planned additions")
    previous = json.loads((PREVIOUS / "gnina_runs.json").read_text(encoding="utf-8"))["jobs"]
    total_poses = sum(r["sdf_records"] for r in runs + previous)
    summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
    ranks = read_rows(HERE / "ranking.csv")
    if (len(ranks) != len(expected_new | original) or {r["molecule_id"] for r in ranks} != original | expected_new
            or summary["poses"] != total_poses or summary["ligands"] != len(ranks)):
        raise ValueError("Combined ranking differs from the planned molecules or verified pose counts")
    if unavailable and (not resolved_unavailable(unavailable) or summary.get("status") != "complete_with_input_failure"
                        or summary.get("planned_ligands") != len(ranks) + len(unavailable)
                        or summary.get("new_ligands") != len(expected_new)
                        or set(summary.get("unavailable_ids", [])) != unavailable):
        raise ValueError("Partial results must identify the resolved missing ligand and actual completed counts")
    return total_poses


def supervise(args):
    state_file = RUNTIME / "supervisor.json"
    state = {"supervisor_pid": os.getpid(), "started_utc": runner.utc(), "workers": args.workers,
             "ram_mb": args.ram_mb, "logs": args.log_path, "output": str(HERE), "sleep_hold": False}
    with (RUNTIME / "runner.lock").open("a+b") as lock:
        lock.seek(0)
        try:
            msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError as exc:
            raise RuntimeError(f"Another expanded supervisor has the lock. See {state_file}") from exc
        power = ctypes.WinDLL("kernel32", use_last_error=True).SetThreadExecutionState
        power.argtypes, power.restype = (wintypes.DWORD,), wintypes.DWORD
        continuous, system = 0x80000000, 1
        try:
            state["stage"] = "validating"
            runner.replace_json(state_file, state)
            expected, original, ready = validate_panel()
            state["sleep_hold"] = bool(power(continuous | system))
            replacement = HERE / "replacement"
            combined = HERE / "combined_progress.json"
            already_combined = combined.is_file() and json.loads(combined.read_text(encoding="utf-8")).get(
                "stage") == "complete_with_replacement"
            if (replacement / "selection.json").is_file() and not already_combined:
                # A relaunch after a restart also restores the one-job coordinator; its own lock deduplicates it.
                subprocess.run([sys.executable, "-B", str(replacement / "launch.py")], cwd=HERE, check=True,
                               creationflags=subprocess.CREATE_NO_WINDOW)
            while True:
                state.update(planned_new=len(expected), prepared_new=len(ready),
                             pending_preparation=sorted(expected - ready))
                for attempt, workers in enumerate((args.workers, max(1, args.workers - 2)), start=1):
                    if (HERE / "acceleration/USER_STOP").exists():
                        state["stage"] = "user_stopped"
                        return
                    state.update(stage="docking", attempt=attempt, active_worker_limit=workers)
                    runner.replace_json(state_file, state)
                    try:
                        runner.run(CACHE, HERE, workers, args.ram_mb, cohort=HERE, scratch_name=SCOPE)
                        break
                    except RuntimeError as exc:
                        if attempt == 2:
                            raise
                        state["first_attempt_error"] = str(exc)
                        print(f"{runner.utc()} retrying unfinished molecules: {exc}", flush=True)
                if ready == expected:
                    break
                _, _, next_ready = validate_panel()
                if not ready < next_ready:
                    if resolved_unavailable(expected - ready):
                        break
                    state.update(stage="awaiting_validated_input", verified_new=len(ready))
                    return
                ready = next_ready
            state["stage"] = "summarizing"
            runner.replace_json(state_file, state)
            if already_combined:
                # Re-verifying the main batch after completion must preserve the published replacement ranking.
                subprocess.run([sys.executable, "-B", str(HERE / "summarize.py"), "--with-replacement"],
                               cwd=HERE, check=True, creationflags=subprocess.CREATE_NO_WINDOW)
                spec = importlib.util.spec_from_file_location("replacement_finalizer", replacement / "launch.py")
                finalizer = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(finalizer)
                poses = finalizer.verify_final()
                state.update(stage="complete", verified_new=len(ready), combined_ligands=579, combined_poses=poses)
                return
            subprocess.run([sys.executable, "-B", str(HERE / "summarize.py")], cwd=HERE, check=True,
                           creationflags=subprocess.CREATE_NO_WINDOW)
            missing = expected - ready
            poses = verify_result(ready, original, missing)
            state.update(stage="complete_with_input_failure" if missing else "complete",
                         verified_new=len(ready), unavailable_ids=sorted(missing), combined_poses=poses)
            progress_file = HERE / "progress.json"
            progress = json.loads(progress_file.read_text(encoding="utf-8"))
            progress.update(stage=state["stage"], planned_new=len(expected), verified_new=len(ready),
                            unavailable_ids=sorted(missing), combined_poses=poses, updated_utc=runner.utc())
            runner.replace_json(progress_file, progress)
        except BaseException as exc:
            state.update(stage="failed", reason=repr(exc))
            raise
        finally:
            power(continuous)
            state.update(sleep_hold=False, finished_utc=runner.utc())
            runner.replace_json(state_file, state)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=7, choices=range(1, 10))
    parser.add_argument("--ram-mb", type=int, default=4608)
    parser.add_argument("--foreground", action="store_true")
    parser.add_argument("--managed", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--log-path", help=argparse.SUPPRESS)
    args = parser.parse_args()
    acceleration = HERE / "acceleration"
    if (acceleration / "USER_STOP").exists():
        print("USER_STOP present; automatic launches are paused.")
        return
    if (acceleration / "queue.json").exists():
        state_file = acceleration / "handoff_state.json"
        state = json.loads(state_file.read_text(encoding="utf-8")) if state_file.exists() else {}
        if args.managed:
            if not args.foreground or state.get("phase") != "managed" or not (acceleration / "merge.json").exists():
                raise RuntimeError("Managed resume requires the coordinator's verified checkpoint merge")
        elif state.get("phase") != "complete":
            subprocess.run([sys.executable, "-B", str(acceleration / "handoff.py")], cwd=HERE, check=True)
            return
    RUNTIME.mkdir(parents=True, exist_ok=True)
    if args.foreground:
        supervise(args)
        return
    log = RUNTIME / f"supervisor-{uuid4().hex[:12]}.log"
    with log.open("xb") as stream:
        proc = subprocess.Popen([sys.executable, "-B", "-u", str(Path(__file__).resolve()), "--foreground",
                                 "--workers", str(args.workers), "--ram-mb", str(args.ram_mb), "--log-path", str(log)],
                                cwd=HERE, stdin=subprocess.DEVNULL, stdout=stream, stderr=subprocess.STDOUT,
                                creationflags=subprocess.DETACHED_PROCESS | subprocess.CREATE_NEW_PROCESS_GROUP)
    print(f"Supervisor PID {proc.pid}; {log}")


if __name__ == "__main__":
    main()
