"""Start or resume the seven new rank-sensitivity ligand searches on the frozen 8WFJ protocol."""
import argparse
import base64
from contextlib import redirect_stderr, redirect_stdout
import ctypes
from ctypes import wintypes
import json
import msvcrt
import os
from pathlib import Path
import subprocess
import sys
from uuid import uuid4


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "docking_8wfj_67"))
import run_gnina as runner

IDS = {"CHEMBL151463", "CHEMBL2356493", "CHEMBL4520803", "CHEMBL4545680",
       "CHEMBL4558027", "CHEMBL4991028", "CHEMBL86546"}
CACHE = Path(os.environ["LOCALAPPDATA"]) / "GlyT1Dock"
SCOPE = "rank_sensitivity_8wfj"
RUNTIME = CACHE / SCOPE


def validate_inputs():
    plan, jobs = runner.inputs(HERE)
    if set(jobs) != IDS:
        raise ValueError("Prepared input identities differ from the seven frozen rank-sensitivity molecules.")
    return plan, jobs


def active_guest():
    previous = HERE / "progress.json"
    if not previous.is_file():
        return None
    session = json.loads(previous.read_text(encoding="utf-8"))
    pid = session.get("guest_pid")
    if not isinstance(pid, int):
        return None
    scratch = Path(session["scratch"]).resolve()
    if scratch.parent != RUNTIME.resolve():
        raise ValueError("Previous session cache is outside the rank-sensitivity scope.")
    script = ("$p=Get-CimInstance Win32_Process -Filter ('ProcessId='+$env:GLYT1_RANK_PID);"
              "if ($p) {$p|Select-Object ExecutablePath,CommandLine|ConvertTo-Json -Compress}")
    checked = subprocess.run(["powershell.exe", "-NoProfile", "-NonInteractive", "-Command", script],
                             env={**os.environ, "GLYT1_RANK_PID": str(pid)}, check=True,
                             capture_output=True, text=True, creationflags=subprocess.CREATE_NO_WINDOW)
    if not checked.stdout.strip():
        return None
    process = json.loads(checked.stdout)
    exe = CACHE / "vm/qemu-portable/qemu-system-x86_64.exe"
    if (Path(process["ExecutablePath"] or "").resolve() == exe.resolve()
            and str(scratch / "queue.cpio").lower() in (process["CommandLine"] or "").lower()):
        return pid
    return None


def supervise(workers, ram_mb, logfile):
    with (RUNTIME / "runner.lock").open("a+b") as lock:
        lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        plan, jobs = validate_inputs()
        existing = active_guest()
        if existing:
            raise RuntimeError(f"Existing rank-sensitivity guest PID {existing} is still active.")
        power = ctypes.WinDLL("kernel32", use_last_error=True).SetThreadExecutionState
        power.argtypes, power.restype = [wintypes.DWORD], wintypes.DWORD
        state = {"started_utc": runner.utc(), "supervisor_pid": os.getpid(), "log": str(logfile),
                 "molecules": list(jobs), "workers": workers, "ram_mb": ram_mb, "stage": "running",
                 "sleep_hold": bool(power(0x80000001))}
        state_file = HERE / "run_status.json"
        try:
            for attempt, active in enumerate((workers, max(1, workers - 1)), start=1):
                state.update(attempt=attempt, active_workers=active, updated_utc=runner.utc())
                runner.replace_json(state_file, state)
                try:
                    runner.run(CACHE, HERE, active, ram_mb, cohort=HERE, scratch_name=SCOPE)
                    break
                except RuntimeError as exc:
                    state["last_run_error"] = str(exc)
                    if attempt == 2:
                        raise
            manifest = json.loads((HERE / "gnina_runs.json").read_text(encoding="utf-8"))
            records = manifest["jobs"]
            if (len(records) != len(IDS) or {r["id"] for r in records} != IDS
                    or manifest["binary_sha256"] != plan["binary_sha256"]
                    or manifest["candidate_csv_sha256"] != runner.digest(HERE / "candidates.csv")
                    or manifest["archive_protocol_sha256"] != runner.archive.PROTOCOL_SHA256
                    or manifest["thread_env"] != plan["thread_env"]):
                raise ValueError("Final manifest settings or molecule list differ from the frozen inputs.")
            for record in records:
                evidence = runner.archive.evidence(jobs[record["id"]], HERE)
                if record["exit_code"] or any(record[name] != value for name, value in evidence.items()):
                    raise ValueError(f"Pose/log validation failed for {record['id']}.")
            state.update(stage="complete", verified=len(records), poses=sum(r["sdf_records"] for r in records))
        except Exception as exc:
            state.update(stage="failed", error=repr(exc))
            raise
        finally:
            power(0x80000000)
            state.update(sleep_hold=False, finished_utc=runner.utc())
            runner.replace_json(state_file, state)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=range(1, 8), default=4)
    parser.add_argument("--ram-mb", type=int, default=2304)
    parser.add_argument("--foreground", action="store_true")
    parser.add_argument("--log-path", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    RUNTIME.mkdir(parents=True, exist_ok=True)
    if args.foreground:
        if args.log_path:
            with args.log_path.open("a", encoding="utf-8", buffering=1) as stream:
                with redirect_stdout(stream), redirect_stderr(stream):
                    supervise(args.workers, args.ram_mb, args.log_path)
        else:
            supervise(args.workers, args.ram_mb, "")
        return
    validate_inputs()
    logfile = RUNTIME / f"supervisor-{uuid4().hex[:12]}.log"
    cmd = subprocess.list2cmdline([sys.executable, "-B", "-u", str(Path(__file__).resolve()), "--foreground",
                                   "--workers", str(args.workers), "--ram-mb", str(args.ram_mb), "--log-path", str(logfile)])
    script = """
$ErrorActionPreference = 'Stop'
$startup = New-CimInstance -ClassName Win32_ProcessStartup -ClientOnly -Property @{ShowWindow=[uint16]0}
$options = @{CommandLine=$env:GLYT1_RANK_COMMAND;CurrentDirectory=$env:GLYT1_RANK_DIR;ProcessStartupInformation=$startup}
$created = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments $options
if ($created.ReturnValue -ne 0) { throw "Win32_Process.Create returned $($created.ReturnValue)" }
$created.ProcessId
"""
    encoded = base64.b64encode(script.encode("utf-16le")).decode("ascii")
    process = subprocess.run(["powershell.exe", "-NoProfile", "-NonInteractive", "-EncodedCommand", encoded],
                             env={**os.environ, "GLYT1_RANK_COMMAND": cmd, "GLYT1_RANK_DIR": str(HERE)},
                             capture_output=True, text=True, check=True, creationflags=subprocess.CREATE_NO_WINDOW)
    print(f"Rank-sensitivity WMI launcher PID {process.stdout.strip()}, log {logfile}")


if __name__ == "__main__":
    main()
