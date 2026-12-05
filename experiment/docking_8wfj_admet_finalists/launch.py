"""Start or resume the separate 8WFJ GNINA cohort of three fixed-ADMET finalists."""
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

IDS = {"CHEMBL4931612", "CHEMBL4575765", "CHEMBL3717903"}
CACHE = Path(os.environ["LOCALAPPDATA"]) / "GlyT1Dock"
SCOPE = "admet_finalists_8wfj"
RUNTIME = CACHE / SCOPE


def supervise(workers, ram_mb, logfile):
    plan, jobs = runner.inputs(HERE)
    if set(jobs) != IDS:
        raise ValueError("Prepared molecules differ from the fixed ADMET three.")
    state_file = HERE / "run_status.json"
    state = {"started_utc": runner.utc(), "supervisor_pid": os.getpid(), "log": logfile,
             "molecules": list(jobs), "workers": workers, "ram_mb": ram_mb, "stage": "running"}
    power = ctypes.WinDLL("kernel32", use_last_error=True).SetThreadExecutionState
    power.argtypes, power.restype = (wintypes.DWORD,), wintypes.DWORD
    with (RUNTIME / "runner.lock").open("a+b") as lock:
        lock.seek(0)
        try:
            msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError:
            print("Finalist docking is already running.", flush=True)
            return
        state["sleep_hold"] = bool(power(0x80000001))
        try:
            for attempt in (1, 2):
                active_workers = workers if attempt == 1 else 1
                state.update(attempt=attempt, active_workers=active_workers)
                runner.replace_json(state_file, state)
                try:
                    runner.run(CACHE, HERE, active_workers, ram_mb, cohort=HERE, scratch_name=SCOPE)
                    break
                except RuntimeError as exc:
                    state["error_first_attempt"] = str(exc)
                    if attempt == 2:
                        raise
            manifest = json.loads((HERE / "gnina_runs.json").read_text(encoding="utf-8"))
            records = manifest["jobs"]
            if (len(records) != len(IDS) or {row["id"] for row in records} != IDS
                    or manifest["binary_sha256"] != plan["binary_sha256"]):
                raise ValueError("The completed manifest differs from the three-member plan.")
            for row in records:
                check = runner.archive.evidence(jobs[row["id"]], HERE)
                if row["exit_code"] or any(row[name] != value for name, value in check.items()):
                    raise ValueError(f"Pose/log record mismatch for {row['id']}")
            state.update(stage="complete", verified=len(records), poses=sum(r["sdf_records"] for r in records))
        except Exception as exc:
            state.update(stage="failed", reason=repr(exc))
            raise
        finally:
            power(0x80000000)
            state.update(sleep_hold=False, finished_utc=runner.utc())
            runner.replace_json(state_file, state)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--foreground", action="store_true")
    parser.add_argument("--workers", type=int, choices=(1, 2, 3), default=2)
    parser.add_argument("--ram-mb", type=int, default=1792)
    parser.add_argument("--log-path", help=argparse.SUPPRESS)
    args = parser.parse_args()
    RUNTIME.mkdir(exist_ok=True)
    if args.foreground:
        if args.log_path:
            with Path(args.log_path).open("a", encoding="utf-8", buffering=1) as stream:
                with redirect_stdout(stream), redirect_stderr(stream):
                    supervise(args.workers, args.ram_mb, args.log_path)
        else:
            supervise(args.workers, args.ram_mb, None)
        return
    _, jobs = runner.inputs(HERE)
    if set(jobs) != IDS:
        raise ValueError("Expected the three fixed-ADMET finalist input structures before launching.")
    logfile = RUNTIME / f"supervisor-{uuid4().hex[:12]}.log"
    cmd = subprocess.list2cmdline([sys.executable, "-B", "-u", str(Path(__file__).resolve()), "--foreground",
                                  "--workers", str(args.workers), "--ram-mb", str(args.ram_mb), "--log-path", str(logfile)])
    # Win32_Process.Create is issued by the Windows service, independent of the launching terminal's job.
    ps = """
$ErrorActionPreference = 'Stop'
$startup = New-CimInstance -ClassName Win32_ProcessStartup -ClientOnly -Property @{ShowWindow=[uint16]0}
$params = @{CommandLine=$env:ADMET_GNINA_COMMAND;CurrentDirectory=$env:ADMET_GNINA_DIRECTORY;ProcessStartupInformation=$startup}
$process = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments $params
if ($process.ReturnValue -ne 0) { throw "Win32_Process.Create returned $($process.ReturnValue)" }
$process.ProcessId
"""
    encoded = base64.b64encode(ps.encode("utf-16le")).decode("ascii")
    pid = subprocess.check_output(["powershell.exe", "-NoProfile", "-NonInteractive", "-EncodedCommand", encoded],
                                  env={**os.environ, "ADMET_GNINA_COMMAND": cmd, "ADMET_GNINA_DIRECTORY": str(HERE)},
                                  creationflags=subprocess.CREATE_NO_WINDOW, text=True).strip()
    print(f"Finalist launcher {pid}; log {logfile}")


if __name__ == "__main__":
    main()
