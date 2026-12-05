"""Coordinate the local 8WFJ prefix and suffix workers, then resume the verified union."""

import argparse
import base64
from datetime import datetime, timezone
import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback

import psutil

from evidence import HERE, MAIN, FLOOR, FROZEN, claims, merge, owned, primary, read, runner

RUNTIME = primary.RUNTIME
SIDE_RUNTIME = primary.CACHE / "sidecar_8wfj"
STATE = HERE / "handoff_state.json"
STATUS = HERE / "integrated_progress.json"
USER_STOP = HERE / "USER_STOP"
DRAIN = HERE / "DRAIN"
LAUNCH = MAIN / "launch.py"
WORKERS = 7
RAM = 4608


def store(state, phase=None, **fields):
    if phase:
        state["phase"] = phase
    state.update(updated_utc=runner.utc(), **fields)
    runner.replace_json(STATE, state)


def same_path(a, b):
    return os.path.normcase(os.path.abspath(a)) == os.path.normcase(os.path.abspath(b))


def main_process(pid, script, argv, created_at=None):
    if not pid:
        return None
    try:
        proc = psutil.Process(pid)
        args = proc.cmdline()
        if (not any(same_path(part, script) for part in args) or not set(argv) <= set(args)
                or (created_at is not None and abs(proc.create_time() - created_at) > .05)):
            return None
        return proc
    except (psutil.NoSuchProcess, psutil.ZombieProcess):
        return None


def invocation(progress):
    """Only the dedicated runtime's initrd and supervisor logfile can identify the old processes."""
    scratch = Path(progress["scratch"]).resolve()
    if scratch.parent != RUNTIME.resolve():
        raise ValueError("Unexpected canonical QEMU scratch directory")
    state = read(RUNTIME / "supervisor.json", {})
    log = Path(state.get("logs") or ".").resolve()
    host = None
    if log.parent == RUNTIME.resolve() and state.get("supervisor_pid") == progress.get("host_pid"):
        host = main_process(progress.get("host_pid"), LAUNCH, ["--foreground", "--log-path", str(log)])
        if host and abs(host.create_time() - datetime.fromisoformat(state["started_utc"]).timestamp()) > 30:
            raise ValueError("Canonical supervisor creation time differs")
    guest = main_process(progress.get("guest_pid"), primary.CACHE / "vm/qemu-portable/qemu-system-x86_64.exe",
                         ["-initrd", str(scratch / "queue.cpio")])
    if guest and (abs(guest.create_time() - datetime.fromisoformat(progress["host_started_utc"]).timestamp()) > 60
                  or (host and guest.ppid() != host.pid)):
        raise ValueError("Canonical guest differs from the recorded creation time or process hierarchy")
    return host, guest


def verified_ids(folder):
    return {r["id"] for r in read(folder / "gnina_runs.json", {"jobs": []})["jobs"] if r["exit_code"] == 0}


def overview(state, ids):
    queue = read(HERE / "queue.json")
    reserved = claims(queue, ids)
    progress = read(MAIN / "progress.json", {})
    main = verified_ids(MAIN)
    tail = set()
    side_active = {}
    side_scopes = []
    for name, assigned in reserved.items():
        folder = HERE / name
        verified = verified_ids(folder)
        if not verified <= assigned or tail & verified:
            raise ValueError("Conflicting sidecar output identity")
        tail.update(verified)
        if not verified >= assigned:
            partial = read(folder / "progress.json", {})
            side_active.update(partial.get("active", {}))
            if partial.get("guest_pid"):
                side_scopes.append((name, partial))
    front_active = progress.get("active", {})
    index = {key: i for i, key in enumerate(ids, 1)}
    if not (main | set(front_active)) <= set(index):
        raise ValueError("Canonical progress contains an unplanned ID")
    frontier = max((index[key] for key in main | set(front_active)), default=0)
    if state["phase"] in ("parallel", "draining") and ((main | set(front_active)) & set().union(*reserved.values())):
        raise ValueError("Canonical execution has reached a sidecar reservation")
    old = verified_ids(primary.PREVIOUS)
    replacement = verified_ids(MAIN / "replacement")
    all_ids = old | main | tail | replacement
    if len(old) != 67 or old & set(ids) or replacement != {"CHEMBL1160156"} or replacement & (old | set(ids)):
        raise ValueError("Archived, primary and replacement identities differ")
    report = {"updated_utc": runner.utc(), "phase": state["phase"], "total_verified_unique": len(all_ids),
              "total_planned": 579, "archived": len(old), "primary_manifest": len(main),
              "isolated_tail_verified": len(tail), "tail_already_in_primary": len(main & tail),
              "replacement": len(replacement), "verified_expansion_union": len(main | tail),
              "main_frontier_1based": frontier, "tail_floor_1based": FLOOR,
              "main_input_sha256": FROZEN, "main_progress_updated": progress.get("updated_utc"),
              "main_active": list(front_active), "isolated_active": list(side_active),
              "main_errors": progress.get("errors", {}), "sidecar": read(HERE / "state.json", {}),
              "main_workers": progress.get("workers"), "source_manifests": ["../gnina_runs.json",
                 "../../docking_8wfj_67/gnina_runs.json", "../replacement/gnina_runs.json",
                 *[name + "/gnina_runs.json" for name in reserved]]}
    report["qemu_power_hint"] = power_hints(progress, side_scopes)
    runner.replace_json(STATUS, report)
    return progress, frontier


def power_hints(main, sides):
    """Reuse the existing process identity checks. An unavailable Windows power hint does not stop docking."""
    try:
        from power_hint import apply_hint
        exe = primary.CACHE / "vm/qemu-portable/qemu-system-x86_64.exe"
        candidates = []
        host, guest = invocation(main)
        if host and guest:
            candidates.append(("main", guest, Path(main["scratch"]) / "queue.cpio"))
        for name, session in sides:
            scratch = Path(session["scratch"]).resolve()
            if scratch.parent != SIDE_RUNTIME / name:
                continue
            source = scratch / "queue.cpio"
            host = main_process(session.get("host_pid"), HERE / "produce.py", [])
            guest = main_process(session.get("guest_pid"), exe, ["-initrd", str(source)])
            if host and guest and host.pid == guest.ppid() and abs(
                    guest.create_time() - datetime.fromisoformat(session["host_started_utc"]).timestamp()) <= 60:
                candidates.append((name, guest, source))
        return {name: {"pid": guest.pid, "hint": apply_hint(guest.pid, source, exe)}
                for name, guest, source in candidates}
    except Exception as exc:
        return {"unavailable": str(exc)}


def retirement_window(frontier, partial_minutes):
    return frontier >= FLOOR - 10 or (frontier >= FLOOR - 24 and partial_minutes <= 15)


def latest_transmission_complete(scratch):
    # The host copies a complete serial frame before committing the atomic jobs manifest.
    last_result = last_end = None
    with (scratch / "console.log").open(encoding="utf-8", errors="replace") as stream:
        for line in stream:
            if line.startswith("__RESULT__ "):
                last_result = line.split()[1]
            elif line.startswith("__END__ "):
                last_end = line.split()[1]
    committed = verified_ids(MAIN) | set(read(MAIN / "progress.json", {}).get("errors", {}))
    return last_result == last_end and (last_end is None or last_end in committed)


def retire(state, progress):
    host, guest = invocation(progress)
    if not host and not guest:
        return
    saved = state.get("retiring")
    identity = {k: [p.pid, p.create_time()] for k, p in (("host", host), ("guest", guest)) if p}
    if saved and any(saved.get(k) != v for k, v in identity.items()):
        raise ValueError("Retiring process identity changed")
    store(state, retiring=saved or identity, retiring_scratch=progress["scratch"])
    suspended = False
    try:
        if guest:
            guest.suspend()
            suspended = True
        if host and guest:
            time.sleep(1)
            if not latest_transmission_complete(Path(progress["scratch"])):
                # A complete frame can take multiple serial writes. Give the captured VM time to finish.
                return
        if host:
            host.terminate()
            host.wait(10)
        if guest:
            guest.kill()
            guest.wait(10)
            suspended = False
        store(state, retired_utc=runner.utc(), retired_partial_jobs=progress.get("active", {}),
              retirement_note="Only incomplete GNINA jobs resume from input; each verified result remains checked.")
    finally:
        if suspended:
            try:
                guest.resume()
            except psutil.NoSuchProcess:
                pass


def active_canonical():
    """Check the exact script or scope of each process before admitting a new owner."""
    hosts, guests = [], []
    for proc in psutil.process_iter(["name"]):
        try:
            name = (proc.info["name"] or "").lower()
            if name not in ("python.exe", "pythonw.exe", "qemu-system-x86_64.exe"):
                continue
            args = proc.cmdline()
            if "--foreground" in args and any(same_path(a, LAUNCH) for a in args):
                hosts.append(proc)
            elif name == "qemu-system-x86_64.exe" and "-initrd" in args:
                initrd = Path(args[args.index("-initrd") + 1]).resolve()
                if initrd.name == "queue.cpio" and initrd.parent.parent == RUNTIME.resolve():
                    guests.append(proc)
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            continue
    return hosts, guests


def isolated_guest_exists():
    for process in psutil.process_iter(["name"]):
        try:
            if (process.info["name"] or "").lower() == "qemu-system-x86_64.exe":
                args = process.cmdline()
                if "-initrd" in args and Path(args[args.index("-initrd") + 1]).resolve().is_relative_to(SIDE_RUNTIME):
                    return True
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass
    return False


def start_managed(state):
    if USER_STOP.exists():
        return
    if any(active_canonical()):
        raise RuntimeError("Existing canonical process prevents a second worker group")
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    log = RUNTIME / ("supervisor-managed-" + stamp + ".log")
    resources = read(HERE / "managed_resources.json", {"workers": WORKERS, "ram_mb": RAM})
    workers, ram = resources["workers"], resources["ram_mb"]
    if type(workers) is not int or workers not in range(5, 10) or type(ram) is not int or not 3584 <= ram <= 7168:
        raise ValueError("Managed workers must be 5–9 and guest RAM 3584–7168 MiB")
    with log.open("xb") as stream:
        proc = subprocess.Popen([sys.executable, "-B", "-u", str(LAUNCH), "--foreground", "--managed",
                                 "--workers", str(workers), "--ram-mb", str(ram), "--log-path", str(log)],
                                stdin=subprocess.DEVNULL, stdout=stream, stderr=subprocess.STDOUT,
                                cwd=MAIN, creationflags=subprocess.CREATE_NO_WINDOW)
    store(state, managed_pid=proc.pid, managed_log=str(log), last_launch=time.time(),
          managed_workers=workers, managed_ram_mb=ram)


def check_side_watchdog(state):
    side = read(HERE / "state.json", {})
    monitor = read(HERE / "watchdog.json", {})
    if side.get("stage") in ("exhausted", "drained") and not isolated_guest_exists():
        return
    if main_process(monitor.get("pid"), HERE / "watch.py", []):
        return
    if time.time() - state.get("last_side_watch_launch", 0) < 90:
        return
    # The watchdog's independent lock also deduplicates its standby during the pilot transition.
    subprocess.run(["powershell.exe", "-NoProfile", "-NonInteractive", "-ExecutionPolicy", "Bypass",
                    "-File", str(HERE / "launch.ps1"), "-Watch"], check=True, capture_output=True,
                   creationflags=subprocess.CREATE_NO_WINDOW)
    store(state, last_side_watch_launch=time.time())


def finalize():
    spec = importlib.util.spec_from_file_location("completed_replacement", MAIN / "replacement/launch.py")
    finalizer = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(finalizer)
    subprocess.run([sys.executable, "-B", str(MAIN / "summarize.py"), "--with-replacement"],
                   check=True, cwd=MAIN, creationflags=subprocess.CREATE_NO_WINDOW)
    poses = finalizer.verify_final()
    path = MAIN / "combined_progress.json"
    combined = read(path, {})
    combined.update(stage="complete_with_replacement", verified_new=512, combined_ligands=579,
                    audited_ligands=580, combined_poses=poses, finished_utc=runner.utc())
    runner.replace_json(path, combined)
    return poses


def advance(state, ids, plan, jobs, source_rows):
    progress, frontier = overview(state, ids)
    if USER_STOP.exists():
        DRAIN.touch(exist_ok=True)
        if state["phase"] in ("parallel", "draining", "managed"):
            if state["phase"] == "managed" and state.get("retiring_scratch") != progress["scratch"]:
                state.pop("retiring", None)
            host, guest = invocation(progress)
            if host or guest:
                retire(state, progress)
                return 2
        store(state, state["phase"] if state["phase"] == "managed" else "draining",
              reason="user requested stop", paused_by_user=True)
        return "stop"
    phase = state["phase"]
    if phase in ("parallel", "draining"):
        check_side_watchdog(state)
    if phase == "parallel":
        host, guest = invocation(progress)
        complete_tail = (read(HERE / "state.json", {}).get("stage") == "exhausted"
                         and read(STATUS)["isolated_tail_verified"] == len(ids) - FLOOR + 1)
        if not host and not guest and any(active_canonical()):
            return 5  # A canonical startup/retry is between its status writes.
        if not host or not guest or frontier >= FLOOR - 24 or complete_tail:
            if not guest and host:
                return 2  # Its own registered retry may start a new invocation.
            DRAIN.touch(exist_ok=True)
            reason = "tail exhausted" if complete_tail else "frontier guard" if host else "canonical host lost"
            store(state, "draining", reason=reason, drain_started_at=time.time())
        return 8 if frontier < FLOOR - 32 else 1
    if phase == "draining":
        host, guest = invocation(progress)
        elapsed = sum(max(0, time.time() - datetime.fromisoformat(v["started_utc"]).timestamp()) / 60
                      for v in progress.get("active", {}).values())
        idle_tail_cutover = state.get("reason") == "tail exhausted" and (
            elapsed <= 15 or time.time() - state["drain_started_at"] >= 30 * 60)
        if (host or guest) and (not host or idle_tail_cutover or retirement_window(frontier, elapsed)):
            retire(state, progress)
        if any(active_canonical()):
            return 1
        side = read(HERE / "state.json", {})
        if side.get("stage") not in ("drained", "exhausted", "failed"):
            return 5
        store(state, "merging")
        return 1
    if phase == "merging":
        side = read(HERE / "state.json", {})
        if side.get("stage") not in ("drained", "exhausted", "failed") or isolated_guest_exists():
            return 5
        with owned(RUNTIME / "runner.lock"), owned(SIDE_RUNTIME / "runner.lock"):
            if any(active_canonical()):
                raise RuntimeError("Canonical writer has not exited")
            merge(plan, jobs, source_rows)
            store(state, "managed", merged_utc=runner.utc())
        return 1
    if phase == "managed":
        hosts, guests = active_canonical()
        if len(verified_ids(MAIN)) == len(ids) and not hosts and not guests:
            with owned(RUNTIME / "runner.lock"):
                poses = finalize()
                store(state, "complete", poses=poses, finished_utc=runner.utc())
                overview(state, ids)
            return "stop"
        if not hosts and guests:
            # A lost managed host cannot commit its remaining guest work.
            _, guest = invocation(progress)
            if len(guests) == 1 and guest and guests[0].pid == guest.pid:
                guest.kill()
                guest.wait(10)
            return 5
        if not hosts and not guests and time.time() - state.get("last_launch", 0) > 45:
            if progress.get("scratch") and state.get("recovered_scratch") != progress["scratch"]:
                with owned(RUNTIME / "runner.lock"), owned(SIDE_RUNTIME / "runner.lock"):
                    merge(plan, jobs, source_rows)
                    store(state, recovered_scratch=progress["scratch"])
            start_managed(state)
        return 10
    return "stop"


def watch(standby=False):
    RUNTIME.mkdir(exist_ok=True)
    standby_ready = RUNTIME / f"handoff-standby-{os.getpid()}.ready"
    deadline = time.monotonic() + 120
    while True:
        try:
            lock = owned(RUNTIME / "acceleration-handoff.lock")
            lock.__enter__()
            break
        except OSError:
            if not standby or time.monotonic() >= deadline:
                standby_ready.unlink(missing_ok=True)
                return
            standby_ready.touch(exist_ok=True)
            time.sleep(.5)
    standby_ready.unlink(missing_ok=True)
    try:
        plan, jobs = runner.inputs(MAIN)
        rows = {r["molecule_id"]: r for r in primary.read_rows(MAIN / "candidates.csv")}
        if len(jobs) != 511 or runner.digest(MAIN / "candidates.csv") != FROZEN:
            raise ValueError("Canonical panel signature differs")
        state = read(STATE, {"phase": "parallel"})
        store(state, watcher_pid=os.getpid(), watcher_created=psutil.Process().create_time(), paused_by_user=False)
        while True:
            try:
                delay = advance(state, list(jobs), plan, jobs, rows)
                if delay == "stop":
                    return
            except Exception as exc:
                store(state, last_error=repr(exc), last_error_utc=runner.utc())
                traceback.print_exc()
                delay = 2
            time.sleep(delay)
    finally:
        lock.__exit__(None, None, None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--watch", action="store_true")
    parser.add_argument("--standby", action="store_true", help="Wait briefly for the current coordinator lock")
    args = parser.parse_args()
    if args.watch:
        watch(args.standby)
        return
    if USER_STOP.exists():
        print("USER_STOP present; remove it before resuming a requested run.")
        return
    state = read(STATE, {})
    if state.get("phase") == "complete":
        return
    if not args.standby and main_process(state.get("watcher_pid"), Path(__file__), ["--watch"], state.get("watcher_created")):
        print("Existing checkpoint coordinator is active.")
        return
    flags = ["--watch", "--standby"] if args.standby else ["--watch"]
    command = subprocess.list2cmdline([sys.executable, "-B", "-u", str(Path(__file__).resolve()), *flags])
    ps = """
$ErrorActionPreference='Stop'
$ProgressPreference='SilentlyContinue'
$startup=New-CimInstance -ClassName Win32_ProcessStartup -ClientOnly -Property @{ShowWindow=[uint16]0}
$p=Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{CommandLine=$env:GLYT_HANDOFF_CMD;CurrentDirectory=$env:GLYT_HANDOFF_DIR;ProcessStartupInformation=$startup}
if ($p.ReturnValue -ne 0) {throw $p.ReturnValue}
$p.ProcessId
"""
    encoded = base64.b64encode(ps.encode("utf-16le")).decode("ascii")
    pid = subprocess.check_output(["powershell.exe", "-NoProfile", "-NonInteractive", "-EncodedCommand", encoded],
                                 env={**os.environ, "GLYT_HANDOFF_CMD": command, "GLYT_HANDOFF_DIR": str(HERE)},
                                 creationflags=subprocess.CREATE_NO_WINDOW, text=True).strip()
    print(f"Checkpoint coordinator PID {pid}")


if __name__ == "__main__":
    main()
