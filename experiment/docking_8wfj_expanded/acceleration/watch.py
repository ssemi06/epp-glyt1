"""Recover only interrupted sidecar jobs under the sidecar producer lock."""
from contextlib import contextmanager
import msvcrt
import os
from pathlib import Path
import subprocess
import sys
import time

import psutil
import produce as tail

HERE, RUNTIME, runner = tail.HERE, tail.RUNTIME, tail.runner


@contextmanager
def exclusive(path):
    with path.open("a+b") as stream:
        try:
            stream.seek(0)
            msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError:
            yield False
            return
        try:
            yield True
        finally:
            stream.seek(0)
            msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)


def orphan(session, tranche_name):
    pid = session.get("guest_pid")
    if not pid or not psutil.pid_exists(pid):
        return None
    p = psutil.Process(pid)
    cache = tail.CACHE
    expected_qemu = cache / "vm/qemu-portable/qemu-system-x86_64.exe"
    if Path(p.exe()).resolve() != expected_qemu.resolve():
        return None
    args = p.cmdline()
    if "-initrd" not in args:
        return None
    initrd = Path(args[args.index("-initrd") + 1]).resolve()
    scratch = Path(session["scratch"]).resolve()
    if (scratch.parent != (RUNTIME / tranche_name).resolve()
            or initrd != (scratch / "queue.cpio").resolve()):
        return None
    return p


def recover_tranche(tranche):
    folder = HERE / tranche["name"]
    progress_file = folder / "progress.json"
    session = tail.read(progress_file, {})
    if not session:
        return {"archived": [], "orphan_stopped": None}
    scratch = Path(session["scratch"]).resolve()
    if scratch.parent != (RUNTIME / tranche["name"]).resolve():
        raise ValueError("Tranche scratch is outside its own cache scope.")
    try:
        process = orphan(session, tranche["name"])
    except psutil.NoSuchProcess:
        process = None
    stopped_pid = None
    if process:
        # The caller holds the producer's byte-range lock and verifies this specific initrd and binary.
        try:
            process.terminate()
            process.wait(15)
            stopped_pid = process.pid
        except psutil.NoSuchProcess:
            pass
    plan, jobs = runner.inputs(folder)
    manifest = folder / "gnina_runs.json"
    saved = tail.read(manifest, {"binary_release": plan["release"], "binary_sha256": plan["binary_sha256"],
            "archive_protocol_sha256": runner.archive.PROTOCOL_SHA256, "thread_env": plan["thread_env"],
            "candidate_csv_sha256": runner.digest(folder / "candidates.csv"),
            "runtime": "Linux x86_64 QEMU TCG, two guest CPUs per ligand", "jobs": []})
    if (saved["binary_sha256"] != plan["binary_sha256"] or saved["thread_env"] != plan["thread_env"]
            or saved["archive_protocol_sha256"] != runner.archive.PROTOCOL_SHA256
            or saved["candidate_csv_sha256"] != runner.digest(folder / "candidates.csv")):
        raise ValueError("Existing checkpoint protocol, settings, or tranche has changed.")
    seen = set()
    for row in saved["jobs"]:
        key = row["id"]
        evidence = runner.archive.evidence(jobs[key], folder)
        if key in seen or row["exit_code"] or any(row[k] != v for k, v in evidence.items()):
            raise ValueError(f"Existing sidecar checkpoint differs: {key}")
        seen.add(key)
    archived, skipped = [], {}
    console = scratch / "console.log"
    if console.exists():
        key, lines = None, []
        with console.open(encoding="utf-8", errors="replace") as stream:
            for raw in stream:
                line = raw.rstrip("\r\n")
                if line.startswith("__RESULT__ "):
                    key = None
                    tokens = line.split()
                    if len(tokens) == 5 and tokens[1] in jobs and tokens[1] not in seen:
                        _, key, start, finish, code = tokens
                        lines = []
                elif key and line == "__END__ " + key:
                    try:
                        start_sec, end_sec, returncode = map(int, (start, finish, code))
                        if start_sec <= 0 or end_sec < start_sec:
                            raise ValueError("Invalid GNINA guest interval.")
                        row = runner.checkpoint(lines, jobs[key], folder, scratch, start_sec, end_sec, returncode)
                        saved["jobs"].append(row)
                        runner.replace_json(manifest, saved)
                        seen.add(key)
                        archived.append(key)
                    except (ValueError, OSError, RuntimeError) as exc:
                        skipped[key] = str(exc)
                    key = None
                elif key:
                    lines.append(line)
    session.update(superseded_guest_pid=session.get("guest_pid"), guest_pid=None, active={},
                   updated_utc=runner.utc(), verified=len(seen), recovered_from_interruption=True)
    runner.replace_json(progress_file, session)
    return {"archived": archived, "incomplete_or_invalid": skipped, "orphan_stopped": stopped_pid}


def settle_drain(reason):
    queue_file = HERE / "queue.json"
    queue = tail.read(queue_file, {"tranches": []})
    resolutions = []
    for tranche in queue["tranches"]:
        if tranche["stage"] not in ("reserved", "running"):
            continue
        folder = HERE / tranche["name"]
        result = recover_tranche(tranche)
        manifest = tail.read(folder / "gnina_runs.json", {"jobs": []})
        archived = {row["id"] for row in manifest["jobs"]}
        if archived == set(tranche["ids"]):
            tranche.update(stage="verified", poses=tail.verified(folder, tranche["ids"]))
        else:
            tranche.update(stage="failed", reason=reason, verified_ids=sorted(archived),
                           unfinished_ids=sorted(set(tranche["ids"]) - archived))
        tranche["finished_utc"] = runner.utc()
        resolutions.append({"name": tranche["name"], **result})
    if resolutions:
        queue["updated_utc"] = runner.utc()
        runner.replace_json(queue_file, queue)
    state_file = HERE / "state.json"
    state = tail.read(state_file, {})
    state.update(stage="drained", current_tranche=None, reason=reason, updated_utc=runner.utc(),
                 verified=sum(len(t["ids"]) if t["stage"] == "verified" else len(t.get("verified_ids", []))
                              for t in queue["tranches"]))
    runner.replace_json(state_file, state)
    return resolutions


def monitor():
    status_file = HERE / "watchdog.json"
    history = tail.read(status_file, {}).get("recoveries", [])
    status = {"pid": os.getpid(), "started_utc": runner.utc(), "recoveries": history}
    def publish(stage, **fields):
        status.update(stage=stage, checked_utc=runner.utc(), **fields)
        runner.replace_json(status_file, status)
    while True:
        stopped = (HERE / "USER_STOP").exists()
        if stopped:
            (HERE / "DRAIN").touch(exist_ok=True)
        control = tail.read(HERE / "control.json", {})
        shutdown = ((HERE / "DRAIN").exists()
                    or (control.get("drain") and control != tail.PILOT_TRANSITION))
        relaunch = False
        host = tail.read(HERE / "state.json", {})
        with exclusive(RUNTIME / "runner.lock") as free:
            if shutdown and free:
                reason = "user_stop" if stopped else "coordinator_drain"
                outcomes = settle_drain(reason)
                publish("user_stopped" if stopped else "drained", settlements=outcomes, producer_lock_held=False)
                return
            elif shutdown:
                publish("draining", producer_lock_held=True)
            elif not free:
                publish("monitoring", producer_lock_held=True)
            elif host.get("stage") == "exhausted":
                publish("exhausted", producer_lock_held=False)
                return
            elif host.get("stage") == "failed":
                publish("needs_review", producer_lock_held=False, reason=host.get("error"))
                return
            elif host.get("stage") == "drained" and control != tail.PILOT_TRANSITION:
                publish("drained", producer_lock_held=False)
                return
            else:
                queue = tail.read(HERE / "queue.json", {"tranches": []})["tranches"]
                open_items = [v for v in queue if v["stage"] in ("reserved", "running")]
                if len(open_items) > 1:
                    raise ValueError("Multiple active tranches in the sidecar ledger.")
                is_pilot_cutover = (control == tail.PILOT_TRANSITION and len(queue) == 1
                                    and queue[0]["stage"] == "verified")
                if not is_pilot_cutover:
                    name = open_items[0]["name"] if open_items else f"after_{len(queue)}"
                    prior = sum(v.get("tranche") == name for v in history)
                    if prior >= 3:
                        publish("needs_review", producer_lock_held=False, reason=f"Three recoveries for {name}.")
                        return
                    evidence = recover_tranche(open_items[0]) if open_items else {}
                    history.append({"tranche": name, "at_utc": runner.utc(), **evidence})
                if control == tail.PILOT_TRANSITION:
                    if tail.read(HERE / "control.json") != tail.PILOT_TRANSITION:
                        continue
                    (HERE / "control.json").unlink()
                publish("starting_steady_producer" if is_pilot_cutover else "recovering", producer_lock_held=False)
                relaunch = True
        if relaunch and not tail.drained():
            command = ["powershell.exe", "-NoProfile", "-NonInteractive", "-ExecutionPolicy", "Bypass",
                       "-File", str(HERE / "launch.ps1")]
            cp = subprocess.run(command, check=True, capture_output=True, text=True,
                                creationflags=subprocess.CREATE_NO_WINDOW)
            publish("launch_dispatched", wmi_bootstrap_pid=int(cp.stdout.strip()))
        time.sleep(15)


if __name__ == "__main__":
    RUNTIME.mkdir(parents=True, exist_ok=True)
    standby = sys.argv[1:] == ["--standby"]
    while True:
        with exclusive(RUNTIME / "watchdog.lock") as owns_watch:
            if owns_watch:
                try:
                    monitor()
                except Exception as err:
                    path = HERE / "watchdog.json"
                    state = tail.read(path, {})
                    state.update(stage="needs_review", checked_utc=runner.utc(), error=repr(err))
                    runner.replace_json(path, state)
                    raise
                break
            if not standby:
                break
        time.sleep(5)
