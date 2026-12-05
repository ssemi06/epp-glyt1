"""Produce disjoint GNINA checkpoints for the tail of the frozen expansion queue."""
from contextlib import redirect_stderr, redirect_stdout
import csv
import ctypes
from ctypes import wintypes
import json
import msvcrt
import os
from pathlib import Path
import shutil
import sys
import time
from uuid import uuid4

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent
sys.path.insert(0, str(SOURCE.parent / "docking_8wfj_67"))
import run_gnina as runner

CACHE = Path(os.environ["LOCALAPPDATA"]) / "GlyT1Dock"
RUNTIME = CACHE / "sidecar_8wfj"
FLOOR = 321
WORKERS = 3
RAM_MB = 1792
SOURCE_SHA = "9625e9736ebb65e4b7fbb1ff5984288b53f457bb87c228583efe76460a64611e"
PILOT_TRANSITION = {"drain": True, "transition": "verified-pilot-to-steady-fifteen"}


def read(path, default=None):
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else default


def pid_alive(pid):
    if not pid:
        return False
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
    kernel.OpenProcess.restype = wintypes.HANDLE
    kernel.WaitForSingleObject.argtypes = [wintypes.HANDLE, wintypes.DWORD]
    kernel.CloseHandle.argtypes = [wintypes.HANDLE]
    h = kernel.OpenProcess(0x100000, False, pid)
    if h:
        try:
            return kernel.WaitForSingleObject(h, 0) == 258
        finally:
            kernel.CloseHandle(h)
    return ctypes.get_last_error() != 87


def drained():
    return ((HERE / "USER_STOP").exists() or (HERE / "DRAIN").exists()
            or bool(read(HERE / "control.json", {}).get("drain")))


def host_resources():
    class Memory(ctypes.Structure):
        _fields_ = [("size", wintypes.DWORD), ("load", wintypes.DWORD)] + [
            (field, ctypes.c_ulonglong) for field in
            ("total", "available", "page_total", "page_free", "v_total", "v_free", "v_extra")]
    class Power(ctypes.Structure):
        _fields_ = [(field, ctypes.c_ubyte) for field in ("ac", "flag", "percent", "spare")] + [
            ("life", wintypes.DWORD), ("full_life", wintypes.DWORD)]
    memory, power = Memory(), Power()
    memory.size = ctypes.sizeof(memory)
    k = ctypes.WinDLL("kernel32", use_last_error=True)
    if not k.GlobalMemoryStatusEx(ctypes.byref(memory)) or not k.GetSystemPowerStatus(ctypes.byref(power)):
        return {"ac_connected": None, "available_bytes": 0}
    return {"ac_connected": power.ac == 1, "available_bytes": memory.available,
            "available_gib": round(memory.available / 1024**3, 3), "battery_percent": power.percent}


def execution(tranche, rows, main):
    if "execution_order" in tranche:
        return
    ids = [row["molecule_id"] for row in rows]
    # Stable sorting retains the frozen panel order when two molecules have equal heavy-atom count.
    if len(ids) >= 12:
        from rdkit import Chem
        counts = {row["molecule_id"]: Chem.MolFromSmiles(row["smiles"]).GetNumHeavyAtoms() for row in rows}
        order = sorted(ids, key=counts.__getitem__, reverse=True)
        tranche["heavy_atom_counts"] = counts
    else:
        order = ids
    resources = host_resources()
    eligible = (len(ids) >= 12 and main.get("workers") == 5 and resources["ac_connected"]
                and resources["available_bytes"] >= 3 * 1024**3)
    trial = tranche["name"] == "tranche_0002" and eligible
    measured = read(HERE / "speed_decision.json", {}).get("selected_steady_side_workers", WORKERS)
    measured_four = tranche["name"] > "tranche_0002" and measured == 4 and eligible
    workers = 4 if trial or measured_four else min(WORKERS, len(ids))
    tranche.update(execution_order=order, workers=workers, ram_mb=2304 if workers == 4 else RAM_MB,
                   four_worker_trial=bool(trial), prelaunch_resources=resources,
                   worker_decision_source="bounded_trial" if trial else "measured_steady" if measured_four else "default")


def run_tranche(tranche, folder, workers):
    # Limit the dispatch override to this producer process; the shared runner still hashes the frozen CSV.
    original = runner.bundle_guest
    def bundle(cache, scratch, jobs, limit):
        ordered = {key: jobs[key] for key in tranche["execution_order"] if key in jobs}
        if set(ordered) != set(jobs):
            raise ValueError("Tranche execution order omits a pending frozen input.")
        return original(cache, scratch, ordered, limit)
    runner.bundle_guest = bundle
    try:
        runner.run(CACHE, folder, workers, tranche["ram_mb"], cohort=folder,
                   scratch_name=str(Path("sidecar_8wfj") / tranche["name"]))
    finally:
        runner.bundle_guest = original


def init_cohort(tranche, rows):
    folder = HERE / tranche["name"]
    folder.mkdir(exist_ok=True)
    (folder / "inputs").mkdir(exist_ok=True)
    csv_path = folder / "candidates.csv"
    if not csv_path.exists():
        pending = csv_path.with_suffix(".tmp")
        with pending.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
        pending.replace(csv_path)
    with csv_path.open(encoding="utf-8", newline="") as stream:
        if list(csv.DictReader(stream)) != rows:
            raise ValueError("Staged candidate rows differ from the frozen source.")
    for row in rows:
        key = row["molecule_id"]
        path = folder / "inputs" / (key + ".sdf")
        if not path.exists():
            temp = path.with_suffix(".tmp")
            shutil.copyfile(SOURCE / "inputs" / path.name, temp)
            temp.replace(path)
        if runner.digest(path) != row["sdf_sha256"]:
            raise ValueError(f"Input hash differs: {key}")
    selection = {"n_total": len(rows), "n_ready": len(rows), "n_new": len(rows),
                 "candidate_csv_sha256": runner.digest(csv_path), "source_candidate_csv_sha256": SOURCE_SHA,
                 "positions_1based": tranche["positions_1based"]}
    old = read(folder / "selection.json")
    if old is not None and old != selection:
        raise ValueError("Existing tranche selection differs from reserved inputs.")
    if old is None:
        runner.replace_json(folder / "selection.json", selection)
    return folder


def verified(folder, ids):
    plan, jobs = runner.inputs(folder)
    archive = read(folder / "gnina_runs.json")
    if (set(jobs) != set(ids) or {r["id"] for r in archive["jobs"]} != set(ids)
            or len(archive["jobs"]) != len(ids) or archive["binary_sha256"] != plan["binary_sha256"]
            or archive["candidate_csv_sha256"] != runner.digest(folder / "candidates.csv")
            or archive["archive_protocol_sha256"] != runner.archive.PROTOCOL_SHA256
            or archive["thread_env"] != plan["thread_env"]):
        raise ValueError("Final tranche manifest differs from reserved inputs or protocol.")
    for result in archive["jobs"]:
        check = runner.archive.evidence(jobs[result["id"]], folder)
        if result["exit_code"] or any(result[k] != value for k, value in check.items()):
            raise ValueError(f"Evidence differs for {result['id']}")
    return sum(r["sdf_records"] for r in archive["jobs"])


def produce():
    with (SOURCE / "candidates.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if runner.digest(SOURCE / "candidates.csv") != SOURCE_SHA or len(rows) != 511:
        raise ValueError("Canonical CSV differs from the frozen primary expansion.")
    position = {row["molecule_id"]: i for i, row in enumerate(rows, 1)}
    queue_path, state_path = HERE / "queue.json", HERE / "state.json"
    queue = read(queue_path, {"source_candidate_csv_sha256": SOURCE_SHA, "tail_floor_1based": FLOOR,
                              "tranches": []})
    if queue["source_candidate_csv_sha256"] != SOURCE_SHA or queue["tail_floor_1based"] != FLOOR:
        raise ValueError("Reservation source differs from frozen plan.")
    state = {"host_pid": os.getpid(), "started_utc": runner.utc(), "workers": WORKERS, "ram_mb": RAM_MB,
             "stage": "running", "current_tranche": None}
    def save_state(stage, current=None):
        state.update(stage=stage, current_tranche=current, updated_utc=runner.utc(),
                     verified=sum(len(t["ids"]) for t in queue["tranches"] if t["stage"] == "verified"))
        runner.replace_json(state_path, state)
    def save_queue():
        queue["updated_utc"] = runner.utc()
        runner.replace_json(queue_path, queue)
    power = ctypes.WinDLL("kernel32", use_last_error=True).SetThreadExecutionState
    power.argtypes, power.restype = [wintypes.DWORD], wintypes.DWORD
    power(0x80000001)
    try:
        while True:
            if drained():
                save_state("drained")
                return
            canonical = read(SOURCE / "gnina_runs.json", {"jobs": []})
            main = read(SOURCE / "progress.json", {})
            main_claim = {r["id"] for r in canonical["jobs"]} | set(main.get("active", {}))
            frontier = max((position.get(key, 0) for key in main_claim), default=0)
            if frontier >= FLOOR - 24:
                state["reason"] = "Primary worker frontier is within 24 rows of the reserved region."
                save_state("drained")
                return
            tranches = queue["tranches"]
            if (len(tranches) >= 2 and tranches[1]["stage"] == "verified"
                    and not (HERE / "speed_decision.json").exists()):
                from assess_speed import decide
                decide()
            reserved = {key for t in tranches for key in t["ids"]}
            if len(reserved) != sum(len(t["ids"]) for t in tranches):
                raise ValueError("A sidecar reservation is duplicated.")
            running = [t for t in tranches if t["stage"] in ("reserved", "running")]
            if len(running) > 1:
                raise ValueError("More than one open tranche.")
            if running:
                tranche = running[0]
                prev = read(HERE / tranche["name"] / "progress.json", {})
                if pid_alive(prev.get("guest_pid")):
                    raise RuntimeError("Previous tranche guest still lives; inspect it before resuming.")
            else:
                taken = reserved | main_claim
                free = [i for i in range(len(rows), FLOOR - 1, -1) if rows[i - 1]["molecule_id"] not in taken]
                tranche_size = 15 if tranches and frontier < FLOOR - 60 else WORKERS
                wanted = free[:tranche_size]
                if not wanted:
                    save_state("exhausted")
                    return
                tranche = {"name": f"tranche_{len(tranches) + 1:04d}", "positions_1based": wanted,
                           "ids": [rows[i - 1]["molecule_id"] for i in wanted], "stage": "reserved",
                           "reserved_utc": runner.utc()}
                tranches.append(tranche)
                save_queue()
            if set(tranche["ids"]) & main_claim:
                raise ValueError("Primary and sidecar claims overlap.")
            chosen_rows = [rows[i - 1] for i in tranche["positions_1based"]]
            folder = init_cohort(tranche, chosen_rows)
            if (tranche["ids"] != [r["molecule_id"] for r in (rows[i - 1] for i in tranche["positions_1based"])]
                    or min(tranche["positions_1based"]) < FLOOR):
                raise ValueError("Reservation does not match the frozen queue.")
            execution(tranche, chosen_rows, main)
            tranche.update(stage="running", started_utc=runner.utc())
            state.update(workers=tranche["workers"], ram_mb=tranche["ram_mb"],
                         four_worker_trial=tranche["four_worker_trial"])
            save_queue()
            save_state("running", tranche["name"])
            for attempt in (1, 2):
                if drained():
                    save_state("drained", tranche["name"])
                    return
                try:
                    active_workers = min(WORKERS, tranche["workers"]) if attempt == 2 else tranche["workers"]
                    run_tranche(tranche, folder, active_workers)
                    tranche.update(stage="verified", poses=verified(folder, tranche["ids"]), finished_utc=runner.utc())
                    break
                except RuntimeError as exc:
                    tranche["last_attempt_error"] = repr(exc)
                    if attempt == 2:
                        tranche.update(stage="failed", finished_utc=runner.utc())
                        save_queue()
                        raise
                    save_queue()
            save_queue()
    except BaseException as exc:
        state["error"] = repr(exc)
        save_state("failed", state.get("current_tranche"))
        raise
    finally:
        power(0x80000000)


def main():
    RUNTIME.mkdir(parents=True, exist_ok=True)
    wait_for_pilot = sys.argv[1:] == ["--after-pilot"]
    if sys.argv[1:] and not wait_for_pilot:
        raise SystemExit("Expected no arguments or --after-pilot.")
    with (RUNTIME / "runner.lock").open("a+b") as lock:
        while True:
            lock.seek(0)
            try:
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
                break
            except OSError:
                if not wait_for_pilot:
                    raise
                time.sleep(5)
        if wait_for_pilot:
            control = HERE / "control.json"
            state = read(HERE / "state.json", {})
            tranches = read(HERE / "queue.json", {"tranches": []})["tranches"]
            if (read(control) != PILOT_TRANSITION or state.get("stage") != "drained"
                    or len(tranches) != 1 or tranches[0]["stage"] != "verified"):
                return
            if (HERE / "DRAIN").exists() or (HERE / "USER_STOP").exists():
                return
            control.unlink()
        logfile = RUNTIME / f"supervisor-{uuid4().hex[:12]}.log"
        with logfile.open("w", encoding="utf-8", buffering=1) as stream:
            with redirect_stdout(stream), redirect_stderr(stream):
                produce()


if __name__ == "__main__":
    main()
