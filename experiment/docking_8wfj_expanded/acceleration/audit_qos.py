"""Read back the process-level execution-speed policy during the bounded GNINA trial."""
import ctypes
import msvcrt
import os
from pathlib import Path
import time

import psutil
from power_hint import EXECUTION_SPEED, PROCESS_POWER_THROTTLING, PowerThrottlingState, kernel
import produce as tail

HERE = Path(__file__).resolve().parent
TRIAL = HERE / "tranche_0002"
EXE = (tail.CACHE / "vm/qemu-portable/qemu-system-x86_64.exe").resolve()


def speed_state(progress):
    pid = progress.get("guest_pid")
    if not pid:
        return None
    handle = kernel.OpenProcess(0x1000 | 0x100000, False, pid)
    if not handle:
        return None
    try:
        p = psutil.Process(pid)
        if kernel.WaitForSingleObject(handle, 0) != 258 or Path(p.exe()).resolve() != EXE:
            return None
        args = p.cmdline()
        scratch = (Path(progress["scratch"]) / "queue.cpio").resolve()
        if "-initrd" not in args or Path(args[args.index("-initrd") + 1]).resolve() != scratch:
            return None
        state = PowerThrottlingState(1, 0, 0)
        if not kernel.GetProcessInformation(handle, PROCESS_POWER_THROTTLING, ctypes.byref(state), ctypes.sizeof(state)):
            return None
        return {"control": state.control, "state": state.state, "high": bool(state.control & EXECUTION_SPEED)
                and not bool(state.state & EXECUTION_SPEED), "scratch": str(scratch)}
    except (psutil.NoSuchProcess, psutil.AccessDenied, OSError, IndexError):
        return None
    finally:
        kernel.CloseHandle(handle)


def monitor():
    path = HERE / "trial_high_qos.json"
    saved = tail.read(path, {"observer_pid": os.getpid(), "source": "Windows GetProcessInformation ProcessPowerThrottling readback, verified per-QEMU executable and initrd; AC via GetSystemPowerStatus.",
                            "verified_utc": None, "full_pool_observations": 0, "unhealthy_full_pool_observations": 0})
    while True:
        queue = tail.read(HERE / "queue.json", {"tranches": []})
        trial = next((t for t in queue["tranches"] if t["name"] == TRIAL.name), {})
        if (HERE / "DRAIN").exists() or (HERE / "USER_STOP").exists() or trial.get("stage") in ("failed", "verified"):
            return
        side = tail.read(TRIAL / "progress.json", {})
        main = tail.read(HERE.parent / "progress.json", {})
        if trial and not trial.get("four_worker_trial", True):
            return
        if side.get("workers") == 4 and main.get("workers") == 5:
            a, b = speed_state(main), speed_state(side)
            power = psutil.sensors_battery()
            high = a and b and a["high"] and b["high"] and power and power.power_plugged
            if high and not saved["verified_utc"]:
                saved.update(verified_utc=tail.runner.utc(), main_pid=main["guest_pid"], side_pid=side["guest_pid"],
                             main_readback=a, side_readback=b)
            if saved["verified_utc"] and len(side.get("active", {})) == 4 and len(main.get("active", {})) == 5:
                saved["full_pool_observations"] += 1
                if not high or (main["guest_pid"], side["guest_pid"]) != (saved["main_pid"], saved["side_pid"]):
                    saved["unhealthy_full_pool_observations"] += 1
            if saved["verified_utc"]:
                saved["last_readback_utc"] = tail.runner.utc()
                tail.runner.replace_json(path, saved)
        time.sleep(5 if not saved["verified_utc"] else 20)


if __name__ == "__main__":
    with (tail.RUNTIME / "trial_qos_audit.lock").open("a+b") as lock:
        lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        monitor()
