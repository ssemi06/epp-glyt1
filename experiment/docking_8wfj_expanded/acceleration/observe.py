"""Sample the three-worker pilot and the bounded four-worker trial without changing any process."""
import csv
import ctypes
from ctypes import wintypes
from datetime import datetime, timezone
import msvcrt
import os
from pathlib import Path
import time

import psutil
import produce as tail

HERE = Path(__file__).resolve().parent


class Value(ctypes.Structure):
    _fields_ = [("status", wintypes.DWORD), ("rate", ctypes.c_double)]


class Paging:
    def __init__(self):
        self.dll = ctypes.WinDLL("pdh")
        self.query = wintypes.HANDLE()
        self.counters = {}
        opened = self.dll.PdhOpenQueryW(None, 0, ctypes.byref(self.query))
        if opened:
            return
        for name, path in (("pages_in_sec", r"\Memory\Pages Input/sec"),
                           ("pages_out_sec", r"\Memory\Pages Output/sec"),
                           ("paging_file_percent", r"\Paging File(_Total)\% Usage")):
            counter = wintypes.HANDLE()
            if not self.dll.PdhAddEnglishCounterW(self.query, path, 0, ctypes.byref(counter)):
                self.counters[name] = counter
        self.dll.PdhCollectQueryData(self.query)

    def sample(self):
        row = {}
        if self.query:
            self.dll.PdhCollectQueryData(self.query)
            for name, counter in self.counters.items():
                val = Value()
                rc = self.dll.PdhGetFormattedCounterValue(counter, 0x200, None, ctypes.byref(val))
                if not rc and val.status in (0, 1):
                    row[name] = round(val.rate, 3)
        return row


def processes(progress):
    pid = progress.get("guest_pid")
    if not pid:
        return "", ""
    try:
        p = psutil.Process(pid)
        t = p.cpu_times()
        return round(t.user + t.system, 3), round(p.memory_info().rss / 1024**2, 1)
    except (psutil.NoSuchProcess, psutil.AccessDenied):
        return "", ""


def monitor():
    path = HERE / "resource_samples.csv"
    state_file = HERE / "observer.json"
    counters = Paging()
    fields = ("utc", "tranche", "main_workers", "side_workers", "main_active", "side_active",
              "main_verified", "side_verified", "host_cpu_percent", "available_gib", "battery_ac",
              "main_cpu_seconds", "side_cpu_seconds", "main_rss_mib", "side_rss_mib", "pages_in_sec",
              "pages_out_sec", "paging_file_percent")
    state = {"pid": os.getpid(), "started_utc": tail.runner.utc(), "poll_seconds": 20,
             "pdh_counters": list(counters.counters), "stage": "sampling"}
    tail.runner.replace_json(state_file, state)
    psutil.cpu_percent()
    with path.open("a", encoding="utf-8", newline="", buffering=1) as output:
        writer = csv.DictWriter(output, fieldnames=fields)
        if path.stat().st_size == 0:
            writer.writeheader()
        while True:
            producer = tail.read(HERE / "state.json", {})
            queue = tail.read(HERE / "queue.json", {"tranches": []})["tranches"]
            current = producer.get("current_tranche")
            trial = next((t for t in queue if t["name"] == "tranche_0002"), {})
            if trial.get("stage") in ("verified", "failed") or current not in (None, "tranche_0001", "tranche_0002"):
                state.update(stage="sampling_complete", finished_utc=tail.runner.utc(),
                             four_worker_trial=trial.get("four_worker_trial"))
                tail.runner.replace_json(state_file, state)
                return
            if (HERE / "DRAIN").exists() or (HERE / "USER_STOP").exists() or producer.get("stage") in ("exhausted", "failed"):
                state.update(stage="stopped",finished_utc=tail.runner.utc())
                tail.runner.replace_json(state_file, state)
                return
            main = tail.read(HERE.parent / "progress.json", {})
            side = tail.read(HERE / current / "progress.json", {}) if current else {}
            cpu_m, rss_m = processes(main)
            cpu_s, rss_s = processes(side)
            power = psutil.sensors_battery()
            writer.writerow({"utc": datetime.now(timezone.utc).isoformat(), "tranche": current,
                "main_workers": main.get("workers"), "side_workers": side.get("workers"),
                "main_active": len(main.get("active", {})), "side_active": len(side.get("active", {})),
                "main_verified": main.get("verified"), "side_verified": side.get("verified"),
                "host_cpu_percent": psutil.cpu_percent(), "available_gib": round(psutil.virtual_memory().available / 1024**3, 3),
                "battery_ac": power.power_plugged if power else None, "main_cpu_seconds": cpu_m, "side_cpu_seconds": cpu_s,
                "main_rss_mib": rss_m, "side_rss_mib": rss_s, **counters.sample()})
            time.sleep(20)


if __name__ == "__main__":
    with (tail.RUNTIME / "observer.lock").open("a+b") as lock:
        lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        monitor()
