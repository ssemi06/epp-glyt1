"""Prefer performance cores on AC for a verified docking VM; keep normal Windows priority."""

import ctypes
from ctypes import wintypes
from pathlib import Path

import psutil


class PowerThrottlingState(ctypes.Structure):
    _fields_ = [("version", wintypes.ULONG), ("control", wintypes.ULONG), ("state", wintypes.ULONG)]


kernel = ctypes.WinDLL("kernel32", use_last_error=True)
kernel.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
kernel.OpenProcess.restype = wintypes.HANDLE
kernel.CloseHandle.argtypes = [wintypes.HANDLE]
kernel.WaitForSingleObject.argtypes = [wintypes.HANDLE, wintypes.DWORD]
kernel.GetProcessInformation.argtypes = [wintypes.HANDLE, ctypes.c_int, ctypes.c_void_p, wintypes.DWORD]
kernel.SetProcessInformation.argtypes = kernel.GetProcessInformation.argtypes
PROCESS_POWER_THROTTLING = 4
EXECUTION_SPEED = 1


def apply_hint(pid, expected_queue_cpio, expected_exe):
    """Only touch the live project QEMU with this exact initrd, executable and PID."""
    battery = psutil.sensors_battery()
    if not pid or battery is None or battery.power_plugged is None:
        return None
    handle = kernel.OpenProcess(0x1000 | 0x0200 | 0x100000, False, pid)
    if not handle:
        return None
    try:
        if kernel.WaitForSingleObject(handle, 0) != 258:
            return None
        proc = psutil.Process(pid)
        if Path(proc.exe()).resolve() != Path(expected_exe).resolve():
            return None
        args = proc.cmdline()
        if "-initrd" not in args or args.index("-initrd") + 1 >= len(args):
            return None
        if Path(args[args.index("-initrd") + 1]).resolve() != Path(expected_queue_cpio).resolve():
            return None
        current = PowerThrottlingState(1, 0, 0)
        size = ctypes.sizeof(current)
        if not kernel.GetProcessInformation(handle, PROCESS_POWER_THROTTLING, ctypes.byref(current), size):
            return None
        control = current.control | EXECUTION_SPEED if battery.power_plugged else current.control & ~EXECUTION_SPEED
        updated = PowerThrottlingState(current.version, control, current.state & ~EXECUTION_SPEED)
        if (current.control, current.state) == (updated.control, updated.state):
            return "unchanged"
        if not kernel.SetProcessInformation(handle, PROCESS_POWER_THROTTLING, ctypes.byref(updated), size):
            return None
        return "high" if battery.power_plugged else "automatic"
    except (psutil.NoSuchProcess, psutil.AccessDenied, OSError):
        return None
    finally:
        kernel.CloseHandle(handle)
