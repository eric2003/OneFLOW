"""Stable process identity tokens for conservative background-task recovery."""

from __future__ import annotations

import ctypes
import os
from pathlib import Path


def identity_supported(platform_name: str | None = None) -> bool:
    """Whether this module can obtain a process-start identity on this platform."""
    platform = (platform_name or os.name).lower()
    if platform in {"nt", "windows"}:
        return True
    if platform in {"posix", "linux"}:
        return Path("/proc/sys/kernel/random/boot_id").is_file()
    return False


def get_process_identity(pid: int, *, platform_name: str | None = None) -> str | None:
    """Return a boot-scoped process-start token, or None when it cannot be read."""
    if pid <= 0:
        return None
    platform = (platform_name or os.name).lower()
    if platform in {"posix", "linux"}:
        try:
            boot_id = Path("/proc/sys/kernel/random/boot_id").read_text(
                encoding="ascii"
            ).strip()
            stat = Path(f"/proc/{pid}/stat").read_text(encoding="ascii")
            fields = stat[stat.rfind(")") + 2 :].split()
            start_time_ticks = fields[19]  # proc stat field 22
            if not boot_id or not start_time_ticks.isdigit():
                return None
            return f"linux:{boot_id}:{start_time_ticks}"
        except (OSError, IndexError, ValueError):
            return None

    if platform in {"nt", "windows"}:
        try:
            from ctypes import wintypes

            kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
            kernel32.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
            kernel32.OpenProcess.restype = wintypes.HANDLE
            kernel32.GetProcessTimes.argtypes = [
                wintypes.HANDLE,
                ctypes.POINTER(wintypes.FILETIME),
                ctypes.POINTER(wintypes.FILETIME),
                ctypes.POINTER(wintypes.FILETIME),
                ctypes.POINTER(wintypes.FILETIME),
            ]
            kernel32.GetProcessTimes.restype = wintypes.BOOL
            kernel32.CloseHandle.argtypes = [wintypes.HANDLE]
            kernel32.CloseHandle.restype = wintypes.BOOL
            handle = kernel32.OpenProcess(0x1000, False, pid)
            if not handle:
                return None
            try:
                created = wintypes.FILETIME()
                exited = wintypes.FILETIME()
                kernel = wintypes.FILETIME()
                user = wintypes.FILETIME()
                if not kernel32.GetProcessTimes(
                    handle, ctypes.byref(created), ctypes.byref(exited),
                    ctypes.byref(kernel), ctypes.byref(user)
                ):
                    return None
                value = (created.dwHighDateTime << 32) | created.dwLowDateTime
                return f"windows:{value}"
            finally:
                kernel32.CloseHandle(handle)
        except (AttributeError, OSError, TypeError, ValueError):
            return None
    return None


def process_identity_matches(
    pid: int, expected: str, *, platform_name: str | None = None
) -> bool | None:
    """Compare a persisted identity with a live process.

    False means the original process is demonstrably absent or has a different
    start token. None means the OS could not establish that fact safely.
    """
    platform = (platform_name or os.name).lower()
    if platform in {"posix", "linux"}:
        process_directory = Path(f"/proc/{pid}")
        if not process_directory.exists():
            return False
        actual = get_process_identity(pid, platform_name=platform)
        return None if actual is None else actual == expected

    if platform in {"nt", "windows"}:
        try:
            from ctypes import wintypes

            kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
            kernel32.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
            kernel32.OpenProcess.restype = wintypes.HANDLE
            kernel32.GetProcessTimes.argtypes = [
                wintypes.HANDLE,
                ctypes.POINTER(wintypes.FILETIME),
                ctypes.POINTER(wintypes.FILETIME),
                ctypes.POINTER(wintypes.FILETIME),
                ctypes.POINTER(wintypes.FILETIME),
            ]
            kernel32.GetProcessTimes.restype = wintypes.BOOL
            kernel32.CloseHandle.argtypes = [wintypes.HANDLE]
            kernel32.CloseHandle.restype = wintypes.BOOL
            handle = kernel32.OpenProcess(0x1000, False, pid)
            if not handle:
                return False if ctypes.get_last_error() == 87 else None
            try:
                created = wintypes.FILETIME()
                exited = wintypes.FILETIME()
                kernel = wintypes.FILETIME()
                user = wintypes.FILETIME()
                if not kernel32.GetProcessTimes(
                    handle, ctypes.byref(created), ctypes.byref(exited),
                    ctypes.byref(kernel), ctypes.byref(user)
                ):
                    return None
                value = (created.dwHighDateTime << 32) | created.dwLowDateTime
                return f"windows:{value}" == expected
            finally:
                kernel32.CloseHandle(handle)
        except (AttributeError, OSError, TypeError, ValueError):
            return None
    return None
