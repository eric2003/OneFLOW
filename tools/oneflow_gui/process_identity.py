"""Stable process identity tokens for conservative background-task recovery."""

from __future__ import annotations

import ctypes
import ctypes.util
import os
import sys
from pathlib import Path


def _linux_process_details(stat_contents: str) -> tuple[str, str] | None:
    """Return procfs state and start ticks from one consistent stat read."""
    closing_paren = stat_contents.rfind(")")
    if closing_paren < 0:
        return None
    fields = stat_contents[closing_paren + 2 :].split()
    if len(fields) <= 19 or len(fields[0]) != 1 or not fields[19].isdigit():
        return None
    return fields[0], fields[19]


def _linux_process_state(stat_contents: str) -> str | None:
    """Return procfs field 3, handling command names that contain parentheses."""
    details = _linux_process_details(stat_contents)
    return None if details is None else details[0]


def _platform_key(platform_name: str | None) -> str:
    if platform_name is not None:
        return platform_name.lower()
    if sys.platform == "darwin":
        return "darwin"
    if os.name == "nt":
        return "windows"
    return "linux"


class _ProcBsdInfo(ctypes.Structure):
    """ABI layout of Darwin's public struct proc_bsdinfo."""

    _fields_ = [
        ("pbi_flags", ctypes.c_uint32),
        ("pbi_status", ctypes.c_uint32),
        ("pbi_xstatus", ctypes.c_uint32),
        ("pbi_pid", ctypes.c_uint32),
        ("pbi_ppid", ctypes.c_uint32),
        ("pbi_uid", ctypes.c_uint32),
        ("pbi_gid", ctypes.c_uint32),
        ("pbi_ruid", ctypes.c_uint32),
        ("pbi_rgid", ctypes.c_uint32),
        ("pbi_svuid", ctypes.c_uint32),
        ("pbi_svgid", ctypes.c_uint32),
        ("rfu_1", ctypes.c_uint32),
        ("pbi_comm", ctypes.c_char * 16),
        ("pbi_name", ctypes.c_char * 32),
        ("pbi_nfiles", ctypes.c_uint32),
        ("pbi_pgid", ctypes.c_uint32),
        ("pbi_pjobc", ctypes.c_uint32),
        ("e_tdev", ctypes.c_uint32),
        ("e_tpgid", ctypes.c_uint32),
        ("pbi_nice", ctypes.c_int32),
        ("pbi_start_tvsec", ctypes.c_uint64),
        ("pbi_start_tvusec", ctypes.c_uint64),
    ]


def _get_macos_process_identity(pid: int) -> str | None:
    """Read process start time using Apple's public libproc interface."""
    try:
        library_path = ctypes.util.find_library("proc") or "/usr/lib/libproc.dylib"
        libproc = ctypes.CDLL(library_path, use_errno=True)
        proc_pidinfo = libproc.proc_pidinfo
        proc_pidinfo.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
            ctypes.c_void_p, ctypes.c_int,
        ]
        proc_pidinfo.restype = ctypes.c_int
        info = _ProcBsdInfo()
        result = proc_pidinfo(pid, 3, 0, ctypes.byref(info), ctypes.sizeof(info))
        if result != ctypes.sizeof(info) or info.pbi_pid != pid:
            return None
        return f"darwin:{info.pbi_start_tvsec}:{info.pbi_start_tvusec}"
    except (AttributeError, OSError, TypeError, ValueError):
        return None


def identity_supported(platform_name: str | None = None) -> bool:
    """Whether this module can obtain a process-start identity on this platform."""
    platform = _platform_key(platform_name)
    if platform in {"nt", "windows"}:
        return True
    if platform in {"posix", "linux"}:
        return Path("/proc/sys/kernel/random/boot_id").is_file()
    if platform in {"darwin", "macos"}:
        # Do not advertise recovery support merely because this is Darwin:
        # libproc may be unavailable or blocked in the current runtime.
        return get_process_identity(os.getpid(), platform_name=platform) is not None
    return False


def get_process_identity(pid: int, *, platform_name: str | None = None) -> str | None:
    """Return a platform-scoped process-start token, or None when unavailable."""
    if pid <= 0:
        return None
    platform = _platform_key(platform_name)
    if platform in {"posix", "linux"}:
        try:
            boot_id = Path("/proc/sys/kernel/random/boot_id").read_text(
                encoding="ascii"
            ).strip()
            stat = Path(f"/proc/{pid}/stat").read_text(encoding="ascii")
            details = _linux_process_details(stat)
            if not boot_id or details is None:
                return None
            return f"linux:{boot_id}:{details[1]}"
        except (OSError, IndexError, ValueError):
            return None
    if platform in {"darwin", "macos"}:
        return _get_macos_process_identity(pid)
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
    """Return True/False for match/mismatch, None when identity is uncertain."""
    platform = _platform_key(platform_name)
    if platform in {"posix", "linux"}:
        stat_path = Path(f"/proc/{pid}/stat")
        if not stat_path.exists():
            return False
        try:
            stat_contents = stat_path.read_text(encoding="ascii")
            boot_id = Path("/proc/sys/kernel/random/boot_id").read_text(
                encoding="ascii"
            ).strip()
        except OSError:
            # The process may have exited between the existence check and read.
            # Keep the result uncertain rather than guessing about PID reuse.
            return None
        details = _linux_process_details(stat_contents)
        if not boot_id or details is None:
            return None
        state, start_time_ticks = details
        if state in {"Z", "X"}:
            # Zombies have exited and cannot execute; do not report them as
            # live orphan children merely because their procfs entry remains.
            return False
        return f"linux:{boot_id}:{start_time_ticks}" == expected
    if platform in {"darwin", "macos"}:
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            return False
        except PermissionError:
            return None
        except OSError:
            return None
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
                # A terminated process can remain queryable while another
                # handle keeps its kernel object alive. Its creation token
                # still matches, but it is no longer a live process.
                if exited.dwHighDateTime or exited.dwLowDateTime:
                    return False
                value = (created.dwHighDateTime << 32) | created.dwLowDateTime
                return f"windows:{value}" == expected
            finally:
                kernel32.CloseHandle(handle)
        except (AttributeError, OSError, TypeError, ValueError):
            return None
    return None
