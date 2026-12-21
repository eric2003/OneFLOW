"""Cross-platform process-group creation and process-tree termination."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
import os
import signal
import subprocess
from collections.abc import Callable, Sequence
from typing import Any


CommandRunner = Callable[..., Any]


def validate_process_command(command: Sequence[str]) -> list[str]:
    """Return a validated argv vector shared by every process entry point."""
    if (
        isinstance(command, (str, bytes))
        or not isinstance(command, Sequence)
        or not command
        or any(not isinstance(argument, str) or not argument for argument in command)
    ):
        raise ValueError(
            "Command must be a non-empty sequence of non-empty strings."
        )
    return list(command)


def process_group_options(
    *,
    platform_name: str | None = None,
    detached: bool = False,
    no_console: bool = False,
) -> dict[str, object]:
    """Return platform-specific Popen options for an isolated process tree.

    detached is for GUI-owned host processes; no_console is for child commands.
    POSIX process isolation uses a new session for either mode.
    """
    platform_value = (platform_name or os.name).lower()
    if platform_value in {"nt", "windows"}:
        flags = getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0x00000200)
        if detached:
            flags |= getattr(subprocess, "DETACHED_PROCESS", 0x00000008)
        if no_console:
            flags |= getattr(subprocess, "CREATE_NO_WINDOW", 0x08000000)
        return {"creationflags": flags}
    return {"start_new_session": True}


def _process_job(process: subprocess.Popen[object]) -> tuple[Any, Any] | None:
    """Read only a job explicitly attached by this module.

    Popen and test doubles may synthesize arbitrary attributes from getattr;
    inspecting the instance dictionary avoids treating a Mock child as a
    real (kernel32, HANDLE) pair.
    """
    job = vars(process).get("_oneflow_job")
    if (
        isinstance(job, tuple)
        and len(job) == 2
        and hasattr(job[0], "CloseHandle")
    ):
        return job
    return None


@dataclass(frozen=True, slots=True)
class ProcessOwnershipResult:
    """Diagnostic result for establishing descendant-process ownership."""

    ownership: str
    attempted: bool
    succeeded: bool | None
    stage: str
    error_code: int | None = None
    diagnostic: str = ""
    handle_close_succeeded: bool | None = None
    handle_close_error_code: int | None = None

    def to_dict(self) -> dict[str, object]:
        return {
            "ownership": self.ownership,
            "attempted": self.attempted,
            "succeeded": self.succeeded,
            "stage": self.stage,
            "error_code": self.error_code,
            "diagnostic": self.diagnostic,
            "handle_close_succeeded": self.handle_close_succeeded,
            "handle_close_error_code": self.handle_close_error_code,
        }


def attach_process_job_detailed(process: subprocess.Popen[object], *, platform_name: str | None = None) -> ProcessOwnershipResult:
    """Attach a kill-on-close Job Object and preserve every failure stage."""
    platform_value = (platform_name or os.name).lower()
    if platform_value not in {"nt", "windows"}:
        return ProcessOwnershipResult("not_applicable", False, None, "unsupported_platform", diagnostic=f"Windows Job Objects are not used on {platform_value}.")

    from ctypes import wintypes

    class BasicLimitInformation(ctypes.Structure):
        _fields_ = [("PerProcessUserTimeLimit", ctypes.c_longlong), ("PerJobUserTimeLimit", ctypes.c_longlong), ("LimitFlags", wintypes.DWORD), ("MinimumWorkingSetSize", ctypes.c_size_t), ("MaximumWorkingSetSize", ctypes.c_size_t), ("ActiveProcessLimit", wintypes.DWORD), ("Affinity", ctypes.c_size_t), ("PriorityClass", wintypes.DWORD), ("SchedulingClass", wintypes.DWORD)]

    class IoCounters(ctypes.Structure):
        _fields_ = [("ReadOperationCount", ctypes.c_ulonglong), ("WriteOperationCount", ctypes.c_ulonglong), ("OtherOperationCount", ctypes.c_ulonglong), ("ReadTransferCount", ctypes.c_ulonglong), ("WriteTransferCount", ctypes.c_ulonglong), ("OtherTransferCount", ctypes.c_ulonglong)]

    class ExtendedLimitInformation(ctypes.Structure):
        _fields_ = [("BasicLimitInformation", BasicLimitInformation), ("IoInfo", IoCounters), ("ProcessMemoryLimit", ctypes.c_size_t), ("JobMemoryLimit", ctypes.c_size_t), ("PeakProcessMemoryUsed", ctypes.c_size_t), ("PeakJobMemoryUsed", ctypes.c_size_t)]

    kernel32 = None
    job_handle = None
    stage = "load_kernel32"
    error_code = None
    diagnostic = ""
    try:
        kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel32.CreateJobObjectW.argtypes = [wintypes.LPVOID, wintypes.LPCWSTR]
        kernel32.CreateJobObjectW.restype = wintypes.HANDLE
        kernel32.SetInformationJobObject.argtypes = [wintypes.HANDLE, ctypes.c_int, wintypes.LPVOID, wintypes.DWORD]
        kernel32.SetInformationJobObject.restype = wintypes.BOOL
        kernel32.AssignProcessToJobObject.argtypes = [wintypes.HANDLE, wintypes.HANDLE]
        kernel32.AssignProcessToJobObject.restype = wintypes.BOOL
        kernel32.TerminateJobObject.argtypes = [wintypes.HANDLE, wintypes.UINT]
        kernel32.TerminateJobObject.restype = wintypes.BOOL
        kernel32.CloseHandle.argtypes = [wintypes.HANDLE]
        kernel32.CloseHandle.restype = wintypes.BOOL
        stage = "create_job_object"
        job_handle = kernel32.CreateJobObjectW(None, None)
        if not job_handle:
            error_code = ctypes.get_last_error()
            diagnostic = "CreateJobObjectW returned a null handle."
        else:
            stage = "configure_job_object"
            information = ExtendedLimitInformation()
            information.BasicLimitInformation.LimitFlags = 0x00002000
            configured = kernel32.SetInformationJobObject(job_handle, 9, ctypes.byref(information), ctypes.sizeof(information))
            if not configured:
                error_code = ctypes.get_last_error()
                diagnostic = "SetInformationJobObject failed."
            else:
                stage = "assign_process"
                assigned = kernel32.AssignProcessToJobObject(job_handle, wintypes.HANDLE(int(process._handle)))
                if not assigned:
                    error_code = ctypes.get_last_error()
                    diagnostic = "AssignProcessToJobObject failed."
                else:
                    process._oneflow_job = (kernel32, job_handle)
                    job_handle = None
                    return ProcessOwnershipResult("windows_job_object", True, True, "attached", diagnostic="Process assigned to kill-on-close Job Object.")
    except (AttributeError, OSError, TypeError, ValueError) as error:
        try:
            error_code = ctypes.get_last_error()
        except (AttributeError, OSError):
            error_code = None
        diagnostic = f"{type(error).__name__}: {error}"

    close_succeeded = None
    close_error_code = None
    if job_handle and kernel32 is not None:
        try:
            close_succeeded = bool(kernel32.CloseHandle(job_handle))
            if not close_succeeded:
                close_error_code = ctypes.get_last_error()
        except (AttributeError, OSError, TypeError, ValueError) as error:
            close_succeeded = False
            try:
                close_error_code = ctypes.get_last_error()
            except (AttributeError, OSError):
                close_error_code = None
            diagnostic += f" Handle close raised {type(error).__name__}: {error}"
    if close_succeeded is False:
        diagnostic += " Temporary Job Object handle could not be closed."
    return ProcessOwnershipResult("direct_child_only", True, False, stage, error_code, diagnostic, close_succeeded, close_error_code)


def attach_process_job(process: subprocess.Popen[object], *, platform_name: str | None = None) -> bool:
    """Compatibility wrapper returning whether Windows Job ownership attached."""
    result = attach_process_job_detailed(process, platform_name=platform_name)
    process._oneflow_ownership_result = result
    return result.succeeded is True


def close_process_job(process: subprocess.Popen[object]) -> bool:
    """Close an attached Job Object, terminating any remaining descendants."""
    job = _process_job(process)
    if job is None:
        return False
    kernel32, job_handle = job
    try:
        closed = bool(kernel32.CloseHandle(job_handle))
    except (OSError, TypeError, ValueError):
        closed = False
    if closed:
        delattr(process, "_oneflow_job")
    # Keep ownership when CloseHandle fails so the caller can retry cleanup.
    return closed



def terminate_process_group(process_group_id: int) -> bool:
    """Terminate remaining members of an owned POSIX process group.

    The group leader may already have exited while descendants still hold
    inherited pipes or other workflow resources. This operation is therefore
    intentionally independent of the leader process object's poll state.
    """
    if os.name != "posix":
        return False
    try:
        os.killpg(process_group_id, signal.SIGKILL)
    except ProcessLookupError:
        # The group is already gone; cleanup has reached its desired state.
        return True
    except OSError:
        raise
    return True



def terminate_process_tree(
    process: subprocess.Popen[object],
    *,
    platform_name: str | None = None,
    command_runner: CommandRunner | None = None,
) -> bool:
    """Stop the direct child and only descendants covered by owned resources.

    Windows descendants are managed only through an explicitly attached Job
    Object. Without that ownership, this function stops only the Popen child;
    it never infers ownership from a later PID/parent-PID snapshot. POSIX uses
    the isolated process group created for this child.
    """
    if process.poll() is not None:
        return False

    platform_value = (platform_name or os.name).lower()
    if platform_value in {"nt", "windows"}:
        job = _process_job(process)
        if job is not None:
            if not job[0].TerminateJobObject(job[1], 1):
                raise OSError("TerminateJobObject failed for the owned process job.")
            return True
        process.terminate()
        return True

    terminated = terminate_process_group(process.pid)
    if not terminated and process.poll() is None:
        process.kill()
    return True

@dataclass(frozen=True, slots=True)
class ProcessTerminationResult:
    """Outcome of tree termination and direct-child reaping."""

    attempted: bool
    tree_termination_succeeded: bool | None
    diagnostics: tuple[str, ...] = ()

    def __bool__(self) -> bool:
        """Preserve the historical truth value: whether reaping was attempted."""
        return self.attempted


def terminate_and_reap(
    process: subprocess.Popen[object],
    *,
    timeout: float = 3.0,
    platform_name: str | None = None,
    command_runner: CommandRunner | None = None,
) -> ProcessTerminationResult:
    """Terminate a running process tree and wait for the direct child.

    Tree-termination failures remain observable even when direct-child fallback
    succeeds. The caller can use this outcome to perform at most one additional
    owned-resource cleanup attempt without discarding the original evidence.
    """
    if process.poll() is not None:
        return ProcessTerminationResult(False, None)

    diagnostics: list[str] = []
    tree_termination_succeeded: bool | None = None
    try:
        tree_termination_succeeded = terminate_process_tree(
            process, platform_name=platform_name, command_runner=command_runner
        )
    except OSError as error:
        diagnostics.append(f"Process-tree termination failed: {error}")
        if process.poll() is None:
            process.kill()
    try:
        process.wait(timeout=timeout)
    except subprocess.TimeoutExpired:
        try:
            retried = terminate_process_tree(
                process, platform_name=platform_name, command_runner=command_runner
            )
            if retried:
                tree_termination_succeeded = True
                if diagnostics:
                    diagnostics.append("Process-tree termination retry succeeded.")
            elif diagnostics:
                diagnostics.append("Process-tree termination retry was not confirmed.")
        except OSError as error:
            diagnostics.append(f"Process-tree termination retry failed: {error}")
        if process.poll() is None:
            process.kill()
        process.wait()
    return ProcessTerminationResult(True, tree_termination_succeeded, tuple(diagnostics))
