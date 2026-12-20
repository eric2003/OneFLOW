"""Shared lifecycle for streaming and supervising an isolated subprocess."""

from __future__ import annotations

import queue
import subprocess
import threading
from dataclasses import dataclass
from typing import Callable

from .runtime_platform import current_platform_key
from .process_control import (
    attach_process_job,
    ProcessOwnershipResult,
    close_process_job,
    terminate_and_reap,
    ProcessTerminationResult,
    terminate_process_group,
)

@dataclass(frozen=True, slots=True)
class ProcessCleanupOperation:
    """One observable resource-cleanup operation."""

    name: str
    attempted: bool
    succeeded: bool | None
    detail: str = ""

@dataclass(frozen=True, slots=True)
class ProcessCleanupResult:
    """Cleanup outcome and the ownership boundary established for a process."""

    ownership: str
    operations: tuple[ProcessCleanupOperation, ...]

    @property
    def success(self) -> bool:
        """Whether every attempted cleanup operation succeeded."""
        return all(item.succeeded is not False for item in self.operations)

    @property
    def complete(self) -> bool:
        """Whether cleanup succeeded and descendant ownership was established."""
        return self.success and self.ownership != "direct_child_only"
    @property
    def failures(self) -> tuple[ProcessCleanupOperation, ...]:
        return tuple(item for item in self.operations if item.succeeded is False)

    @property
    def message(self) -> str:
        if self.failures:
            return "; ".join(
                "{}: {}".format(item.name, item.detail or "cleanup failed")
                for item in self.failures
            )
        details = tuple(item.detail for item in self.operations if item.detail)
        if self.ownership == "direct_child_only":
            boundary = (
                "Descendant ownership was not established; only the direct "
                "child lifecycle was supervised."
            )
            return "; ".join((boundary, *details)) if details else boundary
        if details:
            return "; ".join(details)
        return "Process resources cleaned successfully."

    def to_dict(self) -> dict[str, object]:
        """Return a JSON-safe snapshot for workflow and run-history evidence."""
        return {
            "ownership": self.ownership,
            "success": self.success,
            "complete": self.complete,
            "operations": [
                {
                    "name": item.name,
                    "attempted": item.attempted,
                    "succeeded": item.succeeded,
                    "detail": item.detail,
                }
                for item in self.operations
            ],
        }

@dataclass(frozen=True, slots=True)
class ProcessExecution:
    """Transport-neutral result of one supervised process."""

    return_code: int
    cancelled: bool
    cleanup: ProcessCleanupResult
    output_errors: tuple[str, ...] = ()

    @property
    def status(self) -> str:
        """Return the process execution state, independent of resource cleanup."""
        if self.output_errors:
            return "failed"
        if self.cancelled:
            return "cancelled"
        return "succeeded" if self.return_code == 0 else "failed"

def cleanup_process_resources(
    process: subprocess.Popen[object],
    *,
    job_attached: bool,
    termination_result: ProcessTerminationResult | None = None,
    ownership_result: ProcessOwnershipResult | None = None,
) -> ProcessCleanupResult:
    """Release owned process resources and retain prior termination evidence.

    Shared by streaming execution and detached task hosts so every process
    entry point applies the same platform ownership and cleanup contract.
    """
    prior_diagnostics = list(termination_result.diagnostics) if termination_result else []
    ownership_operations = ()
    if ownership_result is not None:
        detail = ownership_result.stage + (": " + ownership_result.diagnostic if ownership_result.diagnostic else "")
        if ownership_result.error_code is not None:
            detail += "; Win32 error " + str(ownership_result.error_code)
        if ownership_result.handle_close_succeeded is False:
            detail += "; temporary handle close failed; Win32 error " + str(ownership_result.handle_close_error_code)
        ownership_operations = (ProcessCleanupOperation("job_object_attach", ownership_result.attempted, ownership_result.succeeded, detail),)
    if job_attached:
        close_errors: list[str] = []
        try:
            closed = close_process_job(process)
        except Exception as error:
            closed = False
            close_errors.append(
                f"CloseHandle raised {type(error).__name__}: {error}"
            )
        if not closed:
            try:
                retried = close_process_job(process)
            except Exception as error:
                retried = False
                close_errors.append(
                    f"CloseHandle retry raised {type(error).__name__}: {error}"
                )
            close_detail = (
                "CloseHandle failed on the first attempt; retry succeeded."
                if retried else "CloseHandle failed after retry."
            )
            close_errors.append(close_detail)
            closed = retried
        details = prior_diagnostics + close_errors
        operation = ProcessCleanupOperation(
            "windows_job_object", True, closed, "; ".join(details)
        )
        return ProcessCleanupResult("windows_job_object", ownership_operations + (operation,))

    if current_platform_key() in {"linux", "darwin"}:
        if termination_result is not None and termination_result.tree_termination_succeeded is True:
            details = prior_diagnostics or ["Process group terminated during direct-child reaping."]
            operation = ProcessCleanupOperation("posix_process_group", True, True, "; ".join(details))
            return ProcessCleanupResult("posix_process_group", ownership_operations + (operation,))

        if prior_diagnostics:
            first_detail = "; ".join(prior_diagnostics)
        else:
            first_detail = ""
            try:
                if terminate_process_group(process.pid):
                    return ProcessCleanupResult(
                        "posix_process_group",
                        ownership_operations + (ProcessCleanupOperation("posix_process_group", True, True),),
                    )
                first_detail = "Process-group termination was not confirmed."
            except OSError as error:
                first_detail = str(error)
        try:
            retried = terminate_process_group(process.pid)
            retry_detail = (
                "Process-group cleanup retry succeeded."
                if retried else "Process-group cleanup retry was not confirmed."
            )
        except OSError as error:
            retried = False
            retry_detail = f"Process-group cleanup retry failed: {error}"
        operation = ProcessCleanupOperation(
            "posix_process_group", True, retried,
            f"First attempt failed: {first_detail}; {retry_detail}",
        )
        return ProcessCleanupResult("posix_process_group", ownership_operations + (operation,))
    return ProcessCleanupResult("direct_child_only", ownership_operations)

def execute_process(
    process: subprocess.Popen[object],
    *,
    on_output: Callable[[str], None],
    is_cancelled: Callable[[], bool],
    on_cancel: Callable[[], None] | None = None,
) -> ProcessExecution:
    """Stream output and report process completion and resource cleanup.

    The caller owns Popen creation and platform-specific creation options.
    This service owns direct-child supervision, established Job Object or
    process-group cleanup, output draining, cancellation, and reader lifetime.
    It never discovers or terminates unrelated processes by scanning PIDs.
    """
    ownership_result: ProcessOwnershipResult | None = None
    job_attached = False
    cleanup_result: ProcessCleanupResult | None = None
    output_queue: queue.Queue[tuple[str, str]] = queue.Queue()
    output_errors: list[str] = []
    reader: threading.Thread | None = None
    reader_started = False
    cancellation_requested = False
    resources_cleaned = False
    termination_result: ProcessTerminationResult | None = None

    def read_output() -> None:
        assert process.stdout is not None
        try:
            for line in process.stdout:
                output_queue.put(("line", line.rstrip("\r\n")))
        except BaseException as error:
            output_queue.put(("error", f"stdout read failed: {type(error).__name__}: {error}"))
        finally:
            try:
                process.stdout.close()
            except BaseException as error:
                output_queue.put(("error", f"stdout close failed: {type(error).__name__}: {error}"))
            output_queue.put(("end", ""))

    try:
        job_attached = attach_process_job(process)
        ownership_result = vars(process).get("_oneflow_ownership_result")
        if ownership_result is None:
            ownership_result = ProcessOwnershipResult("windows_job_object" if job_attached else "not_applicable", True if job_attached else False, True if job_attached else None, "legacy_attach_result", diagnostic="Compatibility attach result; detailed evidence unavailable.")
        reader = threading.Thread(
            target=read_output, name=f"oneflow-output-{process.pid}", daemon=True
        )
        reader.start()
        reader_started = True
        reader_finished = False

        while process.poll() is None or not reader_finished:
            if process.poll() is not None and not resources_cleaned:
                cleanup_result = cleanup_process_resources(
                    process, job_attached=job_attached,
                    termination_result=termination_result,
                    ownership_result=ownership_result,
                )
                resources_cleaned = True

            if not cancellation_requested and is_cancelled() and process.poll() is None:
                cancellation_requested = True
                if on_cancel is not None:
                    on_cancel()
                termination_result = terminate_and_reap(process)
                if not resources_cleaned:
                    cleanup_result = cleanup_process_resources(
                        process, job_attached=job_attached,
                    termination_result=termination_result,
                        ownership_result=ownership_result,
                    )
                    resources_cleaned = True

            try:
                line = output_queue.get(timeout=0.1)
            except queue.Empty:
                continue
            event, value = line
            if event == "end":
                reader_finished = True
            elif event == "error":
                output_errors.append(value)
                if process.poll() is None:
                    termination_result = terminate_and_reap(process)
                    if not resources_cleaned:
                        cleanup_result = cleanup_process_resources(
                            process, job_attached=job_attached,
                            termination_result=termination_result,
                            ownership_result=ownership_result,
                        )
                        resources_cleaned = True
            else:
                on_output(value)

        if not resources_cleaned:
            cleanup_result = cleanup_process_resources(
                process, job_attached=job_attached,
                    termination_result=termination_result,
                ownership_result=ownership_result,
            )
            resources_cleaned = True

        reader.join()
        assert cleanup_result is not None
        return ProcessExecution(
            return_code=process.returncode,
            cancelled=cancellation_requested,
            cleanup=cleanup_result,
            output_errors=tuple(output_errors),
        )
    except BaseException as error:
        try:
            if process.poll() is None:
                termination_result = terminate_and_reap(process)
        finally:
            if not resources_cleaned:
                cleanup_result = cleanup_process_resources(
                    process, job_attached=job_attached,
                    termination_result=termination_result,
                    ownership_result=ownership_result,
                )
                resources_cleaned = True
            if cleanup_result is not None and not cleanup_result.success:
                note = f"Process cleanup also failed: {cleanup_result.message}"
                if hasattr(error, "add_note"):
                    error.add_note(note)
            if reader_started and reader is not None:
                reader.join()
            elif process.stdout is not None:
                process.stdout.close()
        raise
