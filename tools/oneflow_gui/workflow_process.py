"""Qt-independent subprocess execution for workflow processes."""

from __future__ import annotations

import subprocess
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from .process_control import process_group_options, validate_process_command
from .process_execution import ProcessCleanupResult, execute_process


def _process_creation_options() -> dict[str, object]:
    """Combine process-tree isolation with the platform no-console option."""
    return process_group_options(no_console=True)


@dataclass(frozen=True, slots=True)
class ProcessResult:
    """Direct-child outcome plus the process-lifecycle postcondition."""

    status: str
    return_code: int
    message: str
    cleanup: ProcessCleanupResult | None = None
    output_errors: tuple[str, ...] = ()

    @property
    def lifecycle_status(self) -> str:
        """Return the task outcome after applying the cleanup postcondition."""
        if self.cleanup is not None and not self.cleanup.complete:
            return "failed"
        return self.status

    @property
    def lifecycle_return_code(self) -> int:
        """Return the task-level code without rewriting the direct-child result."""
        if self.cleanup is not None and not self.cleanup.complete:
            return 1
        if self.status == "failed" and self.return_code == 0:
            return 1
        return self.return_code


def run_process(
    command: Sequence[str],
    *,
    cwd: Path,
    on_output: Callable[[str], None],
    is_cancelled: Callable[[], bool],
    env: Mapping[str, str] | None = None,
) -> ProcessResult:
    """Run a command, stream merged output, and support cooperative cancellation."""
    command = validate_process_command(command)

    process = subprocess.Popen(
        command,
        cwd=str(cwd),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        errors="replace",
        bufsize=1,
        **_process_creation_options(),
    )
    execution = execute_process(
        process,
        on_output=on_output,
        is_cancelled=is_cancelled,
    )

    if execution.output_errors:
        message = "Process output stream failed: " + "; ".join(execution.output_errors)
    elif execution.cancelled:
        message = "Workflow run cancelled."
    elif execution.return_code == 0:
        message = "OneFLOW exited successfully."
    else:
        message = f"OneFLOW exited with code {execution.return_code}."

    # Keep execution status as the process fact, but never hide a failed
    # resource-cleanup postcondition from callers of this adapter.
    if not execution.cleanup.success:
        message += f" Process cleanup failed: {execution.cleanup.message}"
    elif execution.cleanup.message != "Process resources cleaned successfully.":
        message += f" {execution.cleanup.message}"
    return ProcessResult(
        execution.status, execution.return_code, message, execution.cleanup,
        execution.output_errors,
    )
