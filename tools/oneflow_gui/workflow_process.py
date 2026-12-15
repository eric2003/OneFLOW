"""Qt-independent subprocess execution for workflow processes."""

from __future__ import annotations

import subprocess
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path

from .process_control import process_group_options, validate_process_command
from .process_execution import ProcessCleanupResult, execute_process


def _process_creation_options() -> dict[str, object]:
    """Combine process-tree isolation with the platform no-console option."""
    return process_group_options(no_console=True)


@dataclass(frozen=True, slots=True)
class ProcessResult:
    """Outcome of one external process."""

    status: str
    return_code: int
    message: str
    cleanup: ProcessCleanupResult | None = None
    output_errors: tuple[str, ...] = ()


def run_process(
    command: Sequence[str],
    *,
    cwd: Path,
    on_output: Callable[[str], None],
    is_cancelled: Callable[[], bool],
) -> ProcessResult:
    """Run a command, stream merged output, and support cooperative cancellation."""
    command = validate_process_command(command)

    process = subprocess.Popen(
        command,
        cwd=str(cwd),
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
