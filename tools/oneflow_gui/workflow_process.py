"""Qt-independent subprocess execution for workflow processes."""

from __future__ import annotations

import subprocess
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path

from .process_control import process_group_options, validate_process_command
from .process_execution import execute_process


def _process_creation_options() -> dict[str, object]:
    """Combine process-tree isolation with the platform no-console option."""
    return process_group_options(no_console=True)


@dataclass(frozen=True, slots=True)
class ProcessResult:
    """Outcome of one external process."""

    status: str
    return_code: int
    message: str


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

    if execution.cancelled:
        return ProcessResult(
            "cancelled", execution.return_code, "Workflow run cancelled."
        )
    if execution.return_code == 0:
        return ProcessResult(
            "succeeded", execution.return_code, "OneFLOW exited successfully."
        )
    return ProcessResult(
        "failed",
        execution.return_code,
        f"OneFLOW exited with code {execution.return_code}.",
    )
