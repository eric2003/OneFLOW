"""Qt-independent subprocess execution for workflow processes."""

from __future__ import annotations

import queue
import subprocess
import threading
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path

from .process_control import (
    attach_process_job,
    close_process_job,
    process_group_options,
    terminate_and_reap,
    terminate_process_group,
    validate_process_command,
)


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
    attach_process_job(process)
    output_queue: queue.Queue[str | None] = queue.Queue()

    def read_output() -> None:
        assert process.stdout is not None
        try:
            for line in process.stdout:
                output_queue.put(line.rstrip("\r\n"))
        finally:
            process.stdout.close()
            output_queue.put(None)

    reader = threading.Thread(target=read_output, daemon=True)
    reader.start()
    reader_finished = False
    cancellation_requested = False
    job_closed = False
    try:
        while process.poll() is None or not reader_finished:
            if process.poll() is not None and not job_closed:
                close_process_job(process)
                terminate_process_group(process.pid)
                job_closed = True
            if is_cancelled() and process.poll() is None:
                cancellation_requested = True
                terminate_and_reap(process)
            try:
                line = output_queue.get(timeout=0.1)
                if line is None:
                    reader_finished = True
                else:
                    on_output(line)
            except queue.Empty:
                continue
        reader.join(timeout=1)
        close_process_job(process)
    except BaseException:
        try:
            if process.poll() is None:
                terminate_and_reap(process)
        finally:
            close_process_job(process)
            terminate_process_group(process.pid)
            reader.join(timeout=1)
        raise

    return_code = process.returncode
    if cancellation_requested:
        return ProcessResult("cancelled", return_code, "Workflow run cancelled.")
    if return_code == 0:
        return ProcessResult("succeeded", return_code, "OneFLOW exited successfully.")
    return ProcessResult("failed", return_code, f"OneFLOW exited with code {return_code}.")
