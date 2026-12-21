"""Detached process host for a single OneFLOW command."""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from dataclasses import replace
from pathlib import Path
from typing import Callable

from .background_task_registry import (
    ACTIVE_STATUSES,
    BackgroundTaskRegistry,
    utc_now,
)
from .process_identity import get_process_identity
from .process_control import (
    attach_process_job,
    process_group_options,
    terminate_and_reap,
    ProcessTerminationResult,
    ProcessOwnershipResult,
    validate_process_command,
)
from .process_execution import cleanup_process_resources


def _write_log(log_file: Path, message: str) -> None:
    log_file.parent.mkdir(parents=True, exist_ok=True)
    with log_file.open("a", encoding="utf-8", newline="\n") as stream:
        stream.write(message.rstrip("\n") + "\n")
        stream.flush()


def run_host(
    *,
    root: Path,
    task_id: str,
    command: list[str],
    cwd: Path,
    stop_file: Path | None = None,
    poll_interval: float = 0.2,
    stop_grace_period: float = 5.0,
    popen: Callable = subprocess.Popen,
) -> int:
    """Run a command independently of the GUI and persist its final state."""
    command = validate_process_command(command)
    registry = BackgroundTaskRegistry(root)
    task = registry.load(task_id)
    log_file = Path(task.log_file)
    stop_path = stop_file or registry.stop_file_path(task_id)

    def claim_host(current):
        if current.host_pid is not None:
            raise RuntimeError(
                f"Task {task_id!r} is already claimed by host PID {current.host_pid}."
            )
        if current.status not in {"starting", "stopping"}:
            raise RuntimeError(
                f"Task {task_id!r} cannot be claimed from state {current.status!r}."
            )
        return replace(
            current,
            host_pid=os.getpid(),
            process_pid=None,
            host_identity=get_process_identity(os.getpid()),
            process_identity=None,
            status=("stopping" if current.status == "stopping" else "running"),
            updated_at=utc_now(),
            message="Background host started.",
        )

    task = registry.update(task_id, claim_host)
    _write_log(log_file, f"Background host PID: {os.getpid()}")
    process = None
    final_status = "failed"
    final_message = "Background host failed."
    return_code = 1
    stop_requested = False
    ownership_result: ProcessOwnershipResult | None = None
    job_attached = False
    termination_result: ProcessTerminationResult | None = None
    cleanup_complete = True
    try:
        with log_file.open("a", encoding="utf-8", newline="\n") as stream:
            stream.write("Command: " + json.dumps(command, ensure_ascii=True) + "\n")
            stream.flush()
            process = popen(
                command,
                cwd=str(cwd),
                stdin=subprocess.DEVNULL,
                stdout=stream,
                stderr=subprocess.STDOUT,
                shell=False,
                **process_group_options(no_console=True),
            )
            job_attached = attach_process_job(process)
            ownership_result = vars(process).get("_oneflow_ownership_result")
            if ownership_result is None:
                ownership_result = ProcessOwnershipResult("windows_job_object" if job_attached else "not_applicable", True if job_attached else False, True if job_attached else None, "legacy_attach_result", diagnostic="Compatibility attach result; detailed evidence unavailable.")
            task = registry.update(
                task_id,
                lambda current: replace(
                    current,
                    process_pid=process.pid,
                    process_identity=get_process_identity(process.pid),
                    updated_at=utc_now(),
                    message="OneFLOW process started.",
                ),
            )
            while process.poll() is None:
                if stop_path.exists():
                    task = registry.update(
                        task_id,
                        lambda current: (
                            replace(
                                current,
                                status="stopping",
                                updated_at=utc_now(),
                                message="Stop requested.",
                            )
                            if current.status in {"starting", "running", "stopping"}
                            else current
                        ),
                    )
                    if task.status not in {"starting", "running", "stopping"}:
                        stop_path.unlink(missing_ok=True)
                        continue
                    stop_requested = True
                    # Allow cooperative children to cancel nested process
                    # groups before the host applies its emergency fallback.
                    stop_deadline = time.monotonic() + max(0.0, stop_grace_period)
                    while process.poll() is None and time.monotonic() < stop_deadline:
                        time.sleep(min(poll_interval, max(0.0, stop_deadline - time.monotonic())))
                    if process.poll() is None:
                        _write_log(
                            log_file,
                            "Cooperative stop grace period expired; terminating the host process tree.",
                        )
                        termination_result = terminate_and_reap(
                            process, timeout=5.0
                        )
                    break
                time.sleep(poll_interval)
            return_code = process.wait()
        # A cooperative child may observe the request and exit before the
        # host's polling loop notices the stop file. Preserve that request as
        # the cause of termination instead of classifying its non-zero exit
        # code as an ordinary task failure.
        if stop_requested:
            final_status = "stopped"
            final_message = "Process stopped by request."
        elif return_code == 0:
            final_status = "succeeded"
            final_message = "Process completed successfully."
        else:
            final_status = "failed"
            final_message = f"Process exited with code {return_code}."
    except Exception as error:
        _write_log(log_file, f"Background host error: {error}")
        if process is not None and process.poll() is None:
            termination_result = terminate_and_reap(process, timeout=5.0)
        if stop_requested and process is not None and process.poll() is not None:
            final_status = "stopped"
            final_message = "Process stopped by request."
        else:
            final_status = "failed"
            final_message = f"Background host error: {error}"
    finally:
        if process is not None:
            try:
                cleanup = cleanup_process_resources(
                    process,
                    job_attached=job_attached,
                    termination_result=termination_result,
                    ownership_result=ownership_result,
                )
                _write_log(
                    log_file,
                    "Process cleanup result: "
                    + json.dumps(cleanup.to_dict(), ensure_ascii=True, sort_keys=True),
                )
                if not cleanup.complete:
                    cleanup_complete = False
                    cleanup_state = "failed" if not cleanup.success else "incomplete"
                    _write_log(
                        log_file,
                        f"Background process cleanup {cleanup_state}: {cleanup.message}",
                    )
                    final_status = "failed"
                    final_message = (
                        f"Process cleanup {cleanup_state}: {cleanup.message}"
                    )
                    if return_code == 0:
                        return_code = 1
            except Exception as error:
                cleanup_complete = False
                final_status = "failed"
                final_message = f"Process cleanup failed: {error}"
                if return_code == 0:
                    return_code = 1
                # Cleanup diagnostics must not prevent the task's final state
                # from being persisted.
                try:
                    _write_log(
                        log_file,
                        f"Background process cleanup error: {error}",
                    )
                except OSError:
                    pass
        def finalize(current):
            nonlocal final_status, final_message
            # Stop requests and terminal commits both run under the registry
            # lock. Whichever update wins defines the lifecycle outcome:
            # a request accepted first is preserved; a terminal task cannot
            # be reopened by a later request.
            if current.status in ACTIVE_STATUSES and stop_path.exists():
                stop_path.unlink(missing_ok=True)
                if cleanup_complete:
                    final_status = "stopped"
                    final_message = "Process stopped by request."
            return replace(
                current,
                status=final_status,
                updated_at=utc_now(),
                message=final_message,
            )

        registry.update(task_id, finalize)
        _write_log(log_file, f"Final status: {final_status} ({final_message})")
    return return_code


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--task-id", required=True)
    parser.add_argument("--command-file", required=True, type=Path)
    parser.add_argument("--cwd", required=True, type=Path)
    args = parser.parse_args(argv)
    payload = json.loads(args.command_file.read_text(encoding="utf-8"))
    command = payload.get("command")
    if not isinstance(command, list):
        parser.error("command file must contain a string array named 'command'")
    try:
        command = validate_process_command(command)
    except ValueError as error:
        parser.error(str(error))
    return run_host(
        root=args.root,
        task_id=args.task_id,
        command=command,
        cwd=args.cwd,
    )


if __name__ == "__main__":
    raise SystemExit(main())
