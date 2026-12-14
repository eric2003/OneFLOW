"""Launch and control detached background task hosts."""

from __future__ import annotations

import json
import subprocess
import sys
import threading
import time
from dataclasses import replace
from pathlib import Path
from typing import Sequence

from .background_task_registry import ACTIVE_STATUSES, BackgroundTaskRegistry, utc_now
from .process_control import process_group_options, validate_process_command
from .process_identity import identity_supported, process_identity_matches

def _reap_host_process(process: subprocess.Popen) -> None:
    """Wait for a detached host so its process handle is always collected."""
    threading.Thread(
        target=process.wait,
        name=f"oneflow-background-host-{process.pid}",
        daemon=True,
    ).start()


def start_background_task(
    *,
    root: Path,
    task_id: str,
    command: Sequence[str],
    cwd: Path,
    repository_root: Path,
    python_executable: str | None = None,
    startup_timeout: float = 5.0,
) -> int:
    """Launch a detached host and wait until its registry record acknowledges it."""
    command = validate_process_command(command)
    registry = BackgroundTaskRegistry(root)
    task = registry.load(task_id)
    if task.status not in {"starting", "stopping"} or task.host_pid is not None:
        raise ValueError(f"Task {task_id!r} is not awaiting a background host launch.")
    config_directory = root / "background-task-config"
    config_directory.mkdir(parents=True, exist_ok=True)
    config_file = config_directory / f"{task_id}.json"
    config_file.write_text(
        json.dumps({"command": list(command)}, ensure_ascii=True, indent=2) + "\n",
        encoding="utf-8",
    )
    python = python_executable or sys.executable
    host_command = [
        python,
        "-m",
        "tools.oneflow_gui.background_task_host",
        "--root",
        str(root.resolve()),
        "--task-id",
        task_id,
        "--command-file",
        str(config_file.resolve()),
        "--cwd",
        str(cwd.resolve()),
    ]
    options = {
        "stdin": subprocess.DEVNULL,
        "stdout": subprocess.DEVNULL,
        "stderr": subprocess.DEVNULL,
        "cwd": str(repository_root.resolve()),
        "close_fds": True,
    }
    options.update(process_group_options(detached=True))
    process = subprocess.Popen(host_command, **options)
    _reap_host_process(process)
    deadline = time.monotonic() + startup_timeout
    while time.monotonic() < deadline:
        current = registry.load(task_id)
        if current.host_pid == process.pid or current.status not in ACTIVE_STATUSES:
            if current.host_pid == process.pid or current.status in {
                "succeeded",
                "failed",
                "stopped",
            }:
                return process.pid
            break
        if process.poll() is not None:
            raise RuntimeError(
                f"Background host exited before acknowledging task {task_id!r} "
                f"(exit code {process.returncode})."
            )
        time.sleep(0.05)
    current = registry.load(task_id)
    if current.host_pid != process.pid and current.status in ACTIVE_STATUSES:
        raise RuntimeError(
            f"Background host did not acknowledge task {task_id!r} "
            f"within {startup_timeout:.1f} seconds."
        )
    return process.pid


def request_background_stop(root: Path, task_id: str) -> None:
    """Ask the host to stop its active process using a persistent request file."""
    registry = BackgroundTaskRegistry(root)
    stop_file = registry.records_directory / f"{task_id}.stop"

    def request_stop(current):
        if current.status not in ACTIVE_STATUSES:
            return current
        stop_file.write_text(utc_now() + "\n", encoding="utf-8")
        return replace(
            current,
            status="stopping",
            updated_at=utc_now(),
            message="Stop requested by the user.",
        )

    task = registry.update(task_id, request_stop)
    if task.status not in ACTIVE_STATUSES:
        stop_file.unlink(missing_ok=True)


_reconcile_lock = threading.Lock()
_last_reconcile: dict[str, float] = {}
_last_reconcile_reports: dict[str, dict[str, object]] = {}


def reconcile_background_tasks(root: Path, *, force: bool = False) -> dict[str, object]:
    """Conservatively reconcile active records without PID-only process cleanup."""
    registry = BackgroundTaskRegistry(root)
    key = str(root.resolve())
    now = time.monotonic()
    with _reconcile_lock:
        if not force and now - _last_reconcile.get(key, 0.0) < 5.0:
            cached = _last_reconcile_reports.get(key)
            if cached is not None:
                result = dict(cached)
                result["throttled"] = True
                return result
            return {"checked": 0, "unchanged": 0, "lost": [], "unresolved": [], "throttled": True}
        _last_reconcile[key] = now

    report: dict[str, object] = {
        "checked": 0, "unchanged": 0, "lost": [], "unresolved": [], "throttled": False
    }
    if not identity_supported():
        report["unresolved"].extend({
            "task_id": task.task_id,
            "kind": "platform_identity_unsupported",
            "reason": "This platform has no supported process identity provider; automatic recovery was not attempted.",
        } for task in registry.list_active_tasks())
        report["checked"] = len(report["unresolved"])
        _last_reconcile_reports[key] = dict(report)
        return report

    for task in registry.list_active_tasks():
        report["checked"] = int(report["checked"]) + 1
        if not task.host_identity or task.host_pid is None:
            report["unresolved"].append({
                "task_id": task.task_id,
                "kind": "host_identity_missing",
                "reason": "Host process identity is unavailable; automatic recovery was not attempted.",
            })
            continue

        host_matches = process_identity_matches(task.host_pid, task.host_identity)
        if host_matches is True:
            report["unchanged"] = int(report["unchanged"]) + 1
            continue
        if host_matches is None:
            report["unresolved"].append({
                "task_id": task.task_id,
                "kind": "host_identity_unavailable",
                "reason": "The host identity could not be checked; automatic recovery was not attempted.",
            })
            continue

        if task.process_pid is None:
            reason = "Host exited before a child process was recorded."
        elif not task.process_identity:
            report["unresolved"].append({
                "task_id": task.task_id,
                "kind": "child_identity_missing",
                "reason": "Child process identity is missing; PID reuse cannot be excluded.",
            })
            continue
        else:
            child_matches = process_identity_matches(task.process_pid, task.process_identity)
            if child_matches is True:
                report["unresolved"].append({
                    "task_id": task.task_id,
                    "kind": "orphan_child_alive",
                    "reason": "The recorded child is still alive without its host; safe process-handle cleanup is unavailable.",
                })
                continue
            if child_matches is None:
                report["unresolved"].append({
                    "task_id": task.task_id,
                    "kind": "child_identity_unavailable",
                    "reason": "The child identity could not be checked; PID reuse cannot be excluded.",
                })
                continue
            reason = "Host and recorded child processes are no longer present with their recorded identities."

        updated = registry.update(
            task.task_id,
            lambda current, message=reason: replace(
                current, status="lost", updated_at=utc_now(), message=message
            ) if current.status in ACTIVE_STATUSES else current,
        )
        if updated.status == "lost":
            report["lost"].append(task.task_id)
        else:
            report["unresolved"].append({
                "task_id": task.task_id,
                "kind": "task_changed_during_recovery",
                "reason": "Task became terminal during reconciliation; its state was preserved.",
            })

    _last_reconcile_reports[key] = dict(report)
    return report
