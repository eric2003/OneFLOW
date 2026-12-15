"""Process execution service for isolated OneFLOW case workspaces."""

from __future__ import annotations

import shutil
import subprocess
import threading
from datetime import datetime
from pathlib import Path
from typing import Callable
from uuid import uuid4

from .models import CaseDefinition, CaseRunResult, RunState
from .process_control import process_group_options
from .process_execution import execute_process


LogCallback = Callable[[str], None]


def build_command(executable: Path, case_directory: Path) -> list[str]:
    """Build the standard OneFLOW run command without shell interpolation."""

    return [str(executable.resolve()), "r", str(case_directory.resolve())]


def create_run_id() -> str:
    """Return a sortable, collision-resistant identifier for one batch."""

    timestamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    return f"{timestamp}-{uuid4().hex[:8]}"


def _copy_case_to_workspace(
    case: CaseDefinition,
    workspace_root: Path,
    run_id: str,
) -> Path:
    """Copy source inputs so generated files never overwrite checked-in cases."""

    destination = workspace_root / run_id / case.case_id
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        raise FileExistsError(f"Case workspace already exists: {destination}")

    shutil.copytree(
        case.case_directory,
        destination,
        ignore=shutil.ignore_patterns("__pycache__", ".git"),
    )
    return destination


def _case_database_destination(root: Path, case: CaseDefinition) -> Path:
    """Resolve a catalog-relative directory inside the disposable grid workspace."""
    relative = case.workspace_relative_directory or Path(case.case_id)
    if relative.is_absolute() or any(part in ("", ".", "..") for part in relative.parts):
        raise ValueError(
            f"Case Database directory must be a safe relative path: {relative}"
        )
    destination = (root / relative).resolve()
    try:
        destination.relative_to(root)
    except ValueError as error:
        raise ValueError(
            f"Case Database destination escapes its workspace: {destination}"
        ) from error
    if destination == root:
        raise ValueError("Case Database destination cannot be the workspace root.")
    return destination


def prepare_case_database_workspace(
    cases: list[CaseDefinition],
    workspace_root: Path,
) -> dict[str, Path]:
    """Refresh the grid workspace and stage cases at their catalog-relative paths."""
    root = workspace_root.expanduser().resolve()
    destinations: dict[str, Path] = {}
    sources: dict[str, Path] = {}
    for case in cases:
        source = case.case_directory.expanduser().resolve()
        destination = _case_database_destination(root, case)
        if source == root or root in source.parents:
            raise ValueError(
                f"Case source must be outside the disposable grid workspace: {source}"
            )
        if case.case_id in destinations:
            raise ValueError(f"Duplicate Case Database id: {case.case_id}")
        destinations[case.case_id] = destination
        sources[case.case_id] = source

    # Each catalog Case must be independently stageable. Parent/child
    # source or destination trees make refresh and ownership ambiguous.
    for index, case in enumerate(cases):
        for other in cases[index + 1:]:
            source = sources[case.case_id]
            other_source = sources[other.case_id]
            destination = destinations[case.case_id]
            other_destination = destinations[other.case_id]
            if source == other_source or destination == other_destination:
                raise ValueError(
                    "Duplicate Case Database source or destination: "
                    f"{case.case_id} ({destination}) and {other.case_id} ({other_destination})"
                )
            source_overlap = source in other_source.parents or other_source in source.parents
            destination_overlap = (
                destination in other_destination.parents
                or other_destination in destination.parents
            )
            if source_overlap or destination_overlap:
                raise ValueError(
                    "Overlapping Case Database paths are not allowed: "
                    f"{case.case_id} ({destination}) and {other.case_id} ({other_destination})"
                )

    root.mkdir(parents=True, exist_ok=True)
    for child in root.iterdir():
        if child.is_dir() and not child.is_symlink():
            shutil.rmtree(child)
        else:
            child.unlink()

    for case in cases:
        destination = destinations[case.case_id]
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copytree(
            case.case_directory,
            destination,
            ignore=shutil.ignore_patterns("__pycache__", ".git"),
        )
    return destinations


def prepare_case_directory(
    case: CaseDefinition,
    workspace_root: Path,
    run_id: str,
    execution_mode: str,
) -> Path:
    """Resolve the execution copy according to the user's selected location."""
    if execution_mode == "source":
        raise ValueError(
            "In-place execution is disabled. Run catalog cases from a workspace copy."
        )
    if execution_mode == "case_database":
        return prepare_case_database_workspace([case], workspace_root)[case.case_id]
    if execution_mode == "case_database_prepared":
        root = workspace_root.expanduser().resolve()
        destination = _case_database_destination(root, case)
        if not destination.is_dir():
            raise ValueError(f"Prepared Case Database directory is missing: {destination}")
        return destination
    if execution_mode in {"default_workspace", "custom_workspace"}:
        return _copy_case_to_workspace(case, workspace_root, run_id)
    raise ValueError(f"Unsupported case execution mode: {execution_mode!r}")


def run_case(
    case: CaseDefinition,
    executable: Path,
    workspace_root: Path,
    run_id: str,
    cancel_event: threading.Event,
    log: LogCallback,
    *,
    execution_mode: str = "default_workspace",
) -> CaseRunResult:
    """Run one case, forward combined output, and support cooperative stopping."""

    executable = executable.expanduser().resolve()
    if not executable.is_file():
        return CaseRunResult(
            case.case_id, RunState.FAILED, None, workspace_root,
            f"OneFLOW executable not found: {executable}",
        )
    if cancel_event.is_set():
        return CaseRunResult(
            case.case_id, RunState.CANCELLED, None, workspace_root,
            "Cancelled before process launch.",
        )

    try:
        case_workspace = prepare_case_directory(
            case, workspace_root, run_id, execution_mode
        )
        command = build_command(executable, case_workspace)
        log(f"[{case.case_id}] Command: {' '.join(command)}")
        log(f"[{case.case_id}] Working directory: {executable.parent}")

        process = subprocess.Popen(
            command,
            cwd=executable.parent,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            errors="replace",
            bufsize=1,
            **process_group_options(),
        )
        execution = execute_process(
            process,
            on_output=lambda line: log(f"[{case.case_id}] {line}"),
            is_cancelled=cancel_event.is_set,
            on_cancel=lambda: log(
                f"[{case.case_id}] Stop requested; terminating process tree."
            ),
        )
        return_code = execution.return_code
        state = RunState(execution.status.title())
        if execution.output_errors:
            message = "Process output stream failed: " + "; ".join(execution.output_errors)
        elif execution.status == "failed" and not execution.cleanup.success:
            message = f"Process cleanup failed: {execution.cleanup.message}"
        elif execution.cancelled:
            message = "Run cancelled."
        elif execution.return_code == 0:
            message = "Process exited successfully."
        else:
            message = f"OneFLOW exited with code {execution.return_code}."
        if execution.cleanup.success and execution.cleanup.message != "Process resources cleaned successfully.":
            message += f" {execution.cleanup.message}"

        return CaseRunResult(
            case.case_id,
            state,
            return_code,
            case_workspace,
            message,
            cleanup=execution.cleanup,
        )
    except (OSError, shutil.Error, ValueError) as error:
        return CaseRunResult(
            case.case_id, RunState.FAILED, None, workspace_root, str(error)
        )
