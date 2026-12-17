"""Small, immutable data models shared by the desktop application."""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from pathlib import Path

from .process_execution import ProcessCleanupResult


class RunState(str, Enum):
    """Lifecycle states displayed for each case in the run queue."""

    PENDING = "Pending"
    RUNNING = "Running"
    SUCCEEDED = "Succeeded"
    FAILED = "Failed"
    CANCELLED = "Cancelled"


@dataclass(frozen=True, slots=True)
class CaseImplementation:
    """One selectable producer implementation for a catalog Case."""

    implementation_id: str
    kind: str
    runner_script: Path | None = None
    compiler_standard: str | None = None
    command: str | None = None
    mesh_size: float | None = None
    cut_inset_diameter_factor: float | None = None
    runner: str = "script"


@dataclass(frozen=True, slots=True)
class CaseDefinition:
    """Resolved catalog entry; paths are absolute and validated at load time."""

    case_id: str
    title: str
    case_directory: Path
    runtime_config: Path | None
    profile: Path | None
    layout: Path | None
    group: str = "General"
    execution_kind: str = "oneflow"
    execution_script: Path | None = None
    workspace_relative_directory: Path | None = None
    dimension: int | None = None
    requires_gmsh: bool = False
    implementations: tuple[CaseImplementation, ...] = ()
    default_implementation: str | None = None


@dataclass(frozen=True, slots=True)
class CaseRunResult:
    """Outcome of one process invocation, independent of the GUI toolkit."""

    case_id: str
    state: RunState
    return_code: int | None
    workspace: Path
    message: str
    cleanup: ProcessCleanupResult | None = None
