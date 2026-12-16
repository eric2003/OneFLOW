"""Centralized, platform-independent paths for OneFLOW user data."""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

from tools.oneflow_gui.path_utils import HostPathResolver, PathResolutionError


@dataclass(frozen=True, slots=True)
class UserDataPaths:
    """Resolve user-owned application data without creating directories."""

    root: Path
    configuration_error: str | None = None

    @classmethod
    def discover(
        cls,
        *,
        home: Path | None = None,
        environ: Mapping[str, str] | None = None,
        platform_name: str | None = None,
        strict: bool = False,
    ) -> "UserDataPaths":
        """Use ONEFLOW_HOME when configured, otherwise the user's home folder.

        The default is ``~/.oneflow`` on every supported OS. An incompatible
        explicit override falls back to that default and is retained as
        ``configuration_error``; callers can request ``strict=True`` to raise.
        """
        environment = os.environ if environ is None else environ
        configured_root = environment.get("ONEFLOW_HOME", "").strip()
        default_root = HostPathResolver.resolve(
            (home if home is not None else Path.home()) / ".oneflow"
        )
        if not configured_root:
            return cls(default_root)
        try:
            root = HostPathResolver.resolve(configured_root, platform_name=platform_name)
        except PathResolutionError as error:
            if strict:
                raise
            return cls(default_root, str(error))
        return cls(root)

    @property
    def settings_file(self) -> Path:
        return self.root / "settings.json"

    @property
    def parameter_catalog_database(self) -> Path:
        """SQLite index and immutable snapshots of parsed case parameters."""
        return self.root / "parameter-catalog.sqlite3"

    @property
    def projects(self) -> Path:
        """Default parent for user-created projects and workspace definitions."""
        return self.root / "projects"

    @property
    def workspaces(self) -> Path:
        """Parent for user-managed multi-case workspaces."""
        return self.root / "workspaces"

    @property
    def mesh_generation(self) -> Path:
        """Default output root for generated meshes and their reports."""
        return self.root / "mesh-generation"

    @property
    def mesh_layout_workspace(self) -> Path:
        """Keep editable mesh specifications and generated layouts outside the repository."""
        return self.root / "mesh-layout-workspace"

    @property
    def mesh_layout_projects(self) -> Path:
        return self.mesh_layout_workspace / "projects"

    @property
    def mesh_layout_specifications(self) -> Path:
        return self.mesh_layout_workspace / "specifications"

    @property
    def mesh_layout_outputs(self) -> Path:
        return self.mesh_layout_workspace / "layouts"

    @property
    def workflow_data(self) -> Path:
        """Keep the existing data location so saved workflows and history survive."""
        return self.root / "workflow-data"

    @property
    def workflow_definitions(self) -> Path:
        return self.workflow_data / "definitions"

    @property
    def workflow_runs(self) -> Path:
        return self.workflow_data / "runs"

    @property
    def executions(self) -> Path:
        return self.workflow_data / "executions"

    @property
    def grid_development(self) -> Path:
        """Disposable workspace for staged grid-development Cases."""
        return self.root / "grid-development"

    @property
    def grid_development_cases(self) -> Path:
        """Fixed staging root for selected grid-development Cases."""
        return self.grid_development / "cases"

    @property
    def stl_to_gmsh_staging(self) -> Path:
        """Default staging root for the standalone STL-to-Gmsh Case runner."""
        return self.grid_development / "stl-to-gmsh"

    @property
    def mesh_validation(self) -> Path:
        """Stable root for end-to-end mesh-to-CFD validation workspaces."""
        return self.root / "mesh-validation"

    @property
    def cfd_regression_workspace(self) -> Path:
        """Keep disposable CFD regression copies outside the source repository."""
        return self.root / "cfd-regression"

    @property
    def contract_workbench(self) -> Path:
        """Contract Workbench cache outside the source repository."""
        return self.root / "contract-workbench"

    @property
    def contract_workbench_preview(self) -> Path:
        """Rendered formula/curve PNG previews (writable user cache)."""
        return self.contract_workbench / "preview"

    @property
    def logs(self) -> Path:
        return self.root / "logs"

    @property
    def test_runs(self) -> Path:
        """Root for durable test-run artifacts, separate from the source tree."""
        return self.root / "test-runs"

    @property
    def test_run_logs(self) -> Path:
        """Captured stdout/stderr from GUI-launched test commands."""
        return self.test_runs / "logs"

    @property
    def verification_execution_records(self) -> Path:
        """Append-only verification evidence, separate from workflow task history."""
        return self.root / "verification" / "execution-records.jsonl"
