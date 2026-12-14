"""Persistent settings shared by the OneFLOW desktop tools."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

from .path_utils import HostPathResolver, PathResolutionError
from .user_data_paths import UserDataPaths


# Derive the default from this source checkout, not one developer's machine.
DEFAULT_REPOSITORY_ROOT = Path(__file__).resolve().parents[2]


def workflow_editor_mode_for_run_mode(run_mode: str) -> str | None:
    """Map a saved run preference to the matching workflow editor draft mode."""
    return {
        "multi_case": "multi_directory",
        "dependency_workflow": "case_graph",
    }.get(run_mode)


@dataclass(frozen=True, slots=True)
class ApplicationSettings:
    """User-specific settings that are independent of run workspaces."""

    repository_root: Path = DEFAULT_REPOSITORY_ROOT
    build_configuration: str = "Debug"
    executable_path: str = ""
    run_mode: str = "single_case"
    source_editor: str = "vscode"
    warnings: tuple[str, ...] = ()

    @classmethod
    def load(
        cls,
        settings_file: Path | None = None,
        *,
        default_repository_root: Path | None = None,
    ) -> "ApplicationSettings":
        user_paths = UserDataPaths.discover()
        warnings: list[str] = []
        if user_paths.configuration_error:
            warnings.append(
                "ONEFLOW_HOME is incompatible with this host; using the default "
                "~/.oneflow directory: " + user_paths.configuration_error
            )
        path = settings_file or user_paths.settings_file
        fallback_root = (
            Path(default_repository_root).expanduser()
            if default_repository_root is not None
            else DEFAULT_REPOSITORY_ROOT
        )
        if not path.is_file():
            return cls(repository_root=fallback_root, warnings=tuple(warnings))
        with path.open("r", encoding="utf-8") as stream:
            data = json.load(stream)
        repository = data.get("repository_root")
        if not isinstance(repository, str) or not repository.strip():
            return cls(repository_root=fallback_root, warnings=tuple(warnings))
        try:
            repository_path = HostPathResolver.resolve(repository.strip())
        except PathResolutionError as error:
            repository_path = fallback_root.resolve()
            warnings.append("Saved repository root is incompatible with this host: " + str(error))
        configuration = data.get("build_configuration", "Debug")
        if configuration not in {"Debug", "Release"}:
            configuration = "Debug"
        executable = data.get("executable_path", "")
        if not isinstance(executable, str):
            executable = ""
        executable = executable.strip()
        if executable:
            try:
                executable = str(HostPathResolver.resolve(executable))
            except PathResolutionError as error:
                warnings.append("Saved executable path is incompatible with this host: " + str(error))
                executable = ""
        run_mode = data.get("run_mode", "single_case")
        if run_mode not in {"single_case", "multi_case", "dependency_workflow"}:
            run_mode = "single_case"
        source_editor = data.get("source_editor", "vscode")
        if source_editor not in {"vscode", "vs2026", "vs2022", "notepad++"}:
            source_editor = "vscode"
        return cls(repository_path, configuration, executable, run_mode, source_editor, tuple(warnings))

    def save(self, settings_file: Path | None = None) -> None:
        path = settings_file or UserDataPaths.discover().settings_file
        path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "repository_root": str(HostPathResolver.resolve(self.repository_root)),
            "build_configuration": self.build_configuration,
            "executable_path": (
                str(HostPathResolver.resolve(self.executable_path))
                if self.executable_path.strip()
                else ""
            ),
            "run_mode": self.run_mode,
            "source_editor": self.source_editor,
        }
        with path.open("w", encoding="utf-8", newline="\n") as stream:
            json.dump(payload, stream, indent=2)
            stream.write("\n")


def resolve_repository_root(
    settings: ApplicationSettings,
    discovered_root: Path,
) -> Path:
    """Use the configured checkout when present, with a portable launch fallback."""
    try:
        configured = HostPathResolver.resolve(settings.repository_root)
    except PathResolutionError:
        return discovered_root.resolve()
    if configured.is_dir():
        return configured.resolve()
    return discovered_root.resolve()
