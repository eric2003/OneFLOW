"""Discover conventional OneFLOW executable locations without scanning the disk."""

from __future__ import annotations

import os
import shutil
from pathlib import Path
from typing import Callable, Mapping


class ExecutableNotFoundError(FileNotFoundError, RuntimeError):
    """Missing executable reported as both filesystem and capability error."""


def executable_candidates(
    repository_root: Path,
    environ: Mapping[str, str] | None = None,
    *,
    platform_name: str | None = None,
    path_lookup: Callable[[str, str | None], str | None] | None = None,
) -> list[Path]:
    """Return existing executable candidates in a predictable preference order.

    Repository build outputs are preferred for development. Conventional
    installation locations and PATH are fallbacks; no recursive search occurs.
    """
    environment = os.environ if environ is None else environ
    root = repository_root.expanduser().resolve()
    platform_value = (platform_name or os.name).lower()
    is_windows = platform_value in {"nt", "windows"}

    configured_executable = environment.get("ONEFLOW_EXECUTABLE", "").strip()
    configured_candidates = [Path(configured_executable).expanduser()] if configured_executable else []

    if is_windows:
        build_candidates = [
            root / "build" / "bin" / "Debug" / "OneFLOW.exe",
            root / "build" / "bin" / "Release" / "OneFLOW.exe",
        ]
        fallback_candidates: list[Path] = []
        for variable in ("ProgramFiles", "ProgramFiles(x86)"):
            directory = environment.get(variable)
            if directory:
                fallback_candidates.append(
                    Path(directory) / "OneFLOW" / "bin" / "OneFLOW.exe"
                )
        local_app_data = environment.get("LOCALAPPDATA")
        if local_app_data:
            fallback_candidates.append(
                Path(local_app_data) / "Programs" / "OneFLOW" / "bin" / "OneFLOW.exe"
            )
    else:
        build_candidates = [
            root / "build" / "bin" / "OneFLOW",
            root / "build" / "bin" / "Debug" / "OneFLOW",
            root / "build" / "bin" / "Release" / "OneFLOW",
        ]
        fallback_candidates = [
            Path("/usr/local/bin/OneFLOW"),
            Path("/usr/bin/OneFLOW"),
        ]
    executable_name = "OneFLOW.exe" if is_windows else "OneFLOW"
    if path_lookup is None:
        path_executable = shutil.which(
            executable_name,
            path=environment.get("PATH"),
        )
    else:
        path_executable = path_lookup(executable_name, environment.get("PATH"))
    if path_executable:
        fallback_candidates.append(Path(path_executable))

    unique_candidates: list[Path] = []
    seen: set[str] = set()
    for candidate in [*configured_candidates, *build_candidates]:
        normalized = os.path.normcase(str(candidate))
        if normalized not in seen:
            seen.add(normalized)
            resolved = candidate.resolve()
            if candidate in configured_candidates and not resolved.is_file():
                continue
            unique_candidates.append(resolved)
    for candidate in fallback_candidates:
        normalized = os.path.normcase(str(candidate))
        if normalized in seen:
            continue
        seen.add(normalized)
        if candidate.is_file():
            unique_candidates.append(candidate.resolve())

    return unique_candidates



def default_executable_path(
    repository_root: Path,
    configuration: str = "Debug",
    *,
    environ: Mapping[str, str] | None = None,
    platform_name: str | None = None,
) -> Path:
    """Return the platform-correct default solver path for this build layout.

    Prefer an existing configuration-specific output. Single-configuration
    Unix builds place the executable directly in build/bin, so that is the
    fallback there. Windows multi-configuration builds use the configuration
    directory and the native .exe suffix.
    """
    environment = os.environ if environ is None else environ
    configured = environment.get("ONEFLOW_EXECUTABLE", "").strip()
    if configured:
        configured_path = Path(configured).expanduser().resolve()
        if configured_path.is_file():
            return configured_path

    root = repository_root.expanduser().resolve()
    platform_value = (platform_name or os.name).lower()
    is_windows = platform_value in {"nt", "windows"}
    name = "OneFLOW.exe" if is_windows else "OneFLOW"
    configured = root / "build" / "bin" / configuration / name
    single_config = root / "build" / "bin" / name
    for candidate in (configured, single_config):
        if candidate.is_file():
            return candidate.resolve()
    return configured.resolve() if is_windows else single_config.resolve()


def discover_geometry_executable(
    repository_root: Path,
    environ: Mapping[str, str] | None = None,
    *,
    platform_name: str | None = None,
    path_lookup: Callable[[str, str | None], str | None] | None = None,
) -> Path:
    """Resolve the prebuilt shared OneFLOW_Geometry_CLI CLI from the repository root."""
    environment = os.environ if environ is None else environ
    root = repository_root.expanduser().resolve()
    is_windows = (platform_name or os.name).lower() in {"nt", "windows"}
    suffixes = (".exe", "") if is_windows else ("",)
    candidates: list[Path] = []
    configured = environment.get("ONEFLOW_GEOMETRY_EXECUTABLE", "").strip()
    if configured:
        candidates.append(Path(configured).expanduser())
    directories = (
        "build/bin/Debug", "build/bin/Release", "build/bin/RelWithDebInfo",
        "build/bin/MinSizeRel", "build/bin", "build/Debug", "build/Release",
        "build", "bin",
    )
    for suffix in suffixes:
        name = f"OneFLOW_Geometry_CLI{suffix}"
        candidates.extend(root / directory / name for directory in directories)
    for suffix in suffixes:
        name = f"OneFLOW_Geometry_CLI{suffix}"
        if path_lookup is None:
            # shutil.which's second positional parameter is mode (an int),
            # not PATH. Always pass PATH by keyword.
            found = shutil.which(name, path=environment.get("PATH"))
        else:
            found = path_lookup(name, environment.get("PATH"))
        if found:
            candidates.append(Path(found))
    searched: list[str] = []
    seen: set[str] = set()
    for candidate in candidates:
        resolved = candidate.expanduser().resolve()
        key = os.path.normcase(str(resolved))
        if key in seen:
            continue
        seen.add(key)
        searched.append(str(resolved))
        if resolved.is_file():
            return resolved
    raise ExecutableNotFoundError(
        "Prebuilt OneFLOW_Geometry_CLI executable was not found. Build the "
        "OneFLOW_Geometry_CLI CMake target once or set ONEFLOW_GEOMETRY_EXECUTABLE. "
        "Searched:\n" + "\n".join(f"  - {item}" for item in searched)
    )
