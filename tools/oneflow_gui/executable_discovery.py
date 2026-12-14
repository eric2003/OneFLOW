"""Discover OneFLOW runtime executables through shared, data-driven profiles."""

from __future__ import annotations

import os
import shutil
from pathlib import Path
from typing import Callable, Mapping

from tools.oneflow_gui.runtime_platform import platform_profile
from tools.oneflow_gui.path_utils import PathResolutionError, resolve_host_path


class ExecutableNotFoundError(FileNotFoundError, RuntimeError):
    """Missing executable reported as both filesystem and capability error."""


def _path_lookup(name: str, search_path: str | None, lookup) -> str | None:
    if lookup is not None:
        return lookup(name, search_path)
    return shutil.which(name, path=search_path)


def executable_candidates(
    repository_root: Path,
    environ: Mapping[str, str] | None = None,
    *,
    platform_name: str | None = None,
    path_lookup: Callable[[str, str | None], str | None] | None = None,
) -> list[Path]:
    """Return solver candidates in preference order without scanning the disk."""
    environment = os.environ if environ is None else environ
    profile = platform_profile(platform_name)
    root = repository_root.expanduser().resolve()
    configured = environment.get("ONEFLOW_EXECUTABLE", "").strip()
    configured_candidates: list[Path] = []
    if configured:
        try:
            configured_candidates.append(resolve_host_path(configured, platform_name=platform_name))
        except PathResolutionError:
            pass
    build_candidates = [root / item for item in profile.solver_build_candidates]
    fallback_candidates = [Path(item) for item in profile.solver_system_candidates]
    for variable, relative in profile.solver_installation_candidates:
        directory = environment.get(variable)
        if directory:
            fallback_candidates.append(Path(directory) / Path(relative))
    executable_name = "OneFLOW" + profile.executable_suffixes[0]
    located = _path_lookup(executable_name, environment.get("PATH"), path_lookup)
    if located:
        fallback_candidates.append(Path(located))

    result: list[Path] = []
    seen: set[str] = set()
    for candidate in [*configured_candidates, *build_candidates, *fallback_candidates]:
        resolved = candidate.expanduser().resolve()
        key = os.path.normcase(str(resolved))
        if key in seen:
            continue
        seen.add(key)
        if candidate in configured_candidates or candidate in fallback_candidates:
            if not resolved.is_file():
                continue
        result.append(resolved)
    return result


def default_executable_path(
    repository_root: Path,
    configuration: str = "Debug",
    *,
    environ: Mapping[str, str] | None = None,
    platform_name: str | None = None,
) -> Path:
    """Return the preferred build output, honoring a valid explicit override."""
    environment = os.environ if environ is None else environ
    configured = environment.get("ONEFLOW_EXECUTABLE", "").strip()
    if configured:
        try:
            configured_path = resolve_host_path(configured, platform_name=platform_name)
        except PathResolutionError:
            configured_path = None
        if configured_path is not None and configured_path.is_file():
            return configured_path
    profile = platform_profile(platform_name)
    root = repository_root.expanduser().resolve()
    name = "OneFLOW" + profile.executable_suffixes[0]
    configured_build = root / "build" / "bin" / configuration / name
    single_config = root / "build" / "bin" / name
    for candidate in (configured_build, single_config):
        if candidate.is_file():
            return candidate.resolve()
    return configured_build.resolve() if profile.is_windows else single_config.resolve()


def discover_geometry_executable(
    repository_root: Path,
    environ: Mapping[str, str] | None = None,
    *,
    platform_name: str | None = None,
    path_lookup: Callable[[str, str | None], str | None] | None = None,
) -> Path:
    """Resolve the prebuilt shared OneFLOW_Geometry_CLI; never build implicitly."""
    environment = os.environ if environ is None else environ
    profile = platform_profile(platform_name)
    root = repository_root.expanduser().resolve()
    candidates: list[Path] = []
    configured = environment.get("ONEFLOW_GEOMETRY_EXECUTABLE", "").strip()
    rejected_override: str | None = None
    if configured:
        try:
            candidates.append(resolve_host_path(configured, platform_name=platform_name))
        except PathResolutionError as error:
            rejected_override = str(error)
    for suffix in profile.executable_suffixes:
        name = "OneFLOW_Geometry_CLI" + suffix
        candidates.extend(root / directory / name for directory in profile.geometry_build_directories)
    for suffix in profile.executable_suffixes:
        located = _path_lookup("OneFLOW_Geometry_CLI" + suffix, environment.get("PATH"), path_lookup)
        if located:
            candidates.append(Path(located))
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
        + (("Rejected configured override: " + rejected_override + " ") if rejected_override else "")
        + "Searched:\n" + "\n".join("  - " + item for item in searched)
    )


def discover_gmsh_executable(
    environ: Mapping[str, str] | None = None,
    *,
    platform_name: str | None = None,
    path_lookup: Callable[[str, str | None], str | None] | None = None,
) -> Path | None:
    """Find Gmsh using the same host profile and override/PATH policy as other tools."""
    environment = os.environ if environ is None else environ
    profile = platform_profile(platform_name)
    configured = environment.get("GMSH_EXECUTABLE", "").strip()
    candidates: list[Path] = []
    if configured:
        try:
            candidates.append(resolve_host_path(configured, platform_name=platform_name))
        except PathResolutionError:
            pass
    home = environment.get("GMSH_HOME", "").strip()
    if home:
        try:
            home_path = resolve_host_path(home, platform_name=platform_name)
        except PathResolutionError:
            home_path = None
        if home_path is not None:
            if home_path.is_file():
                candidates.append(home_path)
            else:
                candidates.extend(home_path / name for name in profile.gmsh_executable_names)
    for name in profile.gmsh_executable_names:
        located = _path_lookup(name, environment.get("PATH"), path_lookup)
        if located:
            candidates.append(Path(located))
    candidates.extend(Path(item) for item in profile.gmsh_system_candidates)
    for variable in profile.gmsh_install_root_variables:
        root = environment.get(variable)
        if root:
            for pattern in profile.gmsh_install_globs:
                candidates.extend(sorted(Path(root).glob(pattern)))
    for root in profile.gmsh_legacy_roots:
        root_path = Path(root)
        if root_path.is_dir():
            for pattern in profile.gmsh_install_globs:
                candidates.extend(sorted(root_path.glob(pattern)))
    seen: set[str] = set()
    for candidate in candidates:
        resolved = candidate.expanduser().resolve()
        key = os.path.normcase(str(resolved))
        if key in seen:
            continue
        seen.add(key)
        if resolved.is_file():
            return resolved
    return None
