"""Small host-platform profiles shared by runtime capability services."""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Mapping


def platform_key(system_platform: str, os_name: str) -> str:
    """Normalize interpreter platform identifiers without guessing unknown OSes."""
    value = system_platform.lower()
    if value == "darwin":
        return "darwin"
    if value.startswith("linux"):
        return "linux"
    if os_name.lower() == "nt":
        return "windows"
    return value


def current_platform_key() -> str:
    """Return the normalized platform key for the current Python process."""
    return platform_key(sys.platform, os.name)


def normalize_platform_key(platform_name: str | None = None) -> str:
    """Normalize an injected platform name without consulting the host OS."""
    if platform_name is None:
        return current_platform_key()
    value = platform_name.lower()
    if value in {"nt", "win32", "windows"}:
        return "windows"
    if value == "darwin":
        return "darwin"
    if value.startswith("linux"):
        return "linux"
    if value in {"posix", "unix"}:
        return "posix"
    return value


@dataclass(frozen=True, slots=True)
class PlatformProfile:
    """Data describing host conventions; business services consume this profile."""

    key: str
    executable_suffixes: tuple[str, ...]
    solver_build_candidates: tuple[str, ...]
    solver_installation_candidates: tuple[tuple[str, str], ...]
    solver_system_candidates: tuple[str, ...]
    geometry_build_directories: tuple[str, ...]
    gmsh_executable_names: tuple[str, ...]
    gmsh_system_candidates: tuple[str, ...]
    gmsh_install_root_variables: tuple[str, ...] = ()
    gmsh_install_globs: tuple[str, ...] = ()
    gmsh_legacy_roots: tuple[str, ...] = ()
    bytecode_cache_environment: str | None = None
    bytecode_cache_home_fallback: str = ".cache"
    bytecode_cache_suffix: str = "oneflow/pycache"
    bytecode_cache_environment_requires_absolute: bool = False

    @property
    def is_windows(self) -> bool:
        return self.key == "windows"


_WINDOWS_PROFILE = PlatformProfile(
    key="windows",
    executable_suffixes=(".exe", ""),
    solver_build_candidates=(
        "build/bin/Debug/OneFLOW.exe",
        "build/bin/Release/OneFLOW.exe",
    ),
    solver_installation_candidates=(
        ("ProgramFiles", "OneFLOW/bin/OneFLOW.exe"),
        ("ProgramFiles(x86)", "OneFLOW/bin/OneFLOW.exe"),
        ("LOCALAPPDATA", "Programs/OneFLOW/bin/OneFLOW.exe"),
    ),
    solver_system_candidates=(),
    geometry_build_directories=(
        "build/bin/Debug", "build/bin/Release", "build/bin/RelWithDebInfo",
        "build/bin/MinSizeRel", "build/bin", "build/Debug", "build/Release",
        "build", "bin",
    ),
    gmsh_executable_names=("gmsh.exe", "gmsh"),
    gmsh_system_candidates=(),
    gmsh_install_root_variables=("ProgramFiles", "ProgramFiles(x86)", "LOCALAPPDATA"),
    gmsh_install_globs=("Gmsh*/gmsh.exe", "Gmsh*/gmsh.EXE", "gmsh*/gmsh.exe", "gmsh*/gmsh.EXE"),
    gmsh_legacy_roots=("C:/software",),
    bytecode_cache_environment="LOCALAPPDATA",
    bytecode_cache_home_fallback="AppData/Local",
    bytecode_cache_suffix="OneFLOW/pycache",
)

_POSIX_PROFILE = PlatformProfile(
    key="posix",
    executable_suffixes=("",),
    solver_build_candidates=(
        "build/bin/OneFLOW",
        "build/bin/Debug/OneFLOW",
        "build/bin/Release/OneFLOW",
    ),
    solver_installation_candidates=(),
    solver_system_candidates=("/usr/local/bin/OneFLOW", "/usr/bin/OneFLOW"),
    geometry_build_directories=_WINDOWS_PROFILE.geometry_build_directories,
    gmsh_executable_names=("gmsh", "gmsh.exe"),
    gmsh_system_candidates=("/usr/local/bin/gmsh", "/usr/bin/gmsh"),
    bytecode_cache_environment="XDG_CACHE_HOME",
    bytecode_cache_home_fallback=".cache",
    bytecode_cache_suffix="oneflow/pycache",
    bytecode_cache_environment_requires_absolute=True,
)

_LINUX_PROFILE = replace(_POSIX_PROFILE, key="linux")
_DARWIN_PROFILE = replace(
    _POSIX_PROFILE,
    key="darwin",
    bytecode_cache_environment=None,
    bytecode_cache_home_fallback="Library/Caches",
    bytecode_cache_suffix="OneFLOW/pycache",
    bytecode_cache_environment_requires_absolute=False,
)


def platform_profile(platform_name: str | None = None) -> PlatformProfile:
    """Return the immutable profile for a host or explicitly simulated platform."""
    key = normalize_platform_key(platform_name)
    if key == "windows":
        return _WINDOWS_PROFILE
    if key == "linux":
        return _LINUX_PROFILE
    if key == "darwin":
        return _DARWIN_PROFILE
    if key == "posix":
        return _POSIX_PROFILE
    raise ValueError("Unsupported host platform profile: " + key)


def bytecode_cache_root(
    *,
    environ: Mapping[str, str] | None = None,
    home: Path | None = None,
    platform_name: str | None = None,
) -> Path:
    """Resolve the shared cache below ONEFLOW_HOME or ~/.oneflow on every OS."""
    environment = os.environ if environ is None else environ
    home_path = Path.home() if home is None else Path(home)
    profile = platform_profile(platform_name)  # Preserve fail-closed platform validation.
    configured = environment.get("ONEFLOW_HOME", "").strip()
    if configured:
        candidate = Path(configured).expanduser()
        if profile.is_windows:
            from pathlib import PureWindowsPath
            is_absolute = PureWindowsPath(configured).is_absolute()
        else:
            is_absolute = candidate.is_absolute()
        base = candidate if is_absolute else home_path / ".oneflow"
    else:
        base = home_path / ".oneflow"
    return base / "python" / "pycache"
