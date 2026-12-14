"""Cross-platform filesystem path normalization and comparison helpers."""

from __future__ import annotations

import os
from enum import Enum
from pathlib import Path, PurePosixPath, PureWindowsPath

from tools.oneflow_gui.runtime_platform import platform_profile


class PathStyle(str, Enum):
    RELATIVE = "relative"
    POSIX = "posix"
    WINDOWS = "windows"


class PathResolutionError(ValueError):
    """Configured path syntax is incompatible with the current host."""


def classify_path_style(path: str | os.PathLike[str]) -> PathStyle:
    value = os.fspath(path)
    windows = PureWindowsPath(value)
    if windows.drive or value.startswith("\\\\") or value.startswith("\\"):
        return PathStyle.WINDOWS
    if PurePosixPath(value).is_absolute():
        return PathStyle.POSIX
    return PathStyle.RELATIVE


def resolve_host_path(path, *, platform_name=None, base=None) -> Path:
    value = os.fspath(path)
    style = classify_path_style(value)
    requested_profile = platform_profile(platform_name)
    actual_profile = platform_profile(None)
    is_windows = requested_profile.is_windows
    if is_windows and style is PathStyle.POSIX:
        raise PathResolutionError("POSIX absolute path is not valid on Windows: " + value)
    if not is_windows and style is PathStyle.WINDOWS:
        raise PathResolutionError("Windows path is not valid on this POSIX host: " + value)
    if is_windows and style is PathStyle.WINDOWS and not PureWindowsPath(value).is_absolute():
        raise PathResolutionError("Use a fully qualified Windows drive or UNC path: " + value)
    if platform_name is not None and requested_profile.is_windows != actual_profile.is_windows:
        raise PathResolutionError(
            "Path resolution cannot emulate another operating system's filesystem; "
            "only path-style rejection can be simulated."
        )
    candidate = Path(value).expanduser()
    if base is not None and not candidate.is_absolute():
        candidate = Path(base) / candidate
    return candidate.resolve()


def normalize_path(path: Path | str) -> Path:
    """Return an expanded, absolute path with existing symlinks resolved.

    Non-strict resolution also supports paths whose leaf or parent directories
    have not been created yet.
    """
    return Path(path).expanduser().resolve()


def _existing_ancestor(path: Path) -> tuple[Path, tuple[str, ...]]:
    """Split a normalized path into its nearest existing ancestor and suffix."""
    current = path
    suffix: list[str] = []
    while not current.exists():
        parent = current.parent
        if parent == current:
            break
        suffix.append(current.name)
        current = parent
    return current, tuple(reversed(suffix))


def _same_file(left: Path, right: Path) -> bool:
    try:
        return os.path.samefile(left, right)
    except (OSError, ValueError, TypeError):
        return False


def paths_equal(left: Path | str, right: Path | str) -> bool:
    """Return whether two path spellings identify the same filesystem path.

    Existing paths are compared by filesystem identity first. For missing
    descendants, the nearest existing ancestors are compared by identity and
    the remaining path components are compared with platform-aware casing.
    This also handles Windows 8.3 aliases when the final target does not exist.
    """
    left_path = normalize_path(left)
    right_path = normalize_path(right)

    if _same_file(left_path, right_path):
        return True
    if left_path.exists() and right_path.exists():
        # Do not case-fold two distinct existing entries: Windows can enable
        # case-sensitive behavior for individual directories.
        return os.fspath(left_path) == os.fspath(right_path)

    left_ancestor, left_suffix = _existing_ancestor(left_path)
    right_ancestor, right_suffix = _existing_ancestor(right_path)
    if _same_file(left_ancestor, right_ancestor):
        left_parts = tuple(os.path.normcase(part) for part in left_suffix)
        right_parts = tuple(os.path.normcase(part) for part in right_suffix)
        if left_parts == right_parts:
            return True

    left_key = os.path.normcase(os.path.normpath(os.fspath(left_path)))
    right_key = os.path.normcase(os.path.normpath(os.fspath(right_path)))
    return left_key == right_key


def relative_path_within(path: Path | str, root: Path | str) -> Path:
    """Return path relative to root, accounting for filesystem path aliases.

    Raises ValueError when path is outside root. Unlike Path.relative_to,
    this also handles Windows short-path spellings for an existing ancestor.
    """
    candidate = normalize_path(path)
    boundary = normalize_path(root)
    current = candidate
    suffix: list[str] = []
    while not paths_equal(current, boundary):
        parent = current.parent
        if parent == current:
            raise ValueError(f"Path is outside the requested root: {candidate}")
        suffix.append(current.name)
        current = parent
    return Path(*reversed(suffix)) if suffix else Path(".")


def is_path_within(path: Path | str, root: Path | str) -> bool:
    """Return whether path is equal to or below root."""
    try:
        relative_path_within(path, root)
    except ValueError:
        return False
    return True


__all__ = [
    "PathResolutionError",
    "PathStyle",
    "classify_path_style",
    "resolve_host_path",
    "is_path_within",
    "normalize_path",
    "paths_equal",
    "relative_path_within",
]
