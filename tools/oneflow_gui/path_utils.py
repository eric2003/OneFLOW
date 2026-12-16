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


class PathSyntaxPolicy:
    """Classify path spellings and validate them against a host convention.

    Classification is host-independent. Validation only checks syntax; it
    does not claim that a foreign filesystem can be emulated on this host.
    """

    @staticmethod
    def classify(path: str | os.PathLike[str]) -> PathStyle:
        value = os.fspath(path)
        windows = PureWindowsPath(value)
        if windows.drive or value.startswith("\\\\") or value.startswith("\\"):
            return PathStyle.WINDOWS
        if PurePosixPath(value).is_absolute():
            return PathStyle.POSIX
        return PathStyle.RELATIVE

    @staticmethod
    def validate_for_platform(
        path: str | os.PathLike[str], *, platform_name: str | None = None
    ) -> PathStyle:
        value = os.fspath(path)
        style = PathSyntaxPolicy.classify(value)
        requested_profile = platform_profile(platform_name)
        if requested_profile.is_windows and style is PathStyle.POSIX:
            raise PathResolutionError("POSIX absolute path is not valid on Windows: " + value)
        if not requested_profile.is_windows and style is PathStyle.WINDOWS:
            raise PathResolutionError("Windows path is not valid on this POSIX host: " + value)
        if (
            requested_profile.is_windows
            and style is PathStyle.WINDOWS
            and not PureWindowsPath(value).is_absolute()
        ):
            raise PathResolutionError("Use a fully qualified Windows drive or UNC path: " + value)
        return style


class HostPathResolver:
    """Resolve validated paths using the actual host filesystem."""

    @staticmethod
    def resolve(
        path: str | os.PathLike[str], *, platform_name: str | None = None,
        base: str | os.PathLike[str] | None = None,
    ) -> Path:
        value = os.fspath(path)
        PathSyntaxPolicy.validate_for_platform(value, platform_name=platform_name)
        requested_profile = platform_profile(platform_name)
        actual_profile = platform_profile(None)
        if platform_name is not None and requested_profile.is_windows != actual_profile.is_windows:
            raise PathResolutionError(
                "Path resolution cannot emulate another operating system's filesystem; "
                "only path-style rejection can be simulated."
            )
        candidate = Path(value).expanduser()
        if base is not None and not candidate.is_absolute():
            base_value = os.fspath(base)
            PathSyntaxPolicy.validate_for_platform(
                base_value, platform_name=platform_name
            )
            candidate = Path(base_value).expanduser() / candidate
        return candidate.resolve()


def classify_path_style(path: str | os.PathLike[str]) -> PathStyle:
    """Compatibility entry point; use PathSyntaxPolicy for new code."""
    return PathSyntaxPolicy.classify(path)


def resolve_host_path(path, *, platform_name=None, base=None) -> Path:
    """Compatibility entry point; use HostPathResolver for new code."""
    return HostPathResolver.resolve(path, platform_name=platform_name, base=base)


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
    "PathSyntaxPolicy",
    "HostPathResolver",
    "classify_path_style",
    "resolve_host_path",
    "is_path_within",
    "normalize_path",
    "paths_equal",
    "relative_path_within",
]
