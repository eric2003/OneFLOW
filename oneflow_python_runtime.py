"""OneFLOW-wide Python runtime bootstrap and external bytecode cache policy."""

from __future__ import annotations

import os
import sys
from pathlib import Path, PureWindowsPath
from typing import Mapping


def bytecode_cache_root(
    *,
    environ: Mapping[str, str] | None = None,
    home: Path | None = None,
    platform_name: str | None = None,
) -> Path:
    """Resolve the shared cache below ONEFLOW_HOME or the user's ~/.oneflow."""
    environment = os.environ if environ is None else environ
    home_path = Path.home() if home is None else Path(home)
    configured_home = environment.get("ONEFLOW_HOME", "").strip()
    if configured_home:
        candidate = Path(configured_home).expanduser()
        windows_host = (platform_name or "").lower() in {"nt", "win32", "windows"}
        absolute = PureWindowsPath(configured_home).is_absolute() if windows_host else candidate.is_absolute()
        base = candidate if absolute else home_path / ".oneflow"
    else:
        base = home_path / ".oneflow"
    return base / "python" / "pycache"


def _is_relative_to(path: Path, parent: Path) -> bool:
    try:
        path.relative_to(parent)
        return True
    except ValueError:
        return False


def configure_python_runtime(
    *,
    environ: Mapping[str, str] | None = None,
    home: Path | None = None,
) -> Path:
    """Set the interpreter cache prefix before importing OneFLOW submodules.

    An explicit PYTHONPYCACHEPREFIX wins. Otherwise bytecode is stored under
    ONEFLOW_HOME/python/pycache, or ~/.oneflow/python/pycache by default.
    Cache roots inside the source checkout are rejected.
    """
    environment = os.environ if environ is None else environ
    explicit = environment.get("PYTHONPYCACHEPREFIX", "").strip()
    if explicit:
        cache_root = Path(explicit).expanduser().resolve()
    else:
        cache_root = bytecode_cache_root(environ=environment, home=home).resolve()

    repository_root = Path(__file__).resolve().parent
    if _is_relative_to(cache_root, repository_root):
        raise RuntimeError(
            "Python bytecode cache must be outside the OneFLOW source tree: "
            + str(cache_root)
        )

    cache_root.mkdir(parents=True, exist_ok=True)
    os.environ["PYTHONPYCACHEPREFIX"] = str(cache_root)
    sys.pycache_prefix = str(cache_root)
    return cache_root


def remove_source_bytecode(cached_path: str | None, source_path: str) -> None:
    """Remove the bootstrap module's own cache, written before its code ran."""
    if not cached_path:
        return
    repository_root = Path(__file__).resolve().parent
    cache_file = Path(cached_path)
    try:
        resolved = cache_file.resolve()
    except OSError:
        return
    if not _is_relative_to(resolved, repository_root):
        return
    try:
        resolved.unlink(missing_ok=True)
        if resolved.parent.name == "__pycache__":
            resolved.parent.rmdir()
    except OSError:
        # A concurrent interpreter may be using the same cache directory.
        pass


# Python compiles this bootstrap before executing it. Remove that one initial
# in-tree cache after the external prefix has been configured by the importer.
remove_source_bytecode(globals().get("__cached__"), __file__)
