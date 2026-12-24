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
    """Compare containment by filesystem identity, including Windows 8.3 aliases."""
    current = path.resolve()
    boundary = parent.resolve()
    while True:
        try:
            if os.path.samefile(current, boundary):
                return True
        except (OSError, ValueError, TypeError):
            pass
        next_parent = current.parent
        if next_parent == current:
            return False
        current = next_parent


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
