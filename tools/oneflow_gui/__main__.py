"""Launch the OneFLOW desktop application as a Python module."""

from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import Mapping

from .runtime_platform import bytecode_cache_root


def _bytecode_cache_root(
    *,
    platform: str | None = None,
    environ: Mapping[str, str] | None = None,
    home: Path | None = None,
) -> Path:
    """Return the platform-standard cache location through the shared profile."""
    return bytecode_cache_root(
        platform_name=platform, environ=environ, home=home
    )


def _configure_bytecode_cache() -> None:
    """Keep Python bytecode caches outside the source tree."""
    configured = os.environ.get("PYTHONPYCACHEPREFIX")
    cache_root = (
        Path(configured).expanduser()
        if configured
        else _bytecode_cache_root()
    ).resolve()
    cache_root.mkdir(parents=True, exist_ok=True)
    os.environ["PYTHONPYCACHEPREFIX"] = str(cache_root)
    sys.pycache_prefix = str(cache_root)


if __name__ == "__main__":
    _configure_bytecode_cache()
    from .main_window import run_desktop_app

    raise SystemExit(run_desktop_app())
