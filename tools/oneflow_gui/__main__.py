"""Launch the OneFLOW desktop application as a Python module."""

from __future__ import annotations

from pathlib import Path
from typing import Mapping

from .runtime_platform import bytecode_cache_root
from oneflow_python_runtime import configure_python_runtime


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
    """Apply the repository-wide Python runtime/cache contract."""
    configure_python_runtime()


if __name__ == "__main__":
    _configure_bytecode_cache()
    from .main_window import run_desktop_app

    raise SystemExit(run_desktop_app())
