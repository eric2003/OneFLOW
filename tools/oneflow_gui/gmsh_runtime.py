"""Shared Gmsh version and availability contract for runtime consumers."""

from __future__ import annotations

import re
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Mapping

from .executable_discovery import discover_gmsh_executable

REQUIRED_GMSH_VERSION = "4.15.2"


@dataclass(frozen=True, slots=True)
class GmshProbe:
    """Verified Gmsh runtime evidence."""

    status: str
    path: Path | None = None
    # Canonical machine-readable version: numeric major.minor.patch only.
    version: str | None = None
    detail: str | None = None


def _reported_version(output: str) -> str | None:
    match = re.search(r"(?<![0-9])([0-9]+\.[0-9]+\.[0-9]+)(?![0-9])", output)
    return match.group(1) if match else None


def probe_gmsh(
    *,
    environ: Mapping[str, str] | None = None,
    platform_name: str | None = None,
    discoverer: Callable[..., Path | None] = discover_gmsh_executable,
    process_runner: Callable[..., subprocess.CompletedProcess] = subprocess.run,
    timeout: float = 5.0,
    required_version: str = REQUIRED_GMSH_VERSION,
) -> GmshProbe:
    """Discover and execute Gmsh; distinguish absence from a broken installation."""
    try:
        path = discoverer(environ, platform_name=platform_name)
    except (OSError, RuntimeError, ValueError) as error:
        return GmshProbe("FAIL", detail=f"Gmsh discovery failed: {error}")
    if path is None:
        return GmshProbe("UNAVAILABLE", detail="Gmsh executable was not discovered.")

    executable = Path(path).expanduser().resolve()
    if not executable.is_file():
        return GmshProbe("FAIL", path=executable, detail="Discovered Gmsh executable does not exist.")
    try:
        result = process_runner(
            [str(executable), "-version"],
            cwd=executable.parent,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=timeout,
            check=False,
        )
    except (OSError, subprocess.SubprocessError) as error:
        return GmshProbe("FAIL", path=executable, detail=f"Gmsh probe could not run: {error}")

    output = "\n".join(part for part in (result.stdout, result.stderr) if part).strip()
    if result.returncode != 0:
        return GmshProbe(
            "FAIL", path=executable,
            detail=f"Gmsh version probe exited with code {result.returncode}: {output}",
        )
    version = _reported_version(output)
    if version != required_version:
        return GmshProbe(
            "FAIL", path=executable, version=version,
            detail=f"Gmsh version mismatch: expected {required_version}, got {version or 'unrecognized output'}.",
        )
    return GmshProbe("AVAILABLE", path=executable, version=version)


__all__ = ["GmshProbe", "REQUIRED_GMSH_VERSION", "probe_gmsh"]
