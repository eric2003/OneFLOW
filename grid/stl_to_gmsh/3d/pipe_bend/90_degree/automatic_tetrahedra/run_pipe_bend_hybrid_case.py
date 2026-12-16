#!/usr/bin/env python3
"""Backward-compatible entry point for the shared native pipe-geometry runner."""
from __future__ import annotations

import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[6]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

from grid.stl_to_gmsh.run_pipe_geometry_hybrid_case import (  # noqa: E402
    discover_geometry_executable,
    main,
    run_case,
)

__all__ = ["discover_geometry_executable", "run_case"]


if __name__ == "__main__":
    raise SystemExit(main())
