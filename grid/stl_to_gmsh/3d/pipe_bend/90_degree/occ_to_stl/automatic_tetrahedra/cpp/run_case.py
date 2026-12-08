#!/usr/bin/env python3
"""Native C++ OCC geometry producer adapter for the 90-degree pipe bend."""
from __future__ import annotations

import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[8]
SHARED_RUNNER_DIRECTORY = (
    REPOSITORY_ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/automatic_tetrahedra"
)
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))
if str(SHARED_RUNNER_DIRECTORY) not in sys.path:
    sys.path.insert(0, str(SHARED_RUNNER_DIRECTORY))

from run_pipe_bend_route import main  # noqa: E402


if __name__ == "__main__":
    raise SystemExit(main("occ_to_stl", use_cpp_geometry=True))
