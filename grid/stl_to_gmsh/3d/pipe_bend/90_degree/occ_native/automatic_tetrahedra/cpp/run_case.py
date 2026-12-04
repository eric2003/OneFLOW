#!/usr/bin/env python3
"""Native C++ OCC geometry producer adapter for the 90-degree pipe bend."""
from __future__ import annotations

import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[9]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

from grid.stl_to_gmsh.3d.pipe_bend.90_degree.automatic_tetrahedra.run_pipe_bend_route import main


if __name__ == "__main__":
    raise SystemExit(main("occ_native", use_cpp_geometry=True))
