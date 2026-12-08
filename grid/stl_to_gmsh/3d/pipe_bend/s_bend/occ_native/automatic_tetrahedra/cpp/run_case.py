#!/usr/bin/env python3
"""Native C++ adapter for the S-bend occ_native route."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[8]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
ROUTE_ROOT = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/automatic_tetrahedra"
if str(ROUTE_ROOT) not in sys.path:
    sys.path.insert(0, str(ROUTE_ROOT))

from run_s_bend_route import main

if __name__ == "__main__":
    raise SystemExit(main("occ_native", use_cpp_geometry=True))
