#!/usr/bin/env python3
"""Native C++ implementation adapter for the manual_stl rectangular duct route."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[8]
ROUTE_ROOT = ROOT / "grid/stl_to_gmsh/3d/straight_duct/rectangular_duct"
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROUTE_ROOT) not in sys.path:
    sys.path.insert(0, str(ROUTE_ROOT))

from run_case import main

if __name__ == "__main__":
    raise SystemExit(main("manual_stl", use_cpp_geometry=True, use_native_cpp_mesher=True))
