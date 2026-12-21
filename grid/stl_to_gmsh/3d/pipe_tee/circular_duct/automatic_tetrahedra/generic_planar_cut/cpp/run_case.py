#!/usr/bin/env python3
"""Native C++ adapter for the circular-duct T-junction generic_planar_cut route."""
from __future__ import annotations

import sys
from pathlib import Path

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[8]
AUTO = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra"
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(AUTO) not in sys.path:
    sys.path.insert(0, str(AUTO))

from run_native_cpp_route import main

if __name__ == "__main__":
    raise SystemExit(main("generic_planar_cut"))
