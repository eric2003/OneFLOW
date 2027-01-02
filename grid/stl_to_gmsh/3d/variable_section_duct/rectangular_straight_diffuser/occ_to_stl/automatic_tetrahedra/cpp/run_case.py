#!/usr/bin/env python3
"""Native C++ adapter for the OCC to STL Straight Rectangular Diffuser route."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[8]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from grid.stl_to_gmsh.run_rectangular_diffuser_cpp_case import main

if __name__ == "__main__":
    raise SystemExit(main("occ_to_stl", native_cpp_volume_mesh=True, implementation_mode="CPP"))
