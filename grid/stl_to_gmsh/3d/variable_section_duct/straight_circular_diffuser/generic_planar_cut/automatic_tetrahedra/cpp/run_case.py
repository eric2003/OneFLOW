#!/usr/bin/env python3
"""Native C++ adapter for the Variable-Section Pipe generic planar cut route."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[8]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from grid.stl_to_gmsh.run_variable_section_pipe_cpp_case import main

if __name__ == "__main__":
    raise SystemExit(main("generic_planar_cut", use_native_cpp_mesher=True, implementation_mode="CPP"))
