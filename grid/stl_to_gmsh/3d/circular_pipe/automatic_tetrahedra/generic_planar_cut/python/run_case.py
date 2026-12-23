#!/usr/bin/env python3
"""Python reference entry point for circular_pipe generic_planar_cut."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[8]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from grid.stl_to_gmsh.3d.circular_pipe.automatic_tetrahedra.run_circular_pipe_python_route import main
if __name__ == "__main__":
    raise SystemExit(main("generic_planar_cut"))
