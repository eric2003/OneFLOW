#!/usr/bin/env python3
"""Entry point for the independent S-bend Generic Circular Cut route."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/automatic_tetrahedra"))
from run_s_bend_route import main
if __name__ == "__main__":
    raise SystemExit(main("generic_circular_cut"))
