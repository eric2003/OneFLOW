#!/usr/bin/env python3
"""Python occ_native route for the circular-duct T-junction."""
from pathlib import Path
import sys
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[7]
PARENT = Path(__file__).resolve().parents[1]
GEOMETRY = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/geometry/python"
for entry in (ROOT, PARENT, GEOMETRY):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))
from run_routes import DEFAULT_MESH_SIZE, main as _main, run_route

ROUTE = "occ_native"

def run_case(case_directory: Path, gmsh: str, mesh_size: float = DEFAULT_MESH_SIZE,
             operating_mode: str = "main_left_branch_inlets"):
    return run_route(ROUTE, case_directory, gmsh, mesh_size, operating_mode)

if __name__ == "__main__":
    raise SystemExit(_main(ROUTE))
