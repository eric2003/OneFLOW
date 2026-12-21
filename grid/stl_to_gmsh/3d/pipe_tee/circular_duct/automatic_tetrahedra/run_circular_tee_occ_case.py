#!/usr/bin/env python3
"""Compatibility entry point for circular T-junction OCC Native and OCC-to-STL routes."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[6]
AUTO = Path(__file__).resolve().parent
GEOMETRY = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/geometry/python"
for entry in (ROOT, AUTO, GEOMETRY):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from circular_tee_occ import OPERATING_MODES
from run_routes import run_route


def run_case(
    case_directory: Path,
    gmsh: str,
    mesh_size: float = 0.75,
    operating_mode: str = "main_left_branch_inlets",
    meshing_route: str = "direct_occ",
) -> Path:
    routes = {"direct_occ": "occ_native", "stl": "occ_to_stl"}
    if meshing_route not in routes:
        raise ValueError(f"Unsupported OCC T-junction route: {meshing_route}")
    return run_route(routes[meshing_route], case_directory, gmsh, mesh_size, operating_mode)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.75)
    parser.add_argument(
        "--operating-mode", choices=tuple(OPERATING_MODES),
        default="main_left_branch_inlets",
    )
    parser.add_argument("--meshing-route", choices=("direct_occ", "stl"), default="direct_occ")
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory, args.gmsh, args.mesh_size,
            args.operating_mode, args.meshing_route,
        )
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(2, f"Circular OCC T-junction Case failed: {error}\n")
    print(f"PASS: generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
