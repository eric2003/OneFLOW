#!/usr/bin/env python3
"""Run the native C++ T-junction producer through the generic STL mesher."""
from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

from run_pipe_tee_cpp_case import run_case


def main(route: str = "occ_to_stl") -> int:
    if route not in {"occ_to_stl", "manual_stl"}:
        raise ValueError(f"Unsupported native C++ STL route: {route}")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--volume-mesh-size", type=float, default=0.05)
    parser.add_argument("--source-surface-mesh-size", type=float, default=0.03)
    parser.add_argument(
        "--operating-mode",
        choices=("main_left_branch_inlets", "main_inlets", "branch_inlet"),
        default="main_left_branch_inlets",
    )
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory,
            gmsh=args.gmsh,
            volume_mesh_size=args.volume_mesh_size,
            source_surface_mesh_size=args.source_surface_mesh_size,
            operating_mode=args.operating_mode,
            meshing_route="stl",
            implementation_id=f"oecd_nea_vattenfall.{route}",
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        parser.exit(2, f"Native C++ T-junction STL Case failed: {error}\n")
    print(f"PASS: native C++ STL-derived T-junction mesh generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
