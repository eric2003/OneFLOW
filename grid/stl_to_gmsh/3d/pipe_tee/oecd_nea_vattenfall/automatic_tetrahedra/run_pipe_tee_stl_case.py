#!/usr/bin/env python3
"""Run the Python T-junction geometry producer through the generic STL mesher."""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

from run_pipe_tee_case import OPERATING_MODES, run_case


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--volume-mesh-size", type=float, default=0.05)
    parser.add_argument("--source-surface-mesh-size", type=float, default=0.03)
    parser.add_argument("--msh-version", choices=("2.2", "4.1"), default="4.1",
                        help="source surface mesh format; default is MSH 4.1; MSH 2.2 is an explicit backup compatibility mode only")
    parser.add_argument(
        "--operating-mode",
        choices=tuple(OPERATING_MODES),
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
            msh_version=args.msh_version,
        )
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"Python T-junction STL Case failed: {error}\n")
    print(f"PASS: Python STL-derived T-junction mesh generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
