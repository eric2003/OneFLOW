#!/usr/bin/env python3
"""Compatibility entry point for the shared circular T-junction OCC-to-STL route."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[6]
AUTO = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(AUTO) not in sys.path:
    sys.path.insert(0, str(AUTO))

from run_circular_tee_occ_case import OPERATING_MODES, run_case as _run_case


def run_case(
    case_directory: Path,
    gmsh: str,
    mesh_size: float = 0.75,
    operating_mode: str = "main_left_branch_inlets",
    meshing_route: str = "stl",
) -> Path:
    if meshing_route != "stl":
        raise ValueError("The OCC-to-STL compatibility entry point only supports the 'stl' route.")
    return _run_case(case_directory, gmsh, mesh_size, operating_mode, "stl")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.75)
    parser.add_argument(
        "--operating-mode", choices=tuple(OPERATING_MODES),
        default="main_left_branch_inlets",
    )
    args = parser.parse_args()
    try:
        mesh = run_case(args.case_directory, args.gmsh, args.mesh_size, args.operating_mode)
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(2, f"Circular OCC-to-STL T-junction Case failed: {error}\n")
    print(f"PASS: generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
