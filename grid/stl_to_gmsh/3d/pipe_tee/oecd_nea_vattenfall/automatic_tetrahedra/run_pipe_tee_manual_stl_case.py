#!/usr/bin/env python3
"""Temporary OCC-to-STL alias for the OECD/NEA-Vattenfall T-junction Manual STL route.

This alias is intentionally limited to this difficult benchmark geometry. It
keeps the Manual STL workbench choice available while reusing the already
validated OCC surface export and generic STL volume-meshing path. Other Manual
STL cases continue to use their own implementations.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[6]
PARENT = Path(__file__).resolve().parent
for search_path in (ROOT, PARENT):
    if str(search_path) not in sys.path:
        sys.path.insert(0, str(search_path))

from run_pipe_tee_case import run_case as _run_python_case

OPERATING_MODES = ("main_left_branch_inlets", "main_inlets", "branch_inlet")


def run_case(
    case_directory: Path,
    gmsh: str,
    volume_mesh_size: float = 0.05,
    operating_mode: str = "main_left_branch_inlets",
    source_surface_mesh_size: float = 0.03,
) -> Path:
    """Run the Python OCC-to-STL reference route for this Manual STL alias."""
    return _run_python_case(
        case_directory,
        gmsh=gmsh,
        volume_mesh_size=volume_mesh_size,
        source_surface_mesh_size=source_surface_mesh_size,
        operating_mode=operating_mode,
        meshing_route="stl",
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--volume-mesh-size", type=float, default=0.05)
    parser.add_argument("--source-surface-mesh-size", type=float, default=0.03)
    parser.add_argument(
        "--operating-mode",
        choices=tuple(OPERATING_MODES),
        default="main_left_branch_inlets",
    )
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory,
            args.gmsh,
            volume_mesh_size=args.volume_mesh_size,
            operating_mode=args.operating_mode,
            source_surface_mesh_size=args.source_surface_mesh_size,
        )
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(2, f"Manual STL alias Case failed: {error}\n")
    print(f"PASS: generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
