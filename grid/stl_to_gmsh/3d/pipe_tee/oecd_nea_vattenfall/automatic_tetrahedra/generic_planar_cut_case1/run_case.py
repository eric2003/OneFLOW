#!/usr/bin/env python3
"""Python-only OECD T-junction case cutting exactly on source STL terminal faces."""
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

ROUTE_RUNNER = (
    Path(__file__).resolve().parents[1]
    / "generic_planar_cut"
    / "run_case.py"
)
SPEC = importlib.util.spec_from_file_location(
    "oecd_generic_planar_cut_source_terminal_faces", ROUTE_RUNNER,
)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError(f"Cannot load Generic Planar Cut runner: {ROUTE_RUNNER}")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def run_case(
    case_directory: Path,
    gmsh: str,
    mesh_size: float = MODULE.DEFAULT_MESH_SIZE,
    operating_mode: str = "main_left_branch_inlets",
    source_mesh_size: float = MODULE.DEFAULT_SOURCE_MESH_SIZE,
) -> Path:
    return MODULE.run_case(
        case_directory,
        gmsh=gmsh,
        mesh_size=mesh_size,
        operating_mode=operating_mode,
        source_mesh_size=source_mesh_size,
        cut_plane_position_mode="source_terminal_faces",
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=MODULE.DEFAULT_MESH_SIZE)
    parser.add_argument(
        "--source-mesh-size", type=float, default=MODULE.DEFAULT_SOURCE_MESH_SIZE,
    )
    parser.add_argument(
        "--operating-mode", choices=tuple(MODULE.OPERATING_MODES),
        default="main_left_branch_inlets",
    )
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory,
            args.gmsh,
            args.mesh_size,
            args.operating_mode,
            args.source_mesh_size,
        )
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(2, f"OECD/NEA-Vattenfall Generic Planar Cut case1 failed: {error}\n")
    print(f"PASS: source-terminal-face Generic Planar Cut mesh validated: {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
