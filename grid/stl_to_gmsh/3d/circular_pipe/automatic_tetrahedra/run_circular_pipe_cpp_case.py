#!/usr/bin/env python3
"""Generate and mesh a straight circular pipe using the shared native CLI."""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BEND_RUNNER = (
    HERE.parents[1] / "pipe_bend" / "90_degree" / "automatic_tetrahedra"
    / "run_pipe_bend_cpp_case.py"
)
sys.path.insert(0, str(BEND_RUNNER.parent))
from run_pipe_bend_cpp_case import run_case, discover_geometry_executable  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.20)
    parser.add_argument("--executable", type=Path)
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory,
            gmsh=args.gmsh,
            mesh_size=args.mesh_size,
            executable=args.executable or discover_geometry_executable(),
            geometry="circular-pipe",
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"Circular-pipe Case failed: {error}\n")
    print(f"PASS: native C++ circular-pipe Case generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
