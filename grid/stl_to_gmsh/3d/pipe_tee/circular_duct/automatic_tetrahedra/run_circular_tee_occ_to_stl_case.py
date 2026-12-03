#!/usr/bin/env python3
"""Run the circular comparison OCC-to-STL T-junction volume-meshing route."""
from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

from run_circular_tee_occ_case import OPERATING_MODES, run_case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.75)
    parser.add_argument("--operating-mode", choices=tuple(OPERATING_MODES), default="main_left_branch_inlets")
    args = parser.parse_args()
    try:
        mesh = run_case(args.case_directory, args.gmsh, args.mesh_size,
                        args.operating_mode, "stl")
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"Circular OCC-to-STL T-junction Case failed: {error}\n")
    print(f"PASS: generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
