#!/usr/bin/env python3
"""Generate the same-scale circular comparison T-junction from an independent manual STL surface."""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
sys.path.insert(0, str(ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/geometry/python"))
from grid.stl_to_gmsh.pipe_tee_square_occ import OPERATING_MODES
from generate_circular_tee_manual import generate_surface


def run_case(case_directory: Path, gmsh: str, mesh_size: float = 0.75,
             operating_mode: str = "main_left_branch_inlets") -> Path:
    executable = shutil.which(gmsh) or gmsh
    surface = generate_surface(case_directory, 0.08, operating_mode)
    output = Path(case_directory).expanduser().resolve() / "results" / "circular_tee.msh"
    output.parent.mkdir(parents=True, exist_ok=True)
    result = generate_volume_mesh(surface["stl"], output, executable, mesh_size, mesh_size)
    if result.get("validated") is not True:
        raise RuntimeError("Manual circular comparison T-junction STL volume meshing failed.")
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.75)
    parser.add_argument("--operating-mode", choices=tuple(OPERATING_MODES), default="main_left_branch_inlets")
    args = parser.parse_args()
    try:
        mesh = run_case(args.case_directory, args.gmsh, args.mesh_size, args.operating_mode)
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(2, f"Manual circular comparison T-junction Case failed: {error}\n")
    print(f"PASS: generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
