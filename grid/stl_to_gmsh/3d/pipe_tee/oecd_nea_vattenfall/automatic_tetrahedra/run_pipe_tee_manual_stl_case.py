#!/usr/bin/env python3
"""Generate the circular T-junction from an independent manual STL surface."""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from grid.stl_to_gmsh.pipe_tee_circular_manual import OPERATING_MODES, generate_surface


def run_case(case_directory: Path, gmsh: str, mesh_size: float = 0.05,
             operating_mode: str = "main_left_branch_inlets") -> Path:
    executable = shutil.which(gmsh) or gmsh
    surface = generate_surface(case_directory, mesh_size, operating_mode)
    output = Path(case_directory).expanduser().resolve() / "results" / "pipe_tee_oecd_nea_vattenfall.msh"
    output.parent.mkdir(parents=True, exist_ok=True)
    # This route starts from an explicitly faceted marching-tetrahedra
    # surface. Keep that validated boundary triangulation intact and let Gmsh
    # build the volume mesh from it; CAD-style CreateGeometry reparameterization
    # can introduce overlapping facets on this sharp, non-analytic junction.
    result = generate_volume_mesh(
        surface["stl"], output, executable, mesh_size, mesh_size,
        region_surface_topology="preserve",
    )
    if result.get("validated") is not True:
        raise RuntimeError("Manual circular T-junction STL volume meshing failed.")
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.05)
    parser.add_argument("--operating-mode", choices=tuple(OPERATING_MODES), default="main_left_branch_inlets")
    args = parser.parse_args()
    try:
        mesh = run_case(args.case_directory, args.gmsh, args.mesh_size, args.operating_mode)
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(2, f"Manual circular T-junction Case failed: {error}\n")
    print(f"PASS: generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
