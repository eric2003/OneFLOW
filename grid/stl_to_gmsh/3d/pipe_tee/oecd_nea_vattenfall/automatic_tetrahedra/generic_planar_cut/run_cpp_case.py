#!/usr/bin/env python3
"""Native C++ source generation plus the shared three-port generic cutter."""
from __future__ import annotations

import argparse
import math
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[7]
PARENT = Path(__file__).resolve().parents[1]
ROUTE_DIR = Path(__file__).resolve().parent
for item in (ROOT, PARENT, ROUTE_DIR):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
from run_pipe_tee_cpp_case import EXTRACTOR
from run_case import (
    DEFAULT_VOLUME_MESH_SIZE, DEFAULT_SOURCE_SURFACE_MESH_SIZE,
    CUT_INSET_DIAMETER_FACTOR, run_case as run_generic_planar_cut,
)


def run_case(
    case_directory: Path,
    *,
    gmsh: str,
    volume_mesh_size: float = DEFAULT_VOLUME_MESH_SIZE,
    source_surface_mesh_size: float = DEFAULT_SOURCE_SURFACE_MESH_SIZE,
    cut_inset_diameter_factor: float = CUT_INSET_DIAMETER_FACTOR,
    operating_mode: str = "main_left_branch_inlets",
    executable: Path | None = None,
) -> Path:
    case_root = Path(case_directory).expanduser().resolve()
    if case_root == ROOT or ROOT in case_root.parents:
        raise ValueError("Generated T-junction assets must stay outside the OneFLOW source tree.")
    if operating_mode not in {"main_left_branch_inlets", "main_inlets", "branch_inlet"}:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    if (not math.isfinite(volume_mesh_size) or volume_mesh_size <= 0.0
            or not math.isfinite(source_surface_mesh_size) or source_surface_mesh_size <= 0.0):
        raise ValueError("source_surface_mesh_size and volume_mesh_size must be positive and finite")
    if not math.isfinite(cut_inset_diameter_factor) or cut_inset_diameter_factor < 0.0:
        raise ValueError("cut_inset_diameter_factor must be finite and non-negative")
    gmsh_executable = shutil.which(gmsh) or (
        str(Path(gmsh).expanduser().resolve())
        if Path(gmsh).expanduser().is_file() else None
    )
    if not gmsh_executable:
        raise FileNotFoundError(f"Gmsh executable was not found: {gmsh}")

    geometry_cli = (executable or discover_geometry_executable()).expanduser().resolve()
    if not geometry_cli.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI executable does not exist: {geometry_cli}")

    input_dir = case_root / "input"
    input_dir.mkdir(parents=True, exist_ok=True)
    source_stl = input_dir / "oecd_nea_vattenfall_generic_source.stl"
    benchmark_path = PARENT / "benchmark.json"
    import json
    geometry = json.loads(benchmark_path.read_text(encoding="utf-8"))["geometry"]
    command = [
        str(geometry_cli), "oecd-nea-vattenfall-tee",
        "--output", str(source_stl),
        "--gmsh", gmsh_executable,
        "--python", sys.executable,
        "--extractor", str(EXTRACTOR),
        "--mesh-size", str(source_surface_mesh_size),
        "--main-diameter", str(geometry["main_pipe"]["inner_diameter"]),
        "--branch-diameter", str(geometry["branch_pipe"]["inner_diameter"]),
        "--main-inlet-length", str(geometry["main_pipe"]["inlet_length"]),
        "--main-outlet-length", str(geometry["main_pipe"]["outlet_length"]),
        "--branch-inlet-length", str(geometry["branch_pipe"]["inlet_length"]),
        "--operating-mode", operating_mode,
    ]
    subprocess.run(command, cwd=ROOT, check=True, timeout=600)

    return run_generic_planar_cut(
        case_root,
        gmsh=gmsh_executable,
        volume_mesh_size=volume_mesh_size,
        operating_mode=operating_mode,
        source_surface_mesh_size=source_surface_mesh_size,
        cut_inset_diameter_factor=cut_inset_diameter_factor,
        source_stl_generated=True,
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--volume-mesh-size", type=float, default=DEFAULT_VOLUME_MESH_SIZE)
    parser.add_argument("--source-surface-mesh-size", type=float, default=DEFAULT_SOURCE_SURFACE_MESH_SIZE)
    parser.add_argument(
        "--cut-inset-diameter-factor", type=float, default=CUT_INSET_DIAMETER_FACTOR,
        help="inset each port cut by this fraction of its local pipe diameter; use 0 for exact end-face tests",
    )
    parser.add_argument("--operating-mode", choices=(
        "main_left_branch_inlets", "main_inlets", "branch_inlet"
    ), default="main_left_branch_inlets")
    parser.add_argument("--executable", type=Path, help="prebuilt OneFLOW_Geometry_CLI executable")
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory,
            gmsh=args.gmsh,
            volume_mesh_size=args.volume_mesh_size,
            source_surface_mesh_size=args.source_surface_mesh_size,
            cut_inset_diameter_factor=args.cut_inset_diameter_factor,
            operating_mode=args.operating_mode,
            executable=args.executable,
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        parser.exit(2, f"Native C++ Generic Planar Cut failed: {error}\\n")
    print(f"PASS: native C++ source + shared three-plane cut generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
