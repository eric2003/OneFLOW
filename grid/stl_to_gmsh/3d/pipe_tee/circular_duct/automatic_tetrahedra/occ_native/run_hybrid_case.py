#!/usr/bin/env python3
"""Thin workflow adapter for the native C++ Circular T-junction OCC provider."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[7]
PARENT = Path(__file__).resolve().parents[1]
GEOMETRY = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/geometry/python"
for entry in (ROOT, PARENT, GEOMETRY):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

# Configure the external cache before importing project modules.
_oneflow_previous_dont_write_bytecode = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    from oneflow_python_runtime import configure_python_runtime
    configure_python_runtime()
finally:
    sys.dont_write_bytecode = _oneflow_previous_dont_write_bytecode

from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
from grid.stl_to_gmsh.pipe_tee_surface_regions import OPERATING_MODES
from route_validation import validate_mesh as _validate_mesh

DEFAULT_MESH_SIZE = 3.0


def run_case(case_directory: Path, *, gmsh: str, mesh_size: float = DEFAULT_MESH_SIZE,
             operating_mode: str = "main_left_branch_inlets",
             executable: Path | None = None) -> Path:
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported Circular T-junction operating mode: {operating_mode}")
    if not math.isfinite(mesh_size) or mesh_size <= 0.0:
        raise ValueError("mesh_size must be positive and finite")
    gmsh_executable = shutil.which(gmsh) or gmsh
    if not gmsh_executable:
        raise ValueError("Gmsh executable must be specified")

    root = Path(case_directory).expanduser().resolve()
    if root == ROOT or ROOT in root.parents:
        raise ValueError("Generated Circular T-junction assets must stay outside the source tree.")
    events_directory = root / "events"
    events_directory.mkdir(parents=True, exist_ok=True)
    inputs, results = root / "input", root / "results"
    inputs.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    geometry = inputs / "circular_tee_occ_native.geo"
    mesh = results / "circular_tee.msh"
    route_report = results / "circular_tee.route-report.json"
    mesh.unlink(missing_ok=True)
    route_report.unlink(missing_ok=True)

    geometry_cli = (executable or discover_geometry_executable()).expanduser().resolve()
    if not geometry_cli.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI does not exist: {geometry_cli}")
    command = [
        str(geometry_cli), "circular-tee-occ-native",
        "--geometry-output", str(geometry), "--output", str(mesh),
        "--gmsh", gmsh_executable, "--mesh-size", str(mesh_size),
        "--operating-mode", operating_mode,
    ]
    print("Running native C++ Circular T-junction OCC provider:", flush=True)
    print(subprocess.list2cmdline(command), flush=True)
    subprocess.run(command, cwd=ROOT, check=True, timeout=600)

    summary = _validate_mesh(mesh, "occ_native", operating_mode)
    report = {
        "schema": "oneflow.circular-tee.route-validation",
        "version": 1,
        "route": "occ_native",
        "implementation": "native_cpp_geometry",
        "geometry_source": "occ_native",
        "geometry_variant": "circular_duct",
        "operating_mode": operating_mode,
        "geometry_file": str(geometry),
        "mesh_file": str(mesh),
        "mesh_summary": summary,
        "geometry_parameters": {
            "units": "mm", "main_radius": 10.0, "branch_radius": 8.0,
            "main_length": 60.0, "branch_length": 40.0,
        },
        "validated": True,
    }
    route_report.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n",
                            encoding="utf-8")
    print(f"report: {route_report}", flush=True)
    print(f"PASS: native C++ Circular T-junction OCC mesh validated: {mesh}", flush=True)
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=DEFAULT_MESH_SIZE)
    parser.add_argument("--operating-mode", choices=tuple(OPERATING_MODES),
                        default="main_left_branch_inlets")
    parser.add_argument("--executable", type=Path, help="prebuilt OneFLOW_Geometry_CLI")
    args = parser.parse_args()
    try:
        run_case(args.case_directory, gmsh=args.gmsh, mesh_size=args.mesh_size,
                 operating_mode=args.operating_mode, executable=args.executable)
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError,
            subprocess.TimeoutExpired) as error:
        parser.exit(2, f"Native C++ Circular T-junction Case failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
