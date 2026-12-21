#!/usr/bin/env python3
"""Thin launcher for the native C++ Circular T-junction STL-derived routes."""
from __future__ import annotations

import argparse
import math
import shutil
import subprocess
import sys
from pathlib import Path

from tools.verification.implementation_events import (
    ImplementationStageEvent, prepare_implementation_event_directory,
)

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[6]
DEFAULT_MESH_SIZE = 3.0
ROUTES = ("occ_to_stl", "manual_stl", "generic_planar_cut")
OPERATING_MODES = ("main_left_branch_inlets", "main_inlets", "branch_inlet")


def _resolve_gmsh(value: str) -> str:
    executable = shutil.which(value)
    if executable:
        return executable
    candidate = Path(value).expanduser()
    if candidate.is_file():
        return str(candidate.resolve())
    raise FileNotFoundError(f"Gmsh executable was not found: {value}")


def _resolve_geometry_cli(executable: Path | None) -> Path:
    if executable is None:
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
        executable = discover_geometry_executable()
    resolved = Path(executable).expanduser().resolve()
    if not resolved.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI executable does not exist: {resolved}")
    return resolved


def build_command(
    route: str,
    executable: Path,
    case_directory: Path,
    gmsh: str,
    mesh_size: float,
    operating_mode: str,
) -> list[str]:
    common = [
        "--case-directory", str(case_directory),
        "--gmsh", gmsh,
        "--mesh-size", str(mesh_size),
        "--operating-mode", operating_mode,
        "--msh-version", "4.1",
    ]
    if route in {"occ_to_stl", "manual_stl"}:
        return [str(executable), "circular-tee-occ-stl-volume-case", *common]
    if route == "generic_planar_cut":
        return [
            str(executable), "circular-tee-generic-planar-cut-volume",
            *common, "--cut-inset-diameter-factor", "0",
        ]
    raise ValueError(f"Unsupported native C++ Circular T-junction route: {route}")


def run_case(
    route: str,
    case_directory: Path,
    *,
    gmsh: str,
    mesh_size: float = DEFAULT_MESH_SIZE,
    operating_mode: str = "main_left_branch_inlets",
    executable: Path | None = None,
) -> Path:
    if route not in ROUTES:
        raise ValueError(f"Unsupported native C++ Circular T-junction route: {route}")
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported Circular T-junction operating mode: {operating_mode}")
    if not math.isfinite(mesh_size) or mesh_size <= 0.0:
        raise ValueError("mesh_size must be positive and finite")

    root = Path(case_directory).expanduser().resolve()
    if root == ROOT or ROOT in root.parents:
        raise ValueError("Generated Circular T-junction assets must stay outside the source tree.")

    gmsh_executable = _resolve_gmsh(gmsh)
    geometry_cli = _resolve_geometry_cli(executable)
    command = build_command(
        route, geometry_cli, root, gmsh_executable, mesh_size, operating_mode,
    )
    events_directory = root / "events"
    prepare_implementation_event_directory(events_directory)
    implementation_id = f"stl_to_gmsh.circular_duct.{route}"
    print(f"[Native C++ {route}] starting", flush=True)
    with ImplementationStageEvent(
        events_directory / "native_cpp_route_execution.events.jsonl", "native_cpp_route_execution",
        language="cpp", implementation_id=implementation_id,
        module="OneFLOW_Geometry_CLI",
    ):
        subprocess.run(command, cwd=ROOT, check=True, timeout=900)

    mesh = root / "results" / "circular_tee.msh"
    if not mesh.is_file() or mesh.stat().st_size == 0:
        raise RuntimeError(f"Native C++ {route} did not produce a non-empty MSH file: {mesh}")
    return mesh


def main(route: str) -> int:
    parser = argparse.ArgumentParser(description=f"Run native C++ Circular T-junction {route}.")
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=DEFAULT_MESH_SIZE)
    parser.add_argument("--operating-mode", choices=OPERATING_MODES,
                        default="main_left_branch_inlets")
    parser.add_argument("--executable", type=Path,
                        help="prebuilt OneFLOW_Geometry_CLI executable")
    args = parser.parse_args()
    try:
        mesh = run_case(
            route, args.case_directory, gmsh=args.gmsh, mesh_size=args.mesh_size,
            operating_mode=args.operating_mode, executable=args.executable,
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError,
            subprocess.TimeoutExpired) as error:
        parser.exit(2, f"Native C++ Circular T-junction {route} failed: {error}\\n")
    print(f"PASS: generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
