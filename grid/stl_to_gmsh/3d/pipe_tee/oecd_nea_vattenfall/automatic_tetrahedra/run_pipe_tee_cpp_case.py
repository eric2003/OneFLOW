#!/usr/bin/env python3
"""Run an OECD/NEA route through the shared native C++ composite orchestrator."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[6]
CASE_DIRECTORY = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(CASE_DIRECTORY) not in sys.path:
    sys.path.insert(0, str(CASE_DIRECTORY))

from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable


def run_case(
    case_directory: Path,
    *,
    gmsh: str,
    volume_mesh_size: float = 0.05,
    source_surface_mesh_size: float = 0.03,
    operating_mode: str = "main_left_branch_inlets",
    meshing_route: str = "direct_occ",
    executable: Path | None = None,
    msh_version: str = "4.1",
    implementation_id: str | None = None,
) -> Path:
    """Select one native route; the C++ composite orchestrator owns all CORE stages."""
    case_directory = case_directory.expanduser().resolve()
    if operating_mode not in {"main_left_branch_inlets", "main_inlets", "branch_inlet"}:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    if meshing_route not in {"direct_occ", "stl"}:
        raise ValueError(f"Unsupported T-junction meshing route: {meshing_route}")
    if msh_version not in {"2.2", "4.1"}:
        raise ValueError("msh_version must be 2.2 or 4.1")
    if (not math.isfinite(volume_mesh_size) or volume_mesh_size <= 0.0
            or not math.isfinite(source_surface_mesh_size) or source_surface_mesh_size <= 0.0):
        raise ValueError("source_surface_mesh_size and volume_mesh_size must be positive and finite")

    geometry_cli = (executable or discover_geometry_executable()).expanduser().resolve()
    if not geometry_cli.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI executable does not exist: {geometry_cli}")
    gmsh_executable = shutil.which(gmsh) or gmsh

    if meshing_route == "direct_occ":
        route = "occ_native"
    else:
        route = (
            implementation_id.rsplit(".", 1)[-1]
            if implementation_id is not None else "occ_to_stl"
        )
        if route not in {"occ_to_stl", "manual_stl"}:
            raise ValueError(
                "STL meshing route implementation_id must select occ_to_stl or manual_stl"
            )

    command_names = {
        "occ_native": "oecd-nea-vattenfall-occ-native-case",
        "occ_to_stl": "oecd-nea-vattenfall-occ-to-stl-case",
        "manual_stl": "oecd-nea-vattenfall-manual-stl-alias-case",
    }
    source_mesh_size = (
        source_surface_mesh_size if meshing_route == "stl" else volume_mesh_size
    )
    command = [
        str(geometry_cli), command_names[route],
        "--case-directory", str(case_directory),
        "--gmsh", gmsh_executable,
        "--mesh-size", str(source_mesh_size),
        "--volume-mesh-size", str(volume_mesh_size),
        "--operating-mode", operating_mode,
        "--msh-version", msh_version,
    ]
    # The composite native route owns directory preparation and every CORE
    # stage. This launcher only selects parameters and starts the C++ command;
    # all implementation evidence is therefore written under case/events/.
    subprocess.run(command, cwd=ROOT, check=True, timeout=1800)

    results_dir = case_directory / "results"
    mesh = results_dir / "pipe_tee_oecd_nea_vattenfall.msh"
    route_report = results_dir / f"{route}.route-report.json"
    if not mesh.is_file() or mesh.stat().st_size == 0:
        raise RuntimeError(f"Native C++ {route} route did not produce its volume mesh")
    if not route_report.is_file() or route_report.stat().st_size == 0:
        raise RuntimeError(f"Native C++ {route} route did not produce its route evidence")
    evidence = json.loads(route_report.read_text(encoding="utf-8"))
    if evidence.get("route") != route or evidence.get("validated") is not True:
        raise RuntimeError(f"Native C++ {route} route evidence does not confirm validation")
    if evidence.get("native_volume_mesh_report", {}).get("validated") is not True:
        raise RuntimeError(f"Native C++ {route} route has no successful native volume-mesh evidence")
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--volume-mesh-size", type=float, default=0.05)
    parser.add_argument("--source-surface-mesh-size", type=float, default=0.03)
    parser.add_argument(
        "--operating-mode",
        choices=("main_left_branch_inlets", "main_inlets", "branch_inlet"),
        default="main_left_branch_inlets",
    )
    parser.add_argument("--meshing-route", choices=("direct_occ", "stl"), default="direct_occ")
    parser.add_argument("--msh-version", choices=("2.2", "4.1"), default="4.1",
                        help="native C++ source surface mesh format; default is MSH 4.1; MSH 2.2 is an explicit backup compatibility mode only")
    parser.add_argument("--executable", type=Path, help="prebuilt OneFLOW_Geometry_CLI executable")
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory, gmsh=args.gmsh, volume_mesh_size=args.volume_mesh_size,
            source_surface_mesh_size=args.source_surface_mesh_size,
            operating_mode=args.operating_mode, meshing_route=args.meshing_route,
            executable=args.executable, msh_version=args.msh_version,
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        parser.exit(2, f"Native C++ T-junction Case failed: {error}\\n")
    print(f"PASS: native C++ T-junction Case generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
