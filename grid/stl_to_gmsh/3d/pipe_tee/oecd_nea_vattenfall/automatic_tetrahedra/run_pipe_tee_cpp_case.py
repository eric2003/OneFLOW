#!/usr/bin/env python3
"""Run the OECD/NEA–Vattenfall T-junction through the prebuilt shared geometry CLI."""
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
    """Generate with the CMake-built shared CLI, then run the selected mesh route."""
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

    input_dir, results_dir = case_directory / "input", case_directory / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    geometry_cli = (executable or discover_geometry_executable()).expanduser().resolve()
    if not geometry_cli.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI executable does not exist: {geometry_cli}")

    gmsh_executable = shutil.which(gmsh) or gmsh
    if implementation_id is None:
        implementation_id = (
            "oecd_nea_vattenfall.occ_to_stl" if meshing_route == "stl"
            else "oecd_nea_vattenfall.occ_native"
        )
    if not implementation_id.strip():
        raise ValueError("implementation_id must not be empty")
    source_events_path = results_dir / "source_geometry.events.jsonl"
    source_events_path.unlink(missing_ok=True)
    benchmark_path = CASE_DIRECTORY / "benchmark.json"
    geometry = json.loads(benchmark_path.read_text(encoding="utf-8"))["geometry"]
    stl = input_dir / "pipe_tee_oecd_nea_vattenfall.stl"
    command = [
        str(geometry_cli), "oecd-nea-vattenfall-tee",
        "--output", str(stl),
        "--gmsh", gmsh_executable,
        "--generator-source", str(ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/geometry/cpp/generate_pipe_tee.cpp"),
        "--mesh-size", str(source_surface_mesh_size if meshing_route == "stl" else volume_mesh_size),
        "--msh-version", msh_version,
        "--main-diameter", str(geometry["main_pipe"]["inner_diameter"]),
        "--branch-diameter", str(geometry["branch_pipe"]["inner_diameter"]),
        "--main-inlet-length", str(geometry["main_pipe"]["inlet_length"]),
        "--main-outlet-length", str(geometry["main_pipe"]["outlet_length"]),
        "--branch-inlet-length", str(geometry["branch_pipe"]["inlet_length"]),
        "--operating-mode", operating_mode,
        "--events", str(source_events_path),
        "--implementation-id", implementation_id,
    ]
    subprocess.run(command, cwd=ROOT, check=True, timeout=600)

    mesh = results_dir / "pipe_tee_oecd_nea_vattenfall.msh"
    if meshing_route == "stl":
        report_path = mesh.with_suffix(".report.json")
        events_path = mesh.with_suffix(".events.jsonl")
        volume_command = [
            str(geometry_cli), "mesh-stl-volume",
            "--stl", str(stl),
            "--region-manifest", str(stl.parent / "region_manifest.json"),
            "--msh", str(mesh),
            "--gmsh", gmsh_executable,
            "--msh-version", msh_version,
            "--report", str(report_path),
            "--events", str(events_path),
            "--implementation-id", implementation_id,
            "--working-directory", str(case_directory),
            "--mesh-size-min", str(volume_mesh_size),
            "--mesh-size-max", str(volume_mesh_size),
            "--surface-angle-degrees", "40",
            "--curve-angle-degrees", "180",
            "--tjunction-main-diameter", str(geometry["main_pipe"]["inner_diameter"]),
            "--tjunction-branch-diameter", str(geometry["branch_pipe"]["inner_diameter"]),
            "--tjunction-main-inlet-length", str(geometry["main_pipe"]["inlet_length"]),
            "--tjunction-main-outlet-length", str(geometry["main_pipe"]["outlet_length"]),
            "--tjunction-branch-inlet-length", str(geometry["branch_pipe"]["inlet_length"]),
        ]
        subprocess.run(volume_command, cwd=ROOT, check=True, timeout=600)
    else:
        report_path = mesh.with_suffix(".report.json")
        events_path = mesh.with_suffix(".events.jsonl")
        # The native OCC GEO generator defines stable geometric-port groups.
        # Operating mode changes their flow role, not their physical names.
        mode_port_groups = {
            "main_left_branch_inlets": (
                "main_left_inflow", "main_right_outflow", "branch_inflow",
            ),
            "main_inlets": (
                "main_left_inflow", "main_right_inflow", "branch_outflow",
            ),
            "branch_inlet": (
                "main_left_outflow", "main_right_outflow", "branch_inflow",
            ),
        }
        required_groups = (
            "wall:2",
            *(f"{name}:2" for name in mode_port_groups[operating_mode]),
            "fluid_domain:3",
        )
        volume_command = [
            str(geometry_cli), "mesh-volume",
            "--geo", str(stl.with_suffix(".geo")),
            "--msh", str(mesh),
            "--gmsh", gmsh_executable,
            "--msh-version", msh_version,
            "--report", str(report_path),
            "--events", str(events_path),
            "--implementation-id", implementation_id,
            "--working-directory", str(case_directory),
            "--exact-physical-groups",
            "--tjunction-main-diameter", str(geometry["main_pipe"]["inner_diameter"]),
            "--tjunction-branch-diameter", str(geometry["branch_pipe"]["inner_diameter"]),
            "--tjunction-main-inlet-length", str(geometry["main_pipe"]["inlet_length"]),
            "--tjunction-main-outlet-length", str(geometry["main_pipe"]["outlet_length"]),
            "--tjunction-branch-inlet-length", str(geometry["branch_pipe"]["inlet_length"]),
        ]
        for group in required_groups:
            volume_command.extend(("--require-group", group))
        subprocess.run(volume_command, cwd=ROOT, check=True, timeout=600)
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
                        help="native C++ source surface mesh format; default is MSH 4.1; MSH 2.2 remains supported")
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
