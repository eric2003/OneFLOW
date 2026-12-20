#!/usr/bin/env python3
"""Run the 90-degree pipe-bend Manual STL route through native C++ meshing.

This module only orchestrates the prebuilt OneFLOW_Geometry_CLI executable.
Both STL production and region-aware volume meshing are performed by C++.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

from tools.oneflow_gui.executable_discovery import discover_geometry_executable as _discover_geometry_executable
from tools.verification.implementation_events import ImplementationStageEvent

GEOMETRY_ASSETS = {
    "pipe-bend": "pipe_bend_90_degree",
}


def discover_geometry_executable() -> Path:
    """Resolve the shared Geometry CLI through the GUI runtime discovery service."""
    return _discover_geometry_executable(REPOSITORY_ROOT)


def run_case(
    case_directory: Path,
    *,
    gmsh: str,
    mesh_size: float = 0.20,
    executable: Path | None = None,
    geometry: str = "pipe-bend",
) -> Path:
    """Generate one registered pipe geometry and mesh it using shared tooling."""
    if geometry not in GEOMETRY_ASSETS:
        raise ValueError(
            f"Unsupported geometry {geometry!r}; expected one of {', '.join(GEOMETRY_ASSETS)}"
        )
    if mesh_size <= 0:
        raise ValueError("mesh_size must be greater than zero")
    if not gmsh:
        raise ValueError("gmsh executable must be specified")

    case_directory = case_directory.expanduser().resolve()
    geometry_name = GEOMETRY_ASSETS[geometry]
    input_directory = case_directory / "input"
    results_directory = case_directory / "results"
    events_directory = case_directory / "events"
    input_directory.mkdir(parents=True, exist_ok=True)
    results_directory.mkdir(parents=True, exist_ok=True)
    # Keep the stable events directory in place. On Windows, GUI log readers,
    # antivirus scanners, or directory watchers can hold a handle that makes
    # rmtree(events_directory) fail with WinError 32. Each stage writer truncates
    # its own event file when that stage starts, so removing the directory is
    # unnecessary and risks failing before any CORE stage can run.
    events_directory.mkdir(parents=True, exist_ok=True)
    implementation_id = f"stl_to_gmsh.{geometry.replace('-', '_')}.manual_stl"

    executable = (executable or discover_geometry_executable()).expanduser().resolve()
    if not executable.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI executable does not exist: {executable}")
    stl = input_directory / f"{geometry_name}.stl"
    mesh = results_directory / f"{geometry_name}.msh"

    geometry_command = [str(executable), geometry, "--output", str(stl)]
    print("Running native geometry:", subprocess.list2cmdline(geometry_command), flush=True)
    with ImplementationStageEvent(
        events_directory / "source_stl_generation.events.jsonl",
        "source_stl_generation",
        language="cpp",
        implementation_id=implementation_id,
        module="OneFLOW_Geometry_CLI",
    ):
        subprocess.run(geometry_command, cwd=REPOSITORY_ROOT, check=True)

    region_manifest = input_directory / "region_manifest.json"
    if not region_manifest.is_file():
        raise FileNotFoundError(
            f"Native C++ pipe geometry did not produce its region manifest: {region_manifest}"
        )

    mesh_command = [
        str(executable), "mesh-stl-volume",
        "--stl", str(stl),
        "--region-manifest", str(region_manifest),
        "--msh", str(mesh),
        "--gmsh", gmsh,
        "--msh-version", "4.1",
        "--mesh-size-min", str(mesh_size),
        "--mesh-size-max", str(mesh_size),
        "--report", str(mesh.with_suffix(".report.json")),
        "--events", str(events_directory / "volume_mesh_generation.events.jsonl"),
        "--implementation-id", implementation_id,
        "--stage-id", "volume_mesh_generation",
        "--working-directory", str(case_directory),
    ]
    print("Running native C++ volume mesher:", subprocess.list2cmdline(mesh_command), flush=True)
    subprocess.run(mesh_command, cwd=REPOSITORY_ROOT, check=True)
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.20)
    parser.add_argument("--geometry", choices=tuple(GEOMETRY_ASSETS), default="pipe-bend")
    parser.add_argument("--executable", type=Path, help="prebuilt OneFLOW_Geometry_CLI executable")
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory, gmsh=args.gmsh, mesh_size=args.mesh_size,
            executable=args.executable, geometry=args.geometry,
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"Pipe geometry Case failed: {error}\n")
    print(f"PASS: native C++ {args.geometry} Case generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
