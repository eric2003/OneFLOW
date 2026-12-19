#!/usr/bin/env python3
"""Thin launcher for the native C++ 90-degree Pipe Bend OCC-to-STL pipeline."""
from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

from tools.verification.implementation_events import ImplementationStageEvent

ROOT = Path(__file__).resolve().parents[8]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def run_case(
    case_directory: Path,
    *,
    gmsh: str,
    mesh_size: float = 0.25,
    executable: Path | None = None,
    msh_version: str = "4.1",
) -> Path:
    if mesh_size <= 0:
        raise ValueError("mesh_size must be positive")
    if msh_version not in {"4.1", "2.2"}:
        raise ValueError("msh_version must be 4.1 or 2.2")

    if executable is None:
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
        executable = discover_geometry_executable()
    executable = executable.expanduser().resolve()
    if not executable.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI executable does not exist: {executable}")

    gmsh_executable = shutil.which(gmsh) or gmsh
    case_directory = case_directory.expanduser().resolve()
    command = [
        str(executable), "pipe-bend-occ-to-stl-case",
        "--case-directory", str(case_directory),
        "--gmsh", gmsh_executable,
        "--mesh-size", str(mesh_size),
        "--msh-version", msh_version,
    ]
    events_directory = case_directory / "events"
    events_directory.mkdir(parents=True, exist_ok=True)
    implementation_id = "stl_to_gmsh.pipe_bend.90_degree.occ_to_stl"
    with ImplementationStageEvent(
        events_directory / "native_cpp_route_execution.events.jsonl", "native_cpp_route_execution",
        language="cpp", implementation_id=implementation_id,
        module="OneFLOW_Geometry_CLI",
    ):
        subprocess.run(command, cwd=ROOT, check=True, timeout=900)
    mesh = case_directory / "results" / "pipe_bend_90_degree.msh"
    if not mesh.is_file() or mesh.stat().st_size == 0:
        raise RuntimeError(f"Native C++ Pipe Bend pipeline did not create {mesh}")
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.25)
    parser.add_argument("--msh-version", choices=("4.1", "2.2"), default="4.1")
    parser.add_argument("--executable", type=Path)
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory, gmsh=args.gmsh, mesh_size=args.mesh_size,
            executable=args.executable, msh_version=args.msh_version,
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError,
            subprocess.TimeoutExpired) as error:
        parser.exit(2, f"Native C++ Pipe Bend OCC-to-STL failed: {error}\\n")
    print(f"PASS: native C++ Pipe Bend OCC-to-STL generated {mesh}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
