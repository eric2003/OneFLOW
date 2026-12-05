#!/usr/bin/env python3
"""Run any registered OneFLOW pipe geometry through the shared STL-to-Gmsh pipeline.

This is an orchestration adapter only: geometry is produced by the prebuilt
OneFLOW_Geometry_CLI executable and volume meshing is delegated to generate_volume_mesh.py.
No compiler is invoked from this module.
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
VOLUME_MESHER = REPOSITORY_ROOT / "grid/stl_to_gmsh/generate_volume_mesh.py"

GEOMETRY_ASSETS = {
    "pipe-bend": "pipe_bend_90_degree",
    "s-bend": "s_bend",
    "circular-pipe": "circular_pipe",
}


def discover_geometry_executable() -> Path:
    """Locate the CMake-built executable; never build it implicitly."""
    configured = os.environ.get("ONEFLOW_GEOMETRY_EXECUTABLE", "").strip()
    candidates: list[Path] = [Path(configured).expanduser()] if configured else []
    suffixes = (".exe", "") if os.name == "nt" else ("",)
    for suffix in suffixes:
        name = f"OneFLOW_Geometry_CLI{suffix}"
        candidates.extend(
            REPOSITORY_ROOT / relative / name
            for relative in (
                "build/bin/Debug", "build/bin/Release",
                "build/bin/RelWithDebInfo", "build/bin/MinSizeRel",
                "build/bin", "build/Debug", "build/Release", "build", "bin",
            )
        )
    located = shutil.which("OneFLOW_Geometry_CLI") or shutil.which("OneFLOW_Geometry_CLI.exe")
    if located:
        candidates.append(Path(located))
    for candidate in candidates:
        resolved = candidate.expanduser().resolve()
        if resolved.is_file():
            return resolved
    searched = "\n".join(f"  - {item}" for item in candidates)
    raise RuntimeError(
        "Prebuilt OneFLOW_Geometry_CLI was not found. Build the OneFLOW_Geometry_CLI "
        "CMake target once or set ONEFLOW_GEOMETRY_EXECUTABLE. Searched:\n" + searched
    )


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
    input_directory.mkdir(parents=True, exist_ok=True)
    results_directory.mkdir(parents=True, exist_ok=True)

    executable = (executable or discover_geometry_executable()).expanduser().resolve()
    if not executable.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI executable does not exist: {executable}")
    stl = input_directory / f"{geometry_name}.stl"
    mesh = results_directory / f"{geometry_name}.msh"

    geometry_command = [str(executable), geometry, "--output", str(stl)]
    print("Running native geometry:", subprocess.list2cmdline(geometry_command), flush=True)
    subprocess.run(geometry_command, cwd=REPOSITORY_ROOT, check=True)

    mesh_command = [
        sys.executable, str(VOLUME_MESHER), "--stl", str(stl), "--output", str(mesh),
        "--gmsh", gmsh, "--mesh-size", str(mesh_size),
        "--boundary-name", "wall", "--volume-name", "fluid_domain",
    ]
    print("Running shared volume mesher:", subprocess.list2cmdline(mesh_command), flush=True)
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
