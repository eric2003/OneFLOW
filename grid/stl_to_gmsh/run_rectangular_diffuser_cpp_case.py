#!/usr/bin/env python3
"""Run the prebuilt native C++ rectangular-diffuser backend and shared meshing tools."""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/configs/generic.json"
MESHER = ROOT / "grid/stl_to_gmsh/generate_volume_mesh.py"


def discover_geometry_executable() -> Path:
    configured = os.environ.get("ONEFLOW_GEOMETRY_EXECUTABLE", "").strip()
    candidates = [Path(configured)] if configured else []
    suffix = ".exe" if os.name == "nt" else ""
    for folder in ("build/bin/Debug", "build/bin/Release", "build/bin",
                   "build/Debug", "build/Release", "build", "bin"):
        candidates.append(ROOT / folder / f"OneFLOWGeometry{suffix}")
    located = shutil.which("OneFLOWGeometry") or shutil.which("OneFLOWGeometry.exe")
    if located:
        candidates.append(Path(located))
    for candidate in candidates:
        resolved = candidate.expanduser().resolve()
        if resolved.is_file():
            return resolved
    raise RuntimeError(
        "Prebuilt OneFLOWGeometry was not found. Build the shared CMake target "
        "once or set ONEFLOW_GEOMETRY_EXECUTABLE."
    )


def run_case(case_directory: Path, *, route: str, gmsh: str,
             mesh_size: float | None = None, executable: Path | None = None) -> Path:
    if route not in {"manual_stl", "occ_native"}:
        raise ValueError(f"C++ route {route!r} is not implemented")
    if not gmsh:
        raise ValueError("Gmsh executable is required")
    case_directory = case_directory.expanduser().resolve()
    # Keep generated inputs and validation outputs out of the source tree.
    data_root = Path(os.environ.get("ONEFLOW_HOME", str(Path.home() / ".oneflow"))).expanduser()
    workspace = data_root / "mesh-validation" / "rectangular_straight_diffuser" / route
    input_dir, results_dir = workspace / "input", workspace / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    executable = (executable or discover_geometry_executable()).expanduser().resolve()
    if not executable.is_file():
        raise FileNotFoundError(executable)
    mesh = results_dir / "rectangular_straight_diffuser.msh"
    configured_mesh_size = json.loads(CONFIG.read_text(encoding="utf-8")).get("discretization", {}).get("mesh_size", 0.005)
    effective_mesh_size = configured_mesh_size if mesh_size is None else mesh_size
    if effective_mesh_size <= 0:
        raise ValueError("mesh_size must be positive")
    if route == "manual_stl":
        stl = input_dir / "rectangular_straight_diffuser.stl"
        command = [str(executable), "rectangular-diffuser",
                   "--config", str(CONFIG), "--output", str(stl)]
        subprocess.run(command, cwd=ROOT, check=True)
        mesher = [sys.executable, str(MESHER), "--stl", str(stl),
                  "--output", str(mesh), "--gmsh", gmsh]
        mesher += ["--mesh-size", str(effective_mesh_size)]
        subprocess.run(mesher, cwd=ROOT, check=True)
    else:
        geo = input_dir / "rectangular_straight_diffuser_occ_native.geo"
        command = [str(executable), "rectangular-diffuser-occ-geo",
                   "--config", str(CONFIG), "--output", str(geo)]
        subprocess.run(command, cwd=ROOT, check=True)
        gmsh_command = [gmsh, str(geo), "-3", "-format", "msh4", "-o", str(mesh)]
        subprocess.run(gmsh_command, cwd=ROOT, check=True)
    if not mesh.is_file() or mesh.stat().st_size == 0:
        raise RuntimeError(f"{route} did not produce a non-empty MSH file")
    from grid.stl_to_gmsh.converter import inspect_msh4
    summary = inspect_msh4(mesh)
    expected = {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")}
    actual = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
    if actual != expected or summary["tetrahedron_elements"] <= 0:
        raise RuntimeError(f"Invalid {route} mesh groups/elements: {summary}")
    report = {
        "schema": "oneflow.rectangular-straight-diffuser.cpp-route-validation",
        "version": 1, "route": route, "implementation": "native_cpp",
        "geometry_executable": str(executable), "mesh_file": str(mesh),
        "mesh_summary": summary, "validated": True,
    }
    (results_dir / "rectangular_straight_diffuser.cpp-route-report.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return mesh


def main(route: str | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--route", choices=("manual_stl", "occ_native"),
                        default=route or "manual_stl")
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float)
    parser.add_argument("--executable", type=Path)
    args = parser.parse_args()
    try:
        mesh = run_case(args.case_directory, route=args.route, gmsh=args.gmsh,
                        mesh_size=args.mesh_size, executable=args.executable)
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError,
            KeyError, TypeError) as error:
        parser.exit(2, f"Native C++ rectangular diffuser failed: {error}\n")
    print(f"PASS: native C++ rectangular diffuser ({args.route}): {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
