#!/usr/bin/env python3
"""Thin launcher for the fully native C++ OECD/NEA Generic Planar Cut route."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable

ROUTE = "generic_planar_cut"
DEFAULT_SOURCE_SURFACE_MESH_SIZE = 0.03
DEFAULT_VOLUME_MESH_SIZE = 0.06
CUT_INSET_DIAMETER_FACTOR = 0.5


def _resolve_executable(value: str | Path | None) -> Path:
    executable = (
        Path(value).expanduser().resolve()
        if value is not None else discover_geometry_executable().expanduser().resolve()
    )
    if not executable.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI executable does not exist: {executable}")
    return executable


def _run(command: list[str], cwd: Path) -> None:
    try:
        result = subprocess.run(
            command, check=True, capture_output=True, text=True,
            cwd=cwd, timeout=1800,
        )
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        detail = (
            getattr(error, "stderr", None)
            or getattr(error, "stdout", None)
            or str(error)
        )
        raise RuntimeError(f"Native C++ Generic Planar Cut failed: {str(detail)[-12000:]}") from error
    for stream in (result.stdout, result.stderr):
        for line in stream.splitlines():
            if "[IMPLEMENTATION]" in line or line.startswith("PASS:"):
                print(line, flush=True)


def run_case(
    case_directory: Path,
    *,
    gmsh: str,
    volume_mesh_size: float = DEFAULT_VOLUME_MESH_SIZE,
    source_surface_mesh_size: float = DEFAULT_SOURCE_SURFACE_MESH_SIZE,
    cut_inset_diameter_factor: float = CUT_INSET_DIAMETER_FACTOR,
    operating_mode: str = "main_left_branch_inlets",
    executable: Path | None = None,
    containment_tolerance: str = "1.0e-6",
) -> Path:
    """Delegate the entire route to the C++ composite pipeline.

    Python only resolves executables, launches the native command, and checks
    that its final evidence exists. It does not cut, inspect, validate, or mesh.
    """
    if operating_mode not in (
        "main_left_branch_inlets", "main_inlets", "branch_inlet"
    ):
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    if (not math.isfinite(volume_mesh_size) or volume_mesh_size <= 0.0
            or not math.isfinite(source_surface_mesh_size) or source_surface_mesh_size <= 0.0):
        raise ValueError("source_surface_mesh_size and volume_mesh_size must be positive and finite")
    if not math.isfinite(cut_inset_diameter_factor) or cut_inset_diameter_factor < 0.0:
        raise ValueError("cut_inset_diameter_factor must be finite and non-negative")
    if containment_tolerance.strip().lower() != "auto":
        try:
            tolerance_value = float(containment_tolerance)
        except ValueError as error:
            raise ValueError("containment_tolerance must be a positive number or 'auto'") from error
        if not math.isfinite(tolerance_value) or tolerance_value <= 0.0:
            raise ValueError("containment_tolerance must be positive and finite, or 'auto'")

    gmsh_executable = shutil.which(gmsh) or (
        str(Path(gmsh).expanduser().resolve())
        if Path(gmsh).expanduser().is_file() else None
    )
    if not gmsh_executable:
        raise FileNotFoundError(f"Gmsh executable was not found: {gmsh}")
    geometry_cli = _resolve_executable(executable)
    case_root = Path(case_directory).expanduser().resolve()
    if case_root == ROOT or ROOT in case_root.parents:
        raise ValueError("Generated T-junction assets must stay outside the OneFLOW source tree.")

    command = [
        str(geometry_cli), "oecd-nea-vattenfall-generic-planar-cut-case",
        "--case-directory", str(case_root),
        "--gmsh", gmsh_executable,
        "--mesh-size", format(source_surface_mesh_size, ".17g"),
        "--volume-mesh-size", format(volume_mesh_size, ".17g"),
        "--cut-inset-diameter-factor", format(cut_inset_diameter_factor, ".17g"),
        "--operating-mode", operating_mode,
        "--msh-version", "4.1",
        "--containment-tolerance", containment_tolerance.strip().lower(),
    ]
    _run(command, ROOT)

    mesh = case_root / "results" / "pipe_tee_oecd_nea_vattenfall.msh"
    route_report = case_root / "results" / (
        "oecd_nea_vattenfall_generic_planar_cut.route-report.json"
    )
    if not mesh.is_file() or mesh.stat().st_size == 0:
        raise RuntimeError("Native C++ composite route did not produce its volume mesh")
    if not route_report.is_file() or route_report.stat().st_size == 0:
        raise RuntimeError("Native C++ composite route did not produce its route evidence")
    evidence = json.loads(route_report.read_text(encoding="utf-8"))
    if evidence.get("route") != ROUTE or evidence.get("validated") is not True:
        raise RuntimeError("Native C++ composite route evidence does not confirm validation")
    if evidence.get("native_volume_mesh_report", {}).get("validated") is not True:
        raise RuntimeError("Native C++ composite route has no successful native volume-mesh evidence")
    print(f"PASS: Native C++ Generic Planar Cut generated {mesh}", flush=True)
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--volume-mesh-size", type=float, default=DEFAULT_VOLUME_MESH_SIZE)
    parser.add_argument("--containment-tolerance", default="1.0e-6",
                        help="positive tolerance in metres, or 'auto' to derive from STL coordinate precision")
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
            containment_tolerance=args.containment_tolerance,
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        parser.exit(2, f"Native C++ Generic Planar Cut failed: {error}\n")
    print(f"PASS: Native C++ Generic Planar Cut generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
