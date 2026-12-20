#!/usr/bin/env python3
"""Run a Square Duct T-junction route with the native OneFLOW Geometry CLI."""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from grid.stl_import.reader import read_stl
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from grid.stl_to_gmsh.pipe_tee_square_occ import (
    OPERATING_MODES, expected_physical_groups, physical_port_names,
    validate_square_tee_msh_geometry,
)
from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
_GENERIC_RUNNER = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/square_duct/automatic_tetrahedra"
    / "run_square_tee_generic_planar_cut_case.py"
)
_GENERIC_SPEC = importlib.util.spec_from_file_location("square_tee_generic_cut_reference", _GENERIC_RUNNER)
assert _GENERIC_SPEC and _GENERIC_SPEC.loader
_GENERIC_MODULE = importlib.util.module_from_spec(_GENERIC_SPEC)
_GENERIC_SPEC.loader.exec_module(_GENERIC_MODULE)
build_cut_planes = _GENERIC_MODULE.build_cut_planes
derive_cut_tolerance = _GENERIC_MODULE.derive_cut_tolerance

ROUTES = ("manual_stl", "occ_native", "occ_to_stl", "generic_planar_cut")


def _run(command: list[str], label: str, cwd: Path, timeout: float = 600.0) -> None:
    try:
        result = subprocess.run(
            command, cwd=cwd, check=True, capture_output=True, text=True,
            timeout=timeout,
        )
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        detail = getattr(error, "stderr", None) or getattr(error, "stdout", None) or str(error)
        raise RuntimeError(f"{label} failed: {str(detail)[-8000:]}") from error


def _check_mesh(mesh: Path, mode: str) -> dict:
    summary = inspect_msh4(mesh)
    actual = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
    expected = expected_physical_groups(mode)
    if actual != expected:
        raise RuntimeError(
            f"Native C++ Square Duct Physical Groups {sorted(actual)} "
            f"do not match {sorted(expected)}"
        )
    counts = {
        (item["dimension"], item["name"]): item.get("element_count", 0)
        for item in summary["physical_groups"]
    }
    empty = sorted(
        f"{dimension}:{name}" for dimension, name in expected
        if counts.get((dimension, name), 0) <= 0
    )
    if empty or summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
        raise RuntimeError(f"Native C++ Square Duct mesh has empty groups or no volume mesh: {empty}")
    return summary


def _cut_command(geometry_cli: Path, source: Path, output: Path, planes: list[dict],
                 mode: str, tolerance: float,
                 events_file: Path | None = None,
                 export_events_file: Path | None = None) -> list[str]:
    mapping = OPERATING_MODES[mode]
    request = {
        "schema": "oneflow.generic-multi-plane-cut-request",
        "version": 1,
        "planes": planes,
        "region_assignments": [
            {
                "plane_name": plane["name"],
                "subregion_name": mapping[plane["name"]][1],
                "parent_region": mapping[plane["name"]][0],
            }
            for plane in planes
        ],
        "tolerance": tolerance,
        "generate_caps": True,
    }
    output.mkdir(parents=True, exist_ok=True)
    request_path = output / "generic_plane_request.json"
    request_path.write_text(
        json.dumps(request, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    command = [
        str(geometry_cli), "cut-three",
        "--input", str(source), "--output-directory", str(output),
        "--request", str(request_path),
        "--stage-id", "surface_cut",
        "--operating-mode", mode, "--units", "m",
    ]
    if events_file is not None:
        command.extend(("--events", str(events_file)))
    if export_events_file is not None:
        command.extend(("--export-events", str(export_events_file)))
    return command


def run_case(
    case_directory: Path,
    *,
    gmsh: str,
    mesh_size: float = 0.75,
    operating_mode: str = "main_left_branch_inlets",
    route: str = "manual_stl",
    executable: Path | None = None,
) -> Path:
    if route not in ROUTES:
        raise ValueError(f"Unsupported native C++ Square Duct route: {route}")
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported operating mode: {operating_mode}")
    if not math.isfinite(mesh_size) or mesh_size <= 0.0:
        raise ValueError("mesh_size must be positive and finite")

    root = Path(case_directory).expanduser().resolve()
    if root == ROOT or ROOT in root.parents:
        raise ValueError("Generated T-junction assets must stay outside the source tree.")
    inputs, results, events = root / "input", root / "results", root / "events"
    inputs.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    events.mkdir(parents=True, exist_ok=True)
    geometry_cli = (executable or discover_geometry_executable()).expanduser().resolve()
    if not geometry_cli.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI executable does not exist: {geometry_cli}")
    gmsh_executable = shutil.which(gmsh) or gmsh

    stl = inputs / "square_tee.stl"
    mesh = results / "square_tee.msh"
    surface_geo = inputs / "square_tee_occ.geo"
    surface_msh = inputs / "square_tee_occ_surface.msh"
    cut_directory = inputs / "generic_planar_cut"

    if route == "manual_stl":
        _run([
            str(geometry_cli), "square-tee-stl",
            "--output", str(stl), "--operating-mode", operating_mode,
        ], "Native C++ Manual STL generation", ROOT)
        volume_surface = stl
    elif route == "occ_native":
        _run([
            str(geometry_cli), "square-tee-occ-geo",
            "--output", str(surface_geo), "--mesh-size", str(mesh_size),
            "--operating-mode", operating_mode,
        ], "Native C++ OCC geometry generation", ROOT)
        _run([
            gmsh_executable, str(surface_geo), "-3", "-format", "msh4",
            "-setnumber", "Mesh.MshFileVersion", "4.1", "-o", str(mesh),
        ], "Gmsh OCC native volume meshing", inputs)
        summary = _check_mesh(mesh, operating_mode)
        boundary = validate_square_tee_msh_geometry(mesh)
        if boundary.get("status") != "PASS":
            raise RuntimeError("Native C++ OCC route failed analytic boundary validation.")
        report = {
            "schema": "oneflow.square-pipe-tee-boundary-validation", "version": 1,
            "route": route, "geometry_source": route, "geometry_variant": "square_duct",
            "implementation": "native_cpp_geometry", "operating_mode": operating_mode,
            "mesh": str(mesh), "mesh_summary": summary, "boundary_geometry": boundary,
        }
        mesh.with_suffix(".geometry-validation.json").write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        return mesh
    else:
        geometry_size = min(mesh_size, 0.25) if route == "occ_to_stl" else mesh_size
        _run([
            str(geometry_cli), "square-tee-occ-geo",
            "--output", str(surface_geo), "--mesh-size", str(geometry_size),
            "--operating-mode", operating_mode, "--preserve-ports", "true",
        ], "Native C++ OCC source geometry generation", ROOT)
        _run([
            gmsh_executable, str(surface_geo), "-2", "-format", "msh4",
            "-setnumber", "Mesh.MshFileVersion", "4.1",
            "-o", str(surface_msh),
        ], "Gmsh OCC source surface meshing", inputs)
        _run([
            str(geometry_cli), "square-tee-export",
            "--input", str(surface_msh), "--output", str(stl),
            "--operating-mode", operating_mode,
        ], "Native C++ OCC-to-STL region export", ROOT)
        volume_surface = stl
        if route == "generic_planar_cut":
            planes = build_cut_planes(operating_mode)
            tolerance_info = derive_cut_tolerance(read_stl(stl), planes)
            tolerance = tolerance_info["effective_tolerance"]
            if cut_directory.exists():
                shutil.rmtree(cut_directory)
            _run(
                _cut_command(
                    geometry_cli, stl, cut_directory, planes,
                    operating_mode, tolerance,
                    events / "surface_cut.events.jsonl",
                    events / "cut_surface_export.events.jsonl",
                ),
                "Native C++ blind-input three-plane cut", ROOT,
            )
            volume_surface = cut_directory / "closed_surface.stl"
            if not volume_surface.is_file():
                raise RuntimeError("Native C++ three-plane cutter did not create closed_surface.stl")

    report = generate_volume_mesh(
        volume_surface, mesh, gmsh_executable, mesh_size, mesh_size,
        physical_subregions=physical_port_names(operating_mode),
    )
    if report.get("validated") is not True:
        raise RuntimeError(
            f"Native C++ {route} volume meshing failed; inspect {mesh.with_suffix('.report.json')}"
        )
    summary = _check_mesh(mesh, operating_mode)
    boundary = validate_square_tee_msh_geometry(mesh)
    if boundary.get("status") != "PASS":
        raise RuntimeError(f"Native C++ {route} route failed analytic boundary validation.")
    validation = {
        "schema": "oneflow.square-pipe-tee-boundary-validation", "version": 1,
        "route": route, "geometry_source": route, "geometry_variant": "square_duct",
        "implementation": "native_cpp_geometry", "operating_mode": operating_mode,
        "mesh": str(mesh), "mesh_summary": summary, "boundary_geometry": boundary,
    }
    mesh.with_suffix(".geometry-validation.json").write_text(
        json.dumps(validation, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.75)
    parser.add_argument("--operating-mode", choices=tuple(OPERATING_MODES),
                        default="main_left_branch_inlets")
    parser.add_argument("--route", "--geometry", dest="route", choices=ROUTES, required=True)
    parser.add_argument("--executable", type=Path)
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory, gmsh=args.gmsh, mesh_size=args.mesh_size,
            operating_mode=args.operating_mode, route=args.route,
            executable=args.executable,
        )
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError,
            subprocess.TimeoutExpired) as error:
        parser.exit(2, f"Native C++ Square Duct Case failed: {error}\n")
    print(f"PASS: native C++ Square Duct {args.route} generated {mesh}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
