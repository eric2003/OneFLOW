#!/usr/bin/env python3
"""Thin launcher for the native C++ 90-degree Pipe Bend Generic Planar Cut route."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[8]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
from tools.verification.implementation_events import (
    ImplementationStageEvent, prepare_implementation_event_directory,\n    refresh_implementation_event_directory,
)

IMPLEMENTATION_ID = "pipe_bend.90_degree.generic_planar_cut"
PORT_LENGTH = 1.5
DEFAULT_MESH_SIZE = 0.25


def _resolve_gmsh(value: str) -> str:
    resolved = shutil.which(value)
    if resolved:
        return resolved
    candidate = Path(value).expanduser().resolve()
    if candidate.is_file():
        return str(candidate)
    raise FileNotFoundError(f"Gmsh executable was not found: {value}")


def _run(command: list[str], cwd: Path = ROOT) -> None:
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
        raise RuntimeError(
            f"Native C++ Pipe Bend Generic Planar Cut command failed: {str(detail)[-12000:]}"
        ) from error
    for stream in (result.stdout, result.stderr):
        for line in stream.splitlines():
            if "[IMPLEMENTATION]" in line or line.startswith("PASS:"):
                print(line, flush=True)


def run_case(
    case_directory: Path,
    *,
    gmsh: str,
    mesh_size: float = DEFAULT_MESH_SIZE,
    executable: Path | None = None,
) -> Path:
    """Launch native C++ source, cut, surface inspection, and STL volume-mesh stages."""
    if not math.isfinite(mesh_size) or mesh_size <= 0.0:
        raise ValueError("mesh_size must be positive and finite")

    case_root = Path(case_directory).expanduser().resolve()
    if case_root == ROOT or ROOT in case_root.parents:
        raise ValueError("Generated Pipe Bend validation assets must stay outside the source tree.")

    geometry_cli = (
        executable.expanduser().resolve()
        if executable is not None
        else discover_geometry_executable().expanduser().resolve()
    )
    if not geometry_cli.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI executable does not exist: {geometry_cli}")
    gmsh_executable = _resolve_gmsh(gmsh)

    input_directory = case_root / "input"
    results_directory = case_root / "results"
    events_directory = case_root / "events"
    source_directory = input_directory / "source_surface"
    cut_directory = input_directory / "generic_planar_cut"
    input_directory.mkdir(parents=True, exist_ok=True)
    results_directory.mkdir(parents=True, exist_ok=True)
    source_directory.mkdir(parents=True, exist_ok=True)
    refresh_implementation_event_directory(events_directory)
    if cut_directory.exists():
        shutil.rmtree(cut_directory)

    source_stl = source_directory / "pipe_bend_90_degree_source.stl"
    cut_stl = cut_directory / "closed_surface.stl"
    region_manifest = cut_directory / "region_manifest.json"
    cut_report_path = cut_directory / "cut_report.json"
    surface_validation_path = results_directory / "surface_validation.report.json"
    mesh = results_directory / "pipe_bend_90_degree.msh"
    mesh_report_path = mesh.with_suffix(".report.json")
    route_report_path = results_directory / "generic_planar_cut.route-report.json"

    for stale in (
        source_stl, cut_stl, region_manifest, cut_report_path,
        surface_validation_path, mesh, mesh_report_path, route_report_path,
        results_directory / "volume_mesh.events.jsonl",
    ):
        stale.unlink(missing_ok=True)

    source_command = [
        str(geometry_cli), "pipe-bend",
        "--output", str(source_stl),
        "--inlet-length", format(PORT_LENGTH, ".17g"),
        "--outlet-length", format(PORT_LENGTH, ".17g"),
    ]
    with ImplementationStageEvent(
        events_directory / "source_stl_generation.events.jsonl",
        "source_stl_generation", language="cpp",
        implementation_id=IMPLEMENTATION_ID, module="OneFLOW_Geometry_CLI",
    ):
        _run(source_command)
    if not source_stl.is_file() or source_stl.stat().st_size == 0:
        raise RuntimeError("Native C++ Pipe Bend source generator did not produce an STL")

    cut_command = [
        str(geometry_cli), "cut",
        "--input", str(source_stl),
        "--output-directory", str(cut_directory),
        "--inlet-point", "-1.5", "0", "0",
        "--inlet-normal", "1", "0", "0",
        "--outlet-point", "1.0", "2.5", "0",
        "--outlet-normal", "0", "1", "0",
        "--inlet-keep", "positive",
        "--outlet-keep", "negative",
        "--tolerance", "1.0e-8",
        "--units", "m",
    ]
    with ImplementationStageEvent(
        events_directory / "surface_cut.events.jsonl",
        "surface_cut", language="cpp",
        implementation_id=IMPLEMENTATION_ID, module="OneFLOW_Geometry_CLI",
    ):
        _run(cut_command)
    if not all(path.is_file() and path.stat().st_size > 0
               for path in (cut_stl, region_manifest, cut_report_path)):
        raise RuntimeError("Native C++ Generic Planar Cut did not produce its complete artifact set")

    inspection_command = [
        str(geometry_cli), "inspect-stl",
        "--input", str(cut_stl),
        "--output", str(surface_validation_path),
        "--events", str(events_directory / "surface_validation.events.jsonl"),
        "--implementation-id", IMPLEMENTATION_ID,
        "--stage-id", "surface_validation",
        "--topology-weld-tolerance", "1.0e-9",
    ]
    _run(inspection_command)
    inspection = json.loads(surface_validation_path.read_text(encoding="utf-8"))
    topology = inspection.get("topology", {})
    if (
        inspection.get("topology_assessment") != "evaluated"
        or topology.get("is_closed_genus_zero_shell") is not True
        or topology.get("has_consistent_outward_orientation") is not True
    ):
        raise RuntimeError("Native C++ surface validation rejected the cut Pipe Bend shell")

    volume_command = [
        str(geometry_cli), "mesh-stl-volume",
        "--stl", str(cut_stl),
        "--region-manifest", str(region_manifest),
        "--msh", str(mesh),
        "--gmsh", gmsh_executable,
        "--msh-version", "4.1",
        "--working-directory", str(case_root),
        "--report", str(mesh_report_path),
        "--events", str(results_directory / "volume_mesh.events.jsonl"),
        "--implementation-events", str(events_directory / "volume_mesh_generation.events.jsonl"),
        "--implementation-id", IMPLEMENTATION_ID,
        "--stage-id", "volume_mesh_generation",
        "--mesh-size-min", format(mesh_size, ".17g"),
        "--mesh-size-max", format(mesh_size, ".17g"),
        "--surface-angle-degrees", "40",
        "--curve-angle-degrees", "180",
    ]
    _run(volume_command)
    if not mesh.is_file() or mesh.stat().st_size == 0 or not mesh_report_path.is_file():
        raise RuntimeError("Native C++ STL volume mesher did not produce its mesh and report")
    mesh_report = json.loads(mesh_report_path.read_text(encoding="utf-8"))
    if (
        mesh_report.get("validated") is not True
        or mesh_report.get("status") != "success"
        or mesh_report.get("tetrahedral_topology", {}).get("tetrahedron_count", 0) <= 0
    ):
        raise RuntimeError("Native C++ STL volume-mesh report did not confirm a valid TETRA_4 mesh")

    cut_report = json.loads(cut_report_path.read_text(encoding="utf-8"))
    route_report = {
        "schema": "oneflow.pipe-bend-route-report",
        "version": 1,
        "geometry_variant": "90_degree",
        "geometry_source": "generic_planar_cut",
        "implementation": "native_cpp_source_native_cpp_cut_native_cpp_surface_validation_native_cpp_stl_volume_mesher",
        "validated": True,
        "source_stl": str(source_stl),
        "cut_surface_stl": str(cut_stl),
        "cut_report": cut_report,
        "surface_validation_report": inspection,
        "mesh": str(mesh),
        "native_volume_mesh_report": mesh_report,
    }
    route_report_path.write_text(
        json.dumps(route_report, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(f"PASS: Native C++ Pipe Bend Generic Planar Cut generated {mesh}", flush=True)
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=DEFAULT_MESH_SIZE)
    parser.add_argument("--executable", type=Path, help="prebuilt OneFLOW_Geometry_CLI executable")
    args = parser.parse_args()
    try:
        run_case(
            args.case_directory, gmsh=args.gmsh,
            mesh_size=args.mesh_size, executable=args.executable,
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError,
            subprocess.TimeoutExpired) as error:
        parser.exit(2, f"Native C++ Pipe Bend Generic Planar Cut failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
