#!/usr/bin/env python3
"""Hybrid Circular T-junction routes retaining Python surface processing and volume meshing."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
import subprocess
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[6]
AUTO = Path(__file__).resolve().parent
GEOMETRY = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/geometry/python"
for entry in (ROOT, AUTO, GEOMETRY):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from circular_tee_occ import OPERATING_MODES, export_surface
from cut_planes import build_circular_tee_cut_planes
from route_validation import validate_mesh as _validate_mesh
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
from tools.verification.implementation_events import ImplementationStageEvent


ROUTES = ("occ_to_stl", "manual_stl", "generic_planar_cut")
DEFAULT_MESH_SIZE = 3.0
GENERIC_SOURCE_TERMINAL_EXTENSION = 0.0
CUT_TOLERANCE = 1.0e-8


def _run(command: list[str], label: str, cwd: Path) -> dict:
    print(f"[{label}] starting", flush=True)
    try:
        result = subprocess.run(
            command, cwd=cwd, check=True, capture_output=True, text=True,
            timeout=600,
        )
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        detail = (
            getattr(error, "stderr", None)
            or getattr(error, "stdout", None)
            or str(error)
        )
        raise RuntimeError(f"{label} failed: {str(detail)[-8000:]}") from error
    if result.stdout:
        print(result.stdout[-4000:], end="" if result.stdout.endswith("\n") else "\n", flush=True)
    if result.stderr:
        print(result.stderr[-2000:], end="" if result.stderr.endswith("\n") else "\n", file=sys.stderr, flush=True)
    return {"stdout_tail": result.stdout[-4000:], "stderr_tail": result.stderr[-4000:]}



def _export_request_cpp(request: dict, executable: Path, label: str, events_directory: Path, implementation_id: str, stage_id: str) -> dict:
    output = Path(request["output"]).expanduser().resolve()
    request_path = output.parent / f"{output.stem}.surface_export_request.json"
    result_path = output.parent / f"{output.stem}.surface_export_result.json"
    request_path.write_text(
        json.dumps(request, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    with ImplementationStageEvent(
        events_directory / f"{stage_id}.events.jsonl", stage_id,
        language="cpp", implementation_id=implementation_id,
        module="OneFLOW_Geometry_CLI",
    ):
        _run(
            [str(executable), "export-tjunction", "--request", str(request_path),
             "--result", str(result_path)],
            label,
            ROOT,
        )
    if not result_path.is_file():
        raise RuntimeError(f"{label} did not write its result JSON: {result_path}")
    result = json.loads(result_path.read_text(encoding="utf-8"))
    if result.get("status") != "success":
        raise RuntimeError(f"{label} returned a non-success result")
    return result

def _native_cut_command(
    executable: Path, source_stl: Path, output_directory: Path,
    operating_mode: str,
) -> list[str]:
    planes = build_circular_tee_cut_planes()
    region_mapping = OPERATING_MODES[operating_mode]
    request = {
        "schema": "oneflow.generic-multi-plane-cut-request",
        "version": 1,
        "planes": planes,
        "region_assignments": [
            {
                "plane_name": plane["name"],
                "subregion_name": region_mapping[plane["name"]][1],
                "parent_region": region_mapping[plane["name"]][0],
            }
            for plane in planes
        ],
        "tolerance": CUT_TOLERANCE,
        "generate_caps": True,
    }
    output_directory.mkdir(parents=True, exist_ok=True)
    request_path = output_directory / "generic_plane_request.json"
    request_path.write_text(
        json.dumps(request, indent=2, sort_keys=True) + "\\n",
        encoding="utf-8",
    )
    return [
        str(executable), "cut-three",
        "--input", str(source_stl),
        "--output-directory", str(output_directory),
        "--request", str(request_path),
        "--operating-mode", operating_mode,
        "--units", "mm",
        "--export-request",
    ]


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
        raise ValueError(f"Unsupported native C++ circular T-junction route: {route}")
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported Circular T-junction operating mode: {operating_mode}")
    if not math.isfinite(mesh_size) or mesh_size <= 0.0:
        raise ValueError("mesh_size must be positive and finite")

    gmsh_executable = shutil.which(gmsh) or (
        str(Path(gmsh).expanduser().resolve())
        if Path(gmsh).expanduser().is_file() else None
    )
    if not gmsh_executable:
        raise FileNotFoundError(f"Gmsh executable was not found: {gmsh}")
    geometry_cli = (executable or discover_geometry_executable()).expanduser().resolve()
    if not geometry_cli.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI executable does not exist: {geometry_cli}")

    root = Path(case_directory).expanduser().resolve()
    if root == ROOT or ROOT in root.parents:
        raise ValueError("Generated Circular T-junction assets must stay outside the source tree.")
    inputs, results = root / "input", root / "results"
    inputs.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    events_directory = root / "events"
    events_directory.mkdir(parents=True, exist_ok=True)
    implementation_id = f"stl_to_gmsh.circular_duct.{route}"

    generic = route == "generic_planar_cut"
    extension = GENERIC_SOURCE_TERMINAL_EXTENSION if generic else 0.0
    curvature_sizing = not generic
    source_stem = "generic_planar_cut_source" if generic else (
        "circular_tee_manual" if route == "manual_stl" else "circular_tee_occ"
    )
    source_stl = inputs / f"{source_stem}.stl"
    source_msh = inputs / f"{source_stem}.surface.msh"
    source_geo = inputs / f"{source_stem}.geo"
    mesh = results / "circular_tee.msh"
    route_report_path = results / "circular_tee.route-report.json"
    cut_directory = inputs / "generic_planar_cut"

    for stale in (
        source_stl, source_msh, source_geo, source_stl.with_suffix(".geometry.json"),
        inputs / "region_manifest.json", mesh, mesh.with_suffix(".report.json"),
        route_report_path,
    ):
        stale.unlink(missing_ok=True)
    if generic and cut_directory.exists():
        shutil.rmtree(cut_directory)

    timings: dict[str, float] = {}
    started = time.perf_counter()
    native_geometry_command = [
        str(geometry_cli), "circular-tee-occ-surface",
        "--geometry-output", str(source_geo),
        "--output", str(source_msh),
        "--gmsh", gmsh_executable,
        "--mesh-size", str(mesh_size),
        "--operating-mode", operating_mode,
        "--terminal-extension", str(extension),
        "--mesh-size-from-curvature", "true" if curvature_sizing else "false",
    ]
    with ImplementationStageEvent(
        events_directory / "source_geometry_generation.events.jsonl", "source_geometry_generation",
        language="cpp", implementation_id=implementation_id,
        module="OneFLOW_Geometry_CLI",
    ):
        native_geometry_execution = _run(
            native_geometry_command,
            "Native C++ OCC source-surface generation",
            ROOT,
        )
    if not source_msh.is_file() or source_msh.stat().st_size == 0:
        raise RuntimeError(f"Native C++ OCC source MSH2 is missing or empty: {source_msh}")
    timings["native_cpp_occ_surface_generation"] = time.perf_counter() - started

    started = time.perf_counter()
    with ImplementationStageEvent(
        events_directory / "source_surface_export_preparation.events.jsonl", "source_surface_export_preparation",
        language="python", implementation_id=implementation_id,
        module="circular_tee_occ.export_surface",
    ):
        source_export = export_surface(
            source_msh, source_stl, operating_mode, refinement_levels=0,
            exporter=lambda request: _export_request_cpp(
                request, geometry_cli, "Native C++ source-surface export",
                events_directory, implementation_id, "source_surface_export",
            ),
        )
    timings["shared_t_junction_source_surface_export"] = time.perf_counter() - started
    print(
        "Native C++ T-junction exporter wrote the source closed STL and its "
        "checksum-bound regions and named port subregions.",
        flush=True,
    )

    cut_report = None
    cut_command = None
    cut_execution = None
    final_export = source_export
    final_geometry_manifest = Path(source_export["geometry_manifest"])
    final_region_manifest = Path(source_export["region_manifest"])
    volume_surface = Path(source_export["stl"])

    if generic:
        started = time.perf_counter()
        cut_directory.mkdir(parents=True, exist_ok=True)
        cut_command = _native_cut_command(
            geometry_cli, source_stl, cut_directory, operating_mode,
        )
        with ImplementationStageEvent(
            events_directory / "surface_cut.events.jsonl", "surface_cut",
            language="cpp", implementation_id=implementation_id,
            module="OneFLOW_Geometry_CLI",
        ):
            cut_execution = _run(
                cut_command,
                "Native C++ generic three-plane STL cut",
                ROOT,
            )
        timings["native_cpp_three_plane_cut"] = time.perf_counter() - started

        cut_report_path = cut_directory / "cut_report.json"
        export_request_path = cut_directory / "surface_export_request.json"
        if not cut_report_path.is_file() or not export_request_path.is_file():
            raise RuntimeError(
                "Native C++ three-plane cutter did not create its report and "
                "shared-exporter request"
            )
        cut_report = json.loads(cut_report_path.read_text(encoding="utf-8"))
        if cut_report.get("analytic_geometry_metadata_read") is not False:
            raise RuntimeError("Generic Planar Cut must not read analytic geometry metadata")
        if cut_report.get("source_region_manifest_read") is not False:
            raise RuntimeError("Generic Planar Cut must treat its source STL as blind input")
        if cut_report.get("artifacts") != {
            "surface_export_request": "surface_export_request.json"
        }:
            raise RuntimeError(
                "Native C++ cutter must emit only the raw export request; "
                "final STL/region serialization belongs to the public exporter"
            )

        started = time.perf_counter()
        export_result_path = cut_directory / "surface_export_result.json"
        with ImplementationStageEvent(
            events_directory / "cut_surface_export.events.jsonl", "cut_surface_export",
            language="cpp", implementation_id=implementation_id,
            module="OneFLOW_Geometry_CLI",
        ):
            _run(
                [str(geometry_cli), "export-tjunction",
                 "--request", str(export_request_path),
                 "--result", str(export_result_path)],
                "Native C++ generic-cut surface export",
                ROOT,
            )
        if not export_result_path.is_file():
            raise RuntimeError("Native C++ T-junction exporter did not write its result JSON")
        exported_result = json.loads(export_result_path.read_text(encoding="utf-8"))
        if exported_result.get("status") != "success":
            raise RuntimeError("Native C++ T-junction exporter did not accept the cut request")
        volume_surface = Path(exported_result["stl"]).expanduser().resolve()
        final_region_manifest = Path(exported_result["region_manifest"]).expanduser().resolve()
        final_geometry_manifest = volume_surface.with_suffix(".geometry.json")
        if not volume_surface.is_file() or not final_region_manifest.is_file():
            raise RuntimeError("Public T-junction exporter did not create the cut STL and region manifest")

        def _sha256(path: Path) -> str:
            return hashlib.sha256(path.read_bytes()).hexdigest()

        geometry_manifest = {
            "schema": "oneflow.generated-geometry",
            "version": 1,
            "geometry": "circular_duct_t_junction",
            "geometry_source": "generic_planar_cut",
            "operating_mode": operating_mode,
            "units": "mm",
            "parameters": {
                "main_radius": 10.0,
                "branch_radius": 8.0,
                "main_length": 60.0,
                "branch_length_from_main_axis": 40.0,
                "main_x_min": -30.0,
                "main_x_max": 30.0,
                "branch_z_min": 0.0,
                "branch_z_max": 40.0,
                "main_axis": "+X",
                "branch_axis": "+Z",
                "junction": "OpenCASCADE BooleanUnion of intersecting cylinders",
            },
            "generator": {
                "kind": "native_cpp_stl_surface_cut",
                "method": "three_plane_blind_input",
                "export_contract": "oneflow.tjunction-surface-export-request",
            },
            "source_surface": {
                "file": source_stl.name,
                "sha256": _sha256(source_stl),
            },
            "source_surface_mesh": {
                "file": source_msh.name,
                "sha256": _sha256(source_msh),
            },
            "cut_report": {
                "file": cut_report_path.name,
                "sha256": _sha256(cut_report_path),
            },
            "region_manifest": final_region_manifest.name,
            "stl_file": volume_surface.name,
            "stl_sha256": _sha256(volume_surface),
            "surface": exported_result["surface"],
        }
        final_geometry_manifest.write_text(
            json.dumps(geometry_manifest, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        final_export = {
            "stl": volume_surface,
            "region_manifest": final_region_manifest,
            "geometry_manifest": final_geometry_manifest,
            "surface": exported_result["surface"],
        }
        timings["shared_t_junction_cut_surface_export"] = time.perf_counter() - started

    started = time.perf_counter()
    with ImplementationStageEvent(
        events_directory / "volume_mesh_generation.events.jsonl", "volume_mesh_generation",
        language="python", implementation_id=implementation_id,
        module="grid.stl_to_gmsh.generate_volume_mesh",
    ):
        volume_report = generate_volume_mesh(
            volume_surface, mesh, gmsh_executable, mesh_size, mesh_size,
            region_surface_topology="reparametrize",
            gmsh_timeout_seconds=600,
        )
    timings["shared_region_aware_volume_meshing"] = time.perf_counter() - started
    if volume_report.get("validated") is not True:
        raise RuntimeError(
            f"Native C++ {route} Circular T-junction failed the shared volume-mesh contract; "
            f"see {mesh.with_suffix('.report.json')}"
        )

    with ImplementationStageEvent(
        events_directory / "mesh_validation.events.jsonl", "mesh_validation",
        language="python", implementation_id=implementation_id,
        module="route_validation.validate_mesh",
    ):
        summary = _validate_mesh(mesh, route, operating_mode)
    report = {
        "schema": "oneflow.circular-tee.route-validation",
        "version": 1,
        "route": route,
        "implementation": "native_cpp_geometry",
        "geometry_source": "occ_to_stl" if route == "manual_stl" else route,
        "geometry_variant": "circular_duct",
        "geometry_input_policy": (
            "temporary_occ_to_stl_alias" if route == "manual_stl" else
            "blind_input_no_geometry_metadata" if generic else "route_native_geometry"
        ),
        "operating_mode": operating_mode,
        "geometry_file": str(source_geo),
        "native_geometry_command": native_geometry_command,
        "native_geometry_execution": native_geometry_execution,
        "cut_command": cut_command,
        "source_surface_mesh": str(source_msh),
        "source_surface_file": str(source_stl),
        "surface_file": str(volume_surface),
        "geometry_manifest": str(final_geometry_manifest),
        "region_manifest": str(final_region_manifest),
        "surface_export": {
            "stl": str(final_export["stl"]),
            "geometry_manifest": str(final_geometry_manifest),
            "region_manifest": str(final_region_manifest),
            "surface": final_export["surface"],
        },
        "source_surface_export": {
            "stl": str(source_export["stl"]),
            "geometry_manifest": str(source_export["geometry_manifest"]),
            "region_manifest": str(source_export["region_manifest"]),
            "surface": source_export["surface"],
        },
        "cut_report": cut_report,
        "cut_execution": cut_execution,
        "mesh_file": str(mesh),
        "mesh_summary": summary,
        "geometry_metrics": final_export["surface"],
        "volume_mesh_report": str(mesh.with_suffix(".report.json")),
        "volume_mesh_validation": volume_report,
        "stage_timings_seconds": timings,
        "geometry_parameters": {
            "units": "mm", "main_radius": 10.0, "branch_radius": 8.0,
            "main_length": 60.0, "branch_length": 40.0,
            "source_terminal_extension": extension,
        },
        "surface_remeshing": {
            "applies": True,
            "method": (
                "OCC source STL + native blind-input three-plane cut + shared "
                "region-aware STL remesher" if generic else
                "Temporary Manual STL alias: OCC surface discretization/export + "
                "shared region-aware STL remesher" if route == "manual_stl" else
                "OCC surface discretization/export + shared region-aware STL remesher"
            ),
            "target_mesh_size": mesh_size,
            "length_units": "mm",
            "generic_source_surface_mesh_size": mesh_size if generic else None,
            "requested_volume_mesh_size": mesh_size,
            "effective_volume_mesh_size_min": mesh_size,
            "effective_volume_mesh_size": mesh_size,
            "region_surface_topology": "reparametrize",
            "wall_remeshing_strategy": None,
            "wall_remeshing": None,
            "wall_remeshing_artifacts": None,
        },
        "validated": True,
    }
    route_report_path.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    print(f"PASS: native C++ circular T-junction {route} mesh validated: {mesh}", flush=True)
    return mesh


def main(route: str) -> int:
    parser = argparse.ArgumentParser(description=f"Run native C++ circular T-junction {route}.")
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=DEFAULT_MESH_SIZE)
    parser.add_argument(
        "--operating-mode", choices=tuple(OPERATING_MODES),
        default="main_left_branch_inlets",
    )
    parser.add_argument("--executable", type=Path, help="prebuilt OneFLOW_Geometry_CLI executable")
    args = parser.parse_args()
    try:
        run_case(
            route, args.case_directory, gmsh=args.gmsh, mesh_size=args.mesh_size,
            operating_mode=args.operating_mode, executable=args.executable,
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError,
            subprocess.TimeoutExpired) as error:
        parser.exit(2, f"Native C++ Circular T-junction {route} failed: {error}\n")
    return 0
