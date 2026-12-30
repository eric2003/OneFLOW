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
from grid.stl_import.reader import read_stl
from grid.stl_import.surface_cut import cut_closed_surface_by_planes
from grid.stl_to_gmsh.converter import validate_closed_genus_zero_surface
from cut_planes import build_circular_tee_cut_planes
from route_validation import validate_mesh as _validate_mesh
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
from tools.verification.implementation_events import (
    ImplementationStageEvent, prepare_implementation_event_directory,
)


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
    operating_mode: str, events_file: Path | None = None,
    export_events_file: Path | None = None,
) -> list[str]:
    planes = build_circular_tee_cut_planes()
    region_mapping = OPERATING_MODES[operating_mode]
    request = {
        "schema": "oneflow.generic-multi-plane-cut-request",
        "version": 1,
        "planes": [
            {
                **plane,
                "boundary": {
                    "subregion_name": region_mapping[plane["name"]][1],
                    "parent_region": region_mapping[plane["name"]][0],
                },
            }
            for plane in planes
        ],
        "case_metadata": {
            "cut_inset_diameter_factor": 0.0,
            "geometry_parameters": {
                "main_diameter": 20.0,
                "branch_diameter": 16.0,
                "main_inlet_length": 30.0,
                "main_outlet_length": 30.0,
                "branch_inlet_length": 40.0,
            },
        },
        "tolerance": CUT_TOLERANCE,
        "generate_caps": True,
    }
    output_directory.mkdir(parents=True, exist_ok=True)
    request_path = output_directory / "generic_plane_request.json"
    request_path.write_text(
        json.dumps(request, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    command = [
        str(executable), "cut-three",
        "--input", str(source_stl),
        "--output-directory", str(output_directory),
        "--request", str(request_path),
        "--stage-id", "surface_cut",
        "--operating-mode", operating_mode,
        "--units", "mm",
    ]
    if events_file is not None:
        command.extend(("--events", str(events_file)))
    if export_events_file is not None:
        command.extend(("--export-events", str(export_events_file)))
    return command



def _triangle_area_sum(triangles: list[tuple]) -> float:
    total = 0.0
    for triangle in triangles:
        a, b, c = triangle
        ab = tuple(b[i] - a[i] for i in range(3))
        ac = tuple(c[i] - a[i] for i in range(3))
        cross = (
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        )
        total += 0.5 * math.sqrt(sum(value * value for value in cross))
    return total


def _run_python_cut_reference(
    source_stl: Path,
    reference_directory: Path,
    operating_mode: str,
    events_directory: Path,
    implementation_id: str,
) -> dict:
    """Execute the Python multi-plane kernel as a real Hybrid reference stage."""
    reference_directory.mkdir(parents=True, exist_ok=True)
    reference_path = reference_directory / "python_cut_reference.json"
    with ImplementationStageEvent(
        events_directory / "python_surface_cut_reference.events.jsonl",
        "python_surface_cut_reference",
        language="python",
        implementation_id=implementation_id,
        module="grid.stl_import.surface_cut.cut_closed_surface_by_planes",
    ):
        source = read_stl(source_stl)
        planes = build_circular_tee_cut_planes()
        result = cut_closed_surface_by_planes(
            source, planes, tolerance=CUT_TOLERANCE, generate_caps=True,
        )
        topology = validate_closed_genus_zero_surface(
            result["closed_triangles"], CUT_TOLERANCE,
        )
        reference = {
            "schema": "oneflow.hybrid.python-cut-reference",
            "version": 1,
            "source_stl": str(source_stl),
            "operating_mode": operating_mode,
            "tolerance": CUT_TOLERANCE,
            "closed_surface_is_closed": result["closed_surface_is_closed"],
            "closed_triangle_count": len(result["closed_triangles"]),
            "signed_volume": topology["signed_volume"],
            "euler_characteristic": topology["euler_characteristic"],
            "planes": {
                name: {
                    "loop_vertex_count": record["loop_vertex_count"],
                    "cap_triangle_count": record["cap_triangle_count"],
                    "cap_reused": record["cap_reused"],
                    "cap_generated": record["cap_generated"],
                    "cap_area": _triangle_area_sum(result["cap_triangles"][name]),
                }
                for name, record in result["planes"].items()
            },
        }
        if not reference["closed_surface_is_closed"]:
            raise RuntimeError("Python reference cut did not produce a closed surface")
        if reference["euler_characteristic"] != 2:
            raise RuntimeError("Python reference cut is not a genus-zero shell")
        reference_path.write_text(
            json.dumps(reference, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
    return reference


def _compare_python_cpp_cut_results(
    python_reference: dict,
    cpp_report: dict,
    cpp_manifest: dict,
    cpp_output_directory: Path,
) -> dict:
    """Compare geometry/topology contracts without requiring facet ordering parity."""
    if cpp_report.get("closed_surface_is_closed") is not True:
        raise RuntimeError("C++ cut report does not certify a closed surface")
    cpp_topology = cpp_report.get("topology", {})
    if cpp_topology.get("euler_characteristic") != 2:
        raise RuntimeError("C++ cut result is not a genus-zero shell")
    cpp_planes = cpp_manifest.get("cutting_planes", {})
    if set(cpp_planes) != set(python_reference["planes"]):
        raise RuntimeError("Python and C++ cut results contain different plane names")

    comparisons = {}
    for name, python_plane in python_reference["planes"].items():
        cpp_plane = cpp_planes[name]
        if cpp_plane.get("boundary_loop_vertex_count") != python_plane["loop_vertex_count"]:
            raise RuntimeError(
                f"{name}: Python/C++ boundary-loop vertex counts differ "
                f"({python_plane['loop_vertex_count']} vs "
                f"{cpp_plane.get('boundary_loop_vertex_count')})"
            )
        cpp_reused = cpp_plane.get("cap_reused_from_source")
        if cpp_reused is not python_plane["cap_reused"]:
            raise RuntimeError(
                f"{name}: Python/C++ disagree on source-cap reuse "
                f"({python_plane['cap_reused']} vs {cpp_reused})"
            )
        cap_file = cpp_plane.get("cap_file")
        if not cap_file:
            raise RuntimeError(f"{name}: C++ manifest has no exported cap file")
        cpp_cap_area = _triangle_area_sum(read_stl(cpp_output_directory / cap_file))
        area_tolerance = max(1.0e-8, python_plane["cap_area"] * 1.0e-7)
        if abs(python_plane["cap_area"] - cpp_cap_area) > area_tolerance:
            raise RuntimeError(
                f"{name}: Python/C++ cap areas differ beyond tolerance "
                f"({python_plane['cap_area']} vs {cpp_cap_area}; tol={area_tolerance})"
            )
        comparisons[name] = {
            "loop_vertex_count": python_plane["loop_vertex_count"],
            "cap_reused": python_plane["cap_reused"],
            "python_cap_triangle_count": python_plane["cap_triangle_count"],
            "cpp_cap_triangle_count": cpp_plane.get("cap_triangle_count"),
            "python_cap_area": python_plane["cap_area"],
            "cpp_cap_area": cpp_cap_area,
            "cap_area_absolute_difference": abs(python_plane["cap_area"] - cpp_cap_area),
        }

    python_volume = float(python_reference["signed_volume"])
    cpp_volume = float(cpp_report["closed_surface_signed_volume"])
    volume_tolerance = max(1.0e-8, abs(python_volume) * 1.0e-7)
    if abs(python_volume - cpp_volume) > volume_tolerance:
        raise RuntimeError(
            "Python/C++ closed-surface signed volumes differ beyond tolerance: "
            f"{python_volume} vs {cpp_volume} (tol={volume_tolerance})"
        )
    return {
        "passed": True,
        "comparison_policy": (
            "same plane loops and source-cap decisions; cap-area and signed-volume "
            "parity; facet and triangulation ordering are not required"
        ),
        "python_signed_volume": python_volume,
        "cpp_signed_volume": cpp_volume,
        "signed_volume_absolute_difference": abs(python_volume - cpp_volume),
        "signed_volume_tolerance": volume_tolerance,
        "planes": comparisons,
    }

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
    prepare_implementation_event_directory(events_directory)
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
        raise RuntimeError(f"Native C++ OCC source MSH 4.1 is missing or empty: {source_msh}")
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

    python_cut_reference = None
    cut_parity = None
    if generic:
        started = time.perf_counter()
        cut_directory.mkdir(parents=True, exist_ok=True)
        # Both production kernels execute in Hybrid: Python creates an
        # independent reference, while native C++ produces the downstream STL.
        python_cut_reference = _run_python_cut_reference(
            source_stl,
            cut_directory / "python_reference",
            operating_mode,
            events_directory,
            implementation_id,
        )
        timings["python_reference_plane_set_cut"] = time.perf_counter() - started
        started = time.perf_counter()
        cut_command = _native_cut_command(
            geometry_cli, source_stl, cut_directory, operating_mode,
            events_directory / "surface_cut.events.jsonl",
            events_directory / "cut_surface_export.events.jsonl",
        )
        cut_execution = _run(
            cut_command,
            "Native C++ generic three-plane STL cut",
            ROOT,
        )
        timings["native_cpp_plane_set_cut_and_export"] = time.perf_counter() - started

        cut_report_path = cut_directory / "cut_report.json"
        volume_surface = cut_directory / "closed_surface.stl"
        final_region_manifest = cut_directory / "region_manifest.json"
        if not all(path.is_file() and path.stat().st_size > 0 for path in (
            cut_report_path, volume_surface, final_region_manifest,
        )):
            raise RuntimeError(
                "Native C++ PlaneSet cut/export did not create its report, closed STL, "
                "and region manifest"
            )
        cut_report = json.loads(cut_report_path.read_text(encoding="utf-8"))
        cut_manifest = json.loads(final_region_manifest.read_text(encoding="utf-8"))
        cut_parity = _compare_python_cpp_cut_results(
            python_cut_reference, cut_report, cut_manifest, cut_directory,
        )
        if cut_report.get("analytic_geometry_metadata_read") is not False:
            raise RuntimeError("Generic Planar Cut must not read analytic geometry metadata")
        if cut_report.get("source_region_manifest_read") is not False:
            raise RuntimeError("Generic Planar Cut must treat its source STL as blind input")
        if cut_report.get("request_json") is None:
            raise RuntimeError("Native C++ shared exporter did not record its canonical plane request")

        def _sha256(path: Path) -> str:
            return hashlib.sha256(path.read_bytes()).hexdigest()

        surface_summary = {
            "triangle_count": cut_report["closed_surface_triangle_count"],
            "region_triangle_counts": {
                name: record["triangle_count"]
                for name, record in cut_manifest["regions"].items()
            },
            "port_subregion_triangle_counts": {
                name: record["triangle_count"]
                for name, record in cut_manifest["subregions"].items()
            },
        }
        final_geometry_manifest = volume_surface.with_suffix(".geometry.json")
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
                "export_contract": "oneflow.generic-multi-plane-cut-request",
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
            "surface": surface_summary,
        }
        final_geometry_manifest.write_text(
            json.dumps(geometry_manifest, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        final_export = {
            "stl": volume_surface,
            "region_manifest": final_region_manifest,
            "geometry_manifest": final_geometry_manifest,
            "surface": surface_summary,
        }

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
        "implementation": (\n            "hybrid_python_reference_native_cpp_cut" if generic\n            else "native_cpp_geometry"\n        ),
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
        "python_cut_reference": python_cut_reference,
        "python_cpp_cut_parity": cut_parity,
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
