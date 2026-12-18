#!/usr/bin/env python3
"""Native C++ OCC source generation and native three-port blind-input STL cutting."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[8]
PARENT = Path(__file__).resolve().parents[2]
ROUTE_DIR = Path(__file__).resolve().parents[1]
IMPLEMENTATION_DIR = Path(__file__).resolve().parent
for item in (ROOT, PARENT, ROUTE_DIR, IMPLEMENTATION_DIR):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

# The native geometry CLI uses this Python extractor to export the OCC
# source mesh and its named surface groups. Keep this route-local: the shared
# C++ runner no longer owns route-specific extractor paths.
EXTRACTOR = (
    ROOT
    / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall"
    / "geometry/python/generate_pipe_tee.py"
)

from tools.verification.implementation_events import ImplementationStageEvent
from grid.stl_import.reader import read_stl
from grid.stl_import.validation import analyze_surface
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
from run_case import (
    CUT_INSET_DIAMETER_FACTOR,
    CUT_TOLERANCE,
    DEFAULT_SOURCE_SURFACE_MESH_SIZE,
    DEFAULT_VOLUME_MESH_SIZE,
    _sha256,
    build_cut_planes,
    build_geometry_contract,
    _validate_mesh,
)

ROUTE = "generic_planar_cut"
VOLUME_TOPOLOGY = "classify_reparametrize"


def _run(command: list[str], label: str, cwd: Path) -> dict:
    try:
        result = subprocess.run(
            command, check=True, capture_output=True, text=True,
            cwd=cwd, timeout=600,
        )
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        detail = (
            getattr(error, "stderr", None)
            or getattr(error, "stdout", None)
            or str(error)
        )
        raise RuntimeError(f"{label} failed: {str(detail)[-8000:]}") from error
    for output_stream in (result.stdout, result.stderr):
        for output_line in output_stream.splitlines():
            if "[IMPLEMENTATION]" in output_line:
                print(output_line, flush=True)
    return {
        "stdout_tail": result.stdout[-4000:],
        "stderr_tail": result.stderr[-4000:],
    }


def _native_cut_command(
    geometry_cli: Path,
    source_stl: Path,
    output_directory: Path,
    planes: list[dict],
    operating_mode: str,
    events_file: Path | None = None,
) -> list[str]:
    by_name = {plane["name"]: plane for plane in planes}
    command = [
        str(geometry_cli), "cut-three",
        "--input", str(source_stl),
        "--output-directory", str(output_directory),
        "--operating-mode", operating_mode,
        "--tolerance", str(CUT_TOLERANCE),
        "--units", "m",
    ]
    if events_file is not None:
        command.extend(("--events", str(events_file)))
    for name in ("main_left", "main_right", "branch"):
        plane = by_name[name]
        option = name.replace("_", "-")
        command.extend((f"--{option}-point", *(str(value) for value in plane["point"])))
        command.extend((f"--{option}-normal", *(str(value) for value in plane["normal"])))
        command.extend((
            f"--{option}-keep",
            "positive" if plane["keep_positive"] else "negative",
        ))
    return command


def run_case(
    case_directory: Path,
    *,
    gmsh: str,
    volume_mesh_size: float = DEFAULT_VOLUME_MESH_SIZE,
    source_surface_mesh_size: float = DEFAULT_SOURCE_SURFACE_MESH_SIZE,
    cut_inset_diameter_factor: float = CUT_INSET_DIAMETER_FACTOR,
    operating_mode: str = "main_left_branch_inlets",
    executable: Path | None = None,
) -> Path:
    case_root = Path(case_directory).expanduser().resolve()
    if case_root == ROOT or ROOT in case_root.parents:
        raise ValueError("Generated T-junction assets must stay outside the OneFLOW source tree.")
    if (not math.isfinite(volume_mesh_size) or volume_mesh_size <= 0.0
            or not math.isfinite(source_surface_mesh_size) or source_surface_mesh_size <= 0.0):
        raise ValueError("source_surface_mesh_size and volume_mesh_size must be positive and finite")
    if not math.isfinite(cut_inset_diameter_factor) or cut_inset_diameter_factor < 0.0:
        raise ValueError("cut_inset_diameter_factor must be finite and non-negative")

    gmsh_executable = shutil.which(gmsh) or (
        str(Path(gmsh).expanduser().resolve())
        if Path(gmsh).expanduser().is_file() else None
    )
    if not gmsh_executable:
        raise FileNotFoundError(f"Gmsh executable was not found: {gmsh}")
    geometry_cli = (executable or discover_geometry_executable()).expanduser().resolve()
    if not geometry_cli.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI executable does not exist: {geometry_cli}")

    inputs = case_root / "input"
    results = case_root / "results"
    inputs.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    source_stl = inputs / "oecd_nea_vattenfall_generic_source.stl"
    source_geo = source_stl.with_suffix(".geo")
    source_msh = source_stl.with_suffix(".surface.msh")
    planes_file = inputs / "generic_planar_cut_planes.json"
    cut_directory = inputs / "generic_planar_cut"
    mesh = results / "pipe_tee_oecd_nea_vattenfall.msh"
    route_report_path = results / "oecd_nea_vattenfall_generic_planar_cut.route-report.json"
    events_directory = case_root / "events"
    print("[IMPLEMENTATION] route=generic_planar_cut classification=Hybrid languages=CPP,PYTHON", flush=True)
    if events_directory.exists():
        shutil.rmtree(events_directory)
    events_directory.mkdir(parents=True, exist_ok=True)

    for stale in (
        source_stl, source_geo, source_msh, source_stl.with_suffix(".geometry.json"),
        inputs / "region_manifest.json", mesh, mesh.with_suffix(".geo"),
        mesh.with_suffix(".report.json"), route_report_path, planes_file,
    ):
        stale.unlink(missing_ok=True)
    if cut_directory.exists():
        shutil.rmtree(cut_directory)

    benchmark_path = PARENT / "benchmark.json"
    benchmark = json.loads(benchmark_path.read_text(encoding="utf-8"))
    geometry = benchmark["geometry"]
    planes = build_cut_planes(operating_mode, cut_inset_diameter_factor)
    planes_document = {
        "schema": "oneflow.generic-multi-plane-cut-request",
        "version": 1,
        "planes": planes,
        "tolerance": CUT_TOLERANCE,
    }
    planes_file.write_text(
        json.dumps(planes_document, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    stage_timings: dict[str, float] = {}
    print("Generating OECD/NEA-Vattenfall source STL with native C++ OCC...", flush=True)
    started = time.perf_counter()
    source_command = [
        str(geometry_cli), "oecd-nea-vattenfall-tee",
        "--output", str(source_stl),
        "--gmsh", gmsh_executable,
        "--python", sys.executable,
        "--extractor", str(EXTRACTOR),
        "--mesh-size", str(source_surface_mesh_size),
        "--main-diameter", str(geometry["main_pipe"]["inner_diameter"]),
        "--branch-diameter", str(geometry["branch_pipe"]["inner_diameter"]),
        "--main-inlet-length", str(geometry["main_pipe"]["inlet_length"]),
        "--main-outlet-length", str(geometry["main_pipe"]["outlet_length"]),
        "--branch-inlet-length", str(geometry["branch_pipe"]["inlet_length"]),
        "--operating-mode", operating_mode,
        "--events", str(events_directory / "source_stl_generation.events.jsonl"),
    ]
    _run(source_command, "Native C++ OCC source generation", ROOT)
    if not source_stl.is_file() or source_stl.stat().st_size == 0:
        raise RuntimeError(f"Native C++ source STL is missing or empty: {source_stl}")
    stage_timings["native_cpp_source_generation"] = time.perf_counter() - started

    print("Cutting all three OECD ports with the native C++ STL cutter...", flush=True)
    cut_directory.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    cut_command = _native_cut_command(
        geometry_cli, source_stl, cut_directory, planes, operating_mode,
        events_directory / "three_plane_cut.events.jsonl",
    )
    cut_execution = _run(
        cut_command,
        "Native C++ three-plane STL cut",
        ROOT,
    )
    stage_timings["native_cpp_surface_cut"] = time.perf_counter() - started

    cut_stl = cut_directory / "closed_surface.stl"
    cut_report_path = cut_directory / "cut_report.json"
    manifest_path = cut_directory / "region_manifest.json"
    surface_validation_report_path = cut_directory / "surface_validation.report.json"
    with ImplementationStageEvent(
        events_directory / "surface_validation.events.jsonl",
        "surface_validation",
        language="python",
    ):
        for required in (cut_stl, manifest_path, cut_report_path):
            if not required.is_file() or required.stat().st_size == 0:
                raise RuntimeError(f"Native C++ cut validation input is missing or empty: {required}")
        cut_report = json.loads(cut_report_path.read_text(encoding="utf-8"))
        cut_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        cut_surface_validation = analyze_surface(read_stl(cut_stl))
        if (
            cut_report.get("analytic_geometry_metadata_read") is not False
            or cut_report.get("source_region_manifest_read") is not False
            or cut_report.get("closed_surface_is_closed") is not True
            or cut_surface_validation.get("status") != "valid"
            or cut_surface_validation.get("closed") is not True
            or cut_surface_validation.get("edge_manifold") is not True
            or cut_surface_validation.get("consistently_oriented") is not True
            or cut_surface_validation.get("connected_component_count") != 1
        ):
            raise RuntimeError(
                "Native C++ three-plane cut failed its blind-input closed-shell validation"
            )
        if set(cut_manifest.get("regions", {})) != {"wall", "inflow", "outflow"}:
            raise RuntimeError("Native C++ three-plane cutter did not produce wall/inflow/outflow regions")
        expected_subregions = {
            plane["subregion"]: plane["parent_region"] for plane in planes
        }
        actual_subregions = {
            name: record.get("parent_region")
            for name, record in cut_manifest.get("subregions", {}).items()
        }
        if actual_subregions != expected_subregions:
            raise RuntimeError(
                "Native C++ three-plane cutter port subregions do not match the selected operating mode"
            )
        for region_name, record in cut_manifest["regions"].items():
            if int(record.get("triangle_count", 0)) <= 0:
                raise RuntimeError(f"Native C++ three-plane cutter produced an empty {region_name} region")
        if cut_manifest.get("closed_surface_sha256") != _sha256(cut_stl):
            raise RuntimeError("Native C++ three-plane region manifest has a stale closed-surface checksum")
        validation_report = {
            "schema": "oneflow.surface-validation-report",
            "version": 1,
            "status": "PASS",
            "implementation_id": "oecd_nea_vattenfall.generic_planar_cut",
            "stage_id": "surface_validation",
            "language": "python",
            "blind_input": {
                "analytic_geometry_metadata_read": False,
                "source_region_manifest_read": False,
            },
            "closed_surface": {
                "file": str(cut_stl),
                "sha256": _sha256(cut_stl),
                "topology": cut_surface_validation,
            },
            "regions": cut_manifest.get("regions", {}),
            "subregions": cut_manifest.get("subregions", {}),
            "manifest_validation": "PASS",
        }
        surface_validation_report_path.write_text(
            json.dumps(validation_report, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
    stage_timings["native_cpp_cut_validation"] = time.perf_counter() - started

    geometry_contract = build_geometry_contract()
    print("Reconstructing and tetrahedralizing the native C++ cut shell...", flush=True)
    started = time.perf_counter()
    with ImplementationStageEvent(events_directory / "volume_mesh_generation.events.jsonl",
                                   "volume_mesh_generation"):
        volume_report = generate_volume_mesh(
            cut_stl,
            mesh,
            gmsh_executable,
            volume_mesh_size,
            volume_mesh_size,
            gmsh_algorithm_3d=10,
            region_surface_topology=VOLUME_TOPOLOGY,
            gmsh_timeout_seconds=600,
            geometry_contract=geometry_contract,
        )
        if volume_report.get("validated") is not True:
            raise RuntimeError("Native C++ Generic Planar Cut failed the shared region-aware volume-mesh contract")
        summary = _validate_mesh(mesh, geometry_contract)
    stage_timings["volume_mesh_generation"] = time.perf_counter() - started

    source_geometry_manifest = json.loads(
        source_stl.with_suffix(".geometry.json").read_text(encoding="utf-8")
    )
    print("Native C++ Generic Planar Cut stage timings (seconds):", flush=True)
    for stage_name, elapsed in stage_timings.items():
        print(f"  {stage_name}: {elapsed:.3f}", flush=True)
    print(f"  source_surface_triangles: {source_geometry_manifest['surface']['triangle_count']}", flush=True)
    print(f"  final_surface_triangles: {summary['triangle_elements']}", flush=True)
    print(f"  final_tetrahedra: {summary['tetrahedron_elements']}", flush=True)

    report = {
        "schema": "oneflow.oecd-nea-vattenfall-tjunction.route-validation",
        "version": 1,
        "route": ROUTE,
        "implementation": "native_cpp_occ_source_and_native_cpp_three_plane_cutter",
        "geometry_source": "native C++ OCC source shell + blind-input native C++ three-plane cut",
        "geometry_variant": "oecd_nea_vattenfall",
        "operating_mode": operating_mode,
        "geometry_parameters": {
            "main_inner_diameter_m": geometry["main_pipe"]["inner_diameter"],
            "branch_inner_diameter_m": geometry["branch_pipe"]["inner_diameter"],
            "main_left_terminal_x_m": -geometry["main_pipe"]["inlet_length"],
            "main_right_terminal_x_m": geometry["main_pipe"]["outlet_length"],
            "branch_terminal_z_m": geometry["branch_pipe"]["inlet_length"],
        },
        "source_surface_mesh_size_m": source_surface_mesh_size,
        "requested_volume_mesh_size_m": volume_mesh_size,
        "volume_surface_topology": VOLUME_TOPOLOGY,
        "volume_mesh_algorithm_3d": 10,
        "geometry_containment_contract": geometry_contract,
        "source_geometry_file": str(source_geo),
        "source_surface_mesh": str(source_msh),
        "source_surface_stl": str(source_stl),
        "source_surface_sha256": _sha256(source_stl),
        "source_surface_export": source_geometry_manifest.get("surface", {}),
        "commands": {
            "source_geometry": source_command,
            "native_surface_cut": cut_command,
        },
        "cut_plane_inset": {
            "diameter_factor": cut_inset_diameter_factor,
            "main_inset_m": cut_inset_diameter_factor * geometry["main_pipe"]["inner_diameter"],
            "branch_inset_m": cut_inset_diameter_factor * geometry["branch_pipe"]["inner_diameter"],
            "purpose": "deliberately cut inside the source terminal faces for a visibly distinct section",
        },
        "cutting_planes": planes,
        "planes_file": str(planes_file),
        "cut_report": str(cut_report_path),
        "cut_counts": cut_report.get("counts", {}),
        "cut_execution": cut_execution,
        "cut_surface_validation": cut_surface_validation,
        "volume_mesh_report": str(mesh.with_suffix(".report.json")),
        "mesh_file": str(mesh),
        "mesh_sha256": _sha256(mesh),
        "mesh_summary": summary,
        "stage_timings_seconds": stage_timings,
        "validated": True,
    }
    route_report_path.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(f"PASS: Native C++ OECD/NEA-Vattenfall Generic Planar Cut validated: {mesh}", flush=True)
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--volume-mesh-size", type=float, default=DEFAULT_VOLUME_MESH_SIZE)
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
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        parser.exit(2, f"Native C++ Generic Planar Cut failed: {error}\n")
    print(f"PASS: Native C++ Generic Planar Cut generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
