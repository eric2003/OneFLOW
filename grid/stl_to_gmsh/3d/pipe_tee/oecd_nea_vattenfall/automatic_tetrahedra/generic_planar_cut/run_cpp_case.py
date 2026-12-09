#!/usr/bin/env python3
"""Native C++ source generation and three-port blind-input STL cutting."""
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

ROOT = Path(__file__).resolve().parents[7]
PARENT = Path(__file__).resolve().parents[1]
ROUTE_DIR = Path(__file__).resolve().parent
for item in (ROOT, PARENT, ROUTE_DIR):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

from grid.stl_import.reader import read_stl
from grid.stl_import.surface_regions import write_multi_cut_artifacts
from grid.stl_import.validation import analyze_surface
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
from run_pipe_tee_cpp_case import EXTRACTOR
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
    return {
        "stdout_tail": result.stdout[-4000:],
        "stderr_tail": result.stderr[-4000:],
    }


def _on_plane(triangle, plane: dict, tolerance: float) -> bool:
    point = plane["point"]
    normal = plane["normal"]
    return all(
        abs(sum((vertex[axis] - point[axis]) * normal[axis] for axis in range(3)))
        <= 2.0 * tolerance
        for vertex in triangle
    )


def _native_cut_command(
    geometry_cli: Path,
    source_stl: Path,
    output_directory: Path,
    inlet: dict,
    outlet: dict,
) -> list[str]:
    return [
        str(geometry_cli), "cut",
        "--input", str(source_stl),
        "--output-directory", str(output_directory),
        "--inlet-point", *(str(value) for value in inlet["point"]),
        "--inlet-normal", *(str(value) for value in inlet["normal"]),
        "--inlet-keep", "positive" if inlet["keep_positive"] else "negative",
        "--outlet-point", *(str(value) for value in outlet["point"]),
        "--outlet-normal", *(str(value) for value in outlet["normal"]),
        "--outlet-keep", "positive" if outlet["keep_positive"] else "negative",
        "--tolerance", str(CUT_TOLERANCE),
        "--units", "m",
    ]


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
    pass_directories = [inputs / f"native_cut_pass_{index}" for index in range(1, 4)]
    mesh = results / "pipe_tee_oecd_nea_vattenfall.msh"
    route_report_path = results / "oecd_nea_vattenfall_generic_planar_cut.route-report.json"

    for stale in (
        source_stl, source_geo, source_msh, source_stl.with_suffix(".geometry.json"),
        inputs / "region_manifest.json", mesh, mesh.with_suffix(".geo"),
        mesh.with_suffix(".report.json"), route_report_path, planes_file,
    ):
        stale.unlink(missing_ok=True)
    for directory in (*pass_directories, cut_directory):
        if directory.exists():
            shutil.rmtree(directory)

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
    ]
    _run(source_command, "Native C++ OCC source generation", ROOT)
    if not source_stl.is_file() or source_stl.stat().st_size == 0:
        raise RuntimeError(f"Native C++ source STL is missing or empty: {source_stl}")
    stage_timings["native_cpp_source_generation"] = time.perf_counter() - started

    # The native cutter currently exposes a robust two-plane primitive. Apply
    # it successively to the three orthogonal port planes. Each pass consumes
    # only the preceding closed STL; no analytic sidecar or source region
    # manifest is read. Coincident caps are strictly validated and reused by
    # the native cutter on the later passes.
    by_name = {plane["name"]: plane for plane in planes}
    left = by_name["main_left"]
    right = by_name["main_right"]
    branch = by_name["branch"]
    started = time.perf_counter()
    pass_specs = (
        (source_stl, pass_directories[0], left, right),
        (pass_directories[0] / "closed_surface.stl", pass_directories[1], left, branch),
        (pass_directories[1] / "closed_surface.stl", pass_directories[2], right, branch),
    )
    cut_execution = []
    for index, (input_stl, output_dir, inlet_plane, outlet_plane) in enumerate(pass_specs, 1):
        print(f"Native C++ generic cut pass {index}/3...", flush=True)
        output_dir.mkdir(parents=True, exist_ok=True)
        cut_execution.append(_run(
            _native_cut_command(
                geometry_cli, input_stl, output_dir, inlet_plane, outlet_plane,
            ),
            f"Native C++ three-plane cut pass {index}",
            ROOT,
        ))
        if not (output_dir / "closed_surface.stl").is_file():
            raise RuntimeError(f"Native C++ cut pass {index} did not create a closed STL")
        print(f"Native C++ generic cut pass {index}/3 completed.", flush=True)
    stage_timings["native_cpp_three_plane_cut"] = time.perf_counter() - started

    # Pass 3 contains all three caps. The left cap is still part of its wall
    # output because it is not one of that pass's two active planes; remove
    # all three planar cap patches from the final shell explicitly, then use
    # the named caps recovered from the native cutter passes.
    final_triangles = read_stl(pass_directories[2] / "closed_surface.stl")
    cap_triangles = {
        left["subregion"]: read_stl(pass_directories[1] / "inlet.stl"),
        right["subregion"]: read_stl(pass_directories[2] / "inlet.stl"),
        branch["subregion"]: read_stl(pass_directories[2] / "outlet.stl"),
    }
    cap_regions = {plane["subregion"]: plane["parent_region"] for plane in planes}
    wall_triangles = [
        triangle for triangle in final_triangles
        if not any(_on_plane(triangle, plane, CUT_TOLERANCE) for plane in planes)
    ]
    cut_directory.mkdir(parents=True, exist_ok=True)
    artifacts = write_multi_cut_artifacts(
        cut_directory, wall_triangles, cap_triangles, cap_regions,
    )
    cut_manifest = json.loads((cut_directory / "region_manifest.json").read_text(encoding="utf-8"))
    cut_surface_validation = analyze_surface(
        read_stl(cut_directory / "closed_surface.stl")
    )
    if (
        cut_surface_validation.get("status") != "valid"
        or cut_surface_validation.get("closed") is not True
        or cut_surface_validation.get("edge_manifold") is not True
        or cut_surface_validation.get("consistently_oriented") is not True
        or cut_surface_validation.get("connected_component_count") != 1
    ):
        raise RuntimeError(
            "Native C++ three-plane cut assembly failed closed, connected, "
            "consistently-oriented surface validation"
        )
    if set(cut_manifest.get("regions", {})) != {"wall", "inflow", "outflow"}:
        raise RuntimeError("Native C++ three-plane cutter did not produce wall/inflow/outflow regions")
    if set(cut_manifest.get("subregions", {})) != {plane["subregion"] for plane in planes}:
        raise RuntimeError("Native C++ three-plane cutter did not produce the selected port subregions")

    source_triangle_count = len(read_stl(source_stl))
    cut_report = {
        "operation": "native_cpp_generic_three_plane_stl_surface_cut",
        "input_stl": str(source_stl),
        "analytic_geometry_metadata_read": False,
        "source_region_manifest_read": False,
        "generate_caps": True,
        "closed_surface_is_closed": cut_surface_validation["closed"],
        "closed_surface_validation": cut_surface_validation,
        "cutting_planes": {
            plane["name"]: {
                "point": plane["point"],
                "normal": plane["normal"],
                "keep_positive": plane["keep_positive"],
                "subregion": plane["subregion"],
                "parent_region": plane["parent_region"],
            }
            for plane in planes
        },
        "port_parent_regions": cap_regions,
        "tolerance": CUT_TOLERANCE,
        "native_cut_passes": [
            str(directory / "cut_report.json") for directory in pass_directories
        ],
        "counts": {
            "source_triangle_count": source_triangle_count,
            "side_triangle_count": len(wall_triangles),
            "removed_degenerate_triangle_count": 0,
        },
        "artifacts": artifacts,
    }
    cut_report_path = cut_directory / "cut_report.json"
    cut_report_path.write_text(
        json.dumps(cut_report, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    geometry_contract = build_geometry_contract()
    print("Reconstructing and tetrahedralizing the native C++ cut shell...", flush=True)
    started = time.perf_counter()
    volume_report = generate_volume_mesh(
        cut_directory / "closed_surface.stl",
        mesh,
        gmsh_executable,
        volume_mesh_size,
        volume_mesh_size,
        gmsh_algorithm_3d=10,
        region_surface_topology=VOLUME_TOPOLOGY,
        gmsh_timeout_seconds=600,
        geometry_contract=geometry_contract,
    )
    stage_timings["volume_mesh_generation"] = time.perf_counter() - started
    if volume_report.get("validated") is not True:
        raise RuntimeError("Native C++ Generic Planar Cut failed the shared region-aware volume-mesh contract")
    summary = _validate_mesh(mesh, geometry_contract)

    source_geometry_manifest = json.loads(
        source_stl.with_suffix(".geometry.json").read_text(encoding="utf-8")
    )
    print("Native C++ Generic Planar Cut stage timings (seconds):", flush=True)
    for stage_name, elapsed in stage_timings.items():
        print(f"  {stage_name}: {elapsed:.3f}", flush=True)
    print(f"  source_surface_triangles: {source_triangle_count}", flush=True)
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
        "cut_plane_inset": {
            "diameter_factor": cut_inset_diameter_factor,
            "main_inset_m": cut_inset_diameter_factor * geometry["main_pipe"]["inner_diameter"],
            "branch_inset_m": cut_inset_diameter_factor * geometry["branch_pipe"]["inner_diameter"],
            "purpose": "deliberately cut inside the source terminal faces for a visibly distinct section",
        },
        "cutting_planes": planes,
        "planes_file": str(planes_file),
        "cut_report": str(cut_report_path),
        "cut_counts": cut_report["counts"],
        "cut_execution": cut_execution,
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
