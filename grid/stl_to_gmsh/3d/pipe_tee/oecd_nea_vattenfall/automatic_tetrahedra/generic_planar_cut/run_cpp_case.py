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

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[7]
PARENT = Path(__file__).resolve().parents[1]
ROUTE_DIR = Path(__file__).resolve().parent
for item in (ROOT, PARENT, ROUTE_DIR):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
import hashlib

CUT_TOLERANCE = 1.0e-7
CUT_INSET_DIAMETER_FACTOR = 0.5
DEFAULT_SOURCE_SURFACE_MESH_SIZE = 0.03
DEFAULT_VOLUME_MESH_SIZE = 0.06


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_geometry_contract(geometry: dict) -> dict:
    """Adapt benchmark configuration for the native C++ volume-mesh contract."""
    return {
        "main_diameter": geometry["main_pipe"]["inner_diameter"],
        "branch_diameter": geometry["branch_pipe"]["inner_diameter"],
        "main_inlet_length": geometry["main_pipe"]["inlet_length"],
        "main_outlet_length": geometry["main_pipe"]["outlet_length"],
        "branch_inlet_length": geometry["branch_pipe"]["inlet_length"],
    }


ROUTE = "generic_planar_cut"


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
    geometry: dict,
    operating_mode: str,
    inset_diameter_factor: float,
    events_file: Path | None = None,
) -> list[str]:
    """Pass design dimensions only; C++ owns all cut-plane mathematics and validation."""
    command = [
        str(geometry_cli), "cut-three",
        "--input", str(source_stl),
        "--output-directory", str(output_directory),
        "--operating-mode", operating_mode,
        "--tolerance", str(CUT_TOLERANCE),
        "--units", "m",
        "--main-diameter", str(geometry["main_pipe"]["inner_diameter"]),
        "--branch-diameter", str(geometry["branch_pipe"]["inner_diameter"]),
        "--main-inlet-length", str(geometry["main_pipe"]["inlet_length"]),
        "--main-outlet-length", str(geometry["main_pipe"]["outlet_length"]),
        "--branch-inlet-length", str(geometry["branch_pipe"]["inlet_length"]),
        "--cut-inset-diameter-factor", str(inset_diameter_factor),
    ]
    if events_file is not None:
        command.extend(("--events", str(events_file)))
    return command


EXPECTED_NATIVE_PHYSICAL_GROUPS = {
    (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain"),
}


def _native_mesh_summary(report: dict) -> dict:
    """Consume the native C++ MSH validation report; never re-read MSH in Python."""
    if report.get("validated") is not True or report.get("status") != "success":
        raise RuntimeError("Native C++ volume-mesh report does not confirm validation")
    metrics = report.get("mesh_metrics") or {}
    topology = report.get("tetrahedral_topology") or {}
    tri_geometry = metrics.get("tri_3_geometry") or {}
    groups = report.get("physical_groups") or []
    actual = {(item.get("dimension"), item.get("name")) for item in groups}
    if actual != EXPECTED_NATIVE_PHYSICAL_GROUPS:
        raise RuntimeError(
            f"Native C++ Generic Planar Cut Physical Groups {sorted(actual)} "
            f"do not match {sorted(EXPECTED_NATIVE_PHYSICAL_GROUPS)}"
        )
    empty = sorted(
        f"{item.get('dimension')}:{item.get('name')}"
        for item in groups if int(item.get("element_count", 0)) <= 0
    )
    if empty:
        raise RuntimeError(f"Native C++ Generic Planar Cut has empty Physical Groups: {empty}")
    triangle_count = int(tri_geometry.get("count", 0))
    tetrahedron_count = int(topology.get("tetrahedron_count", 0))
    if triangle_count <= 0 or tetrahedron_count <= 0:
        raise RuntimeError("Native C++ Generic Planar Cut must contain TRI_3 and TETRA_4 elements")
    geometry_validation = report.get("geometry_validation") or {}
    if (
        geometry_validation.get("status") != "PASS"
        or int(geometry_validation.get("checked_tetrahedra", 0)) <= 0
    ):
        raise RuntimeError(
            "Native C++ Generic Planar Cut tetrahedra did not pass Boolean-union containment validation"
        )
    return {
        "node_count": int(metrics.get("node_count", 0)),
        "element_count": int(metrics.get("element_count", 0)),
        "physical_group_count": int(metrics.get("physical_group_count", len(groups))),
        "triangle_elements": triangle_count,
        "tetrahedron_elements": tetrahedron_count,
        "physical_groups": groups,
        "geometry_validation": geometry_validation,
    }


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
    case_root = Path(case_directory).expanduser().resolve()
    if case_root == ROOT or ROOT in case_root.parents:
        raise ValueError("Generated T-junction assets must stay outside the OneFLOW source tree.")
    if (not math.isfinite(volume_mesh_size) or volume_mesh_size <= 0.0
            or not math.isfinite(source_surface_mesh_size) or source_surface_mesh_size <= 0.0):
        raise ValueError("source_surface_mesh_size and volume_mesh_size must be positive and finite")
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

    stage_timings: dict[str, float] = {}
    events_directory = case_root / "events"
    if events_directory.exists():
        shutil.rmtree(events_directory)
    events_directory.mkdir(parents=True, exist_ok=True)
    print("[IMPLEMENTATION] route=generic_planar_cut classification=C++ languages=CPP", flush=True)
    print("Generating OECD/NEA-Vattenfall source STL with native C++ OCC...", flush=True)
    started = time.perf_counter()
    source_command = [
        str(geometry_cli), "oecd-nea-vattenfall-tee",
        "--output", str(source_stl),
        "--gmsh", gmsh_executable,
        "--generator-source", str(
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall"
            / "geometry/cpp/generate_pipe_tee.cpp"
        ),
        "--mesh-size", str(source_surface_mesh_size),
        "--main-diameter", str(geometry["main_pipe"]["inner_diameter"]),
        "--branch-diameter", str(geometry["branch_pipe"]["inner_diameter"]),
        "--main-inlet-length", str(geometry["main_pipe"]["inlet_length"]),
        "--main-outlet-length", str(geometry["main_pipe"]["outlet_length"]),
        "--branch-inlet-length", str(geometry["branch_pipe"]["inlet_length"]),
        "--operating-mode", operating_mode,
        "--events", str(events_directory / "source_stl_generation.events.jsonl"),
        "--implementation-id", "oecd_nea_vattenfall.generic_planar_cut",
    ]
    _run(source_command, "Native C++ OCC source generation", ROOT)
    if not source_stl.is_file() or source_stl.stat().st_size == 0:
        raise RuntimeError(f"Native C++ source STL is missing or empty: {source_stl}")
    stage_timings["native_cpp_source_generation"] = time.perf_counter() - started

    print("Cutting all three OECD ports with the native C++ STL cutter...", flush=True)
    cut_directory.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    cut_command = _native_cut_command(
        geometry_cli, source_stl, cut_directory, geometry,
        operating_mode, cut_inset_diameter_factor,
        events_directory / "three_plane_cut.events.jsonl",
    )
    cut_execution = _run(
        cut_command,
        "Native C++ three-plane STL cut",
        ROOT,
    )
    stage_timings["native_cpp_three_plane_cut"] = time.perf_counter() - started

    cut_stl = cut_directory / "closed_surface.stl"
    cut_report_path = cut_directory / "cut_report.json"
    manifest_path = cut_directory / "region_manifest.json"
    if not cut_stl.is_file() or not manifest_path.is_file() or not cut_report_path.is_file():
        raise RuntimeError("Native C++ three-plane cutter did not create its complete artifact set")
    cut_report = json.loads(cut_report_path.read_text(encoding="utf-8"))
    cut_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    native_planes = cut_report.get("cutting_planes") or {}
    planes = []
    for port_name in ("main_left", "main_right", "branch"):
        plane = native_planes.get(port_name)
        if not isinstance(plane, dict):
            raise RuntimeError(
                f"Native C++ cut report is missing the {port_name} cutting plane"
            )
        subregion_name = next(
            (name for name in cut_manifest.get("subregions", {})
             if name.startswith(port_name + "_")),
            None,
        )
        if subregion_name is None:
            raise RuntimeError(
                f"Native C++ region manifest is missing the {port_name} subregion"
            )
        planes.append({
            "name": port_name,
            "point": plane["point"],
            "normal": plane["normal"],
            "keep_positive": plane["keep"] == "positive",
            "subregion": subregion_name,
            "parent_region": cut_manifest["subregions"][subregion_name]["parent_region"],
        })
    planes_document = {
        "schema": "oneflow.generic-multi-plane-cut-request",
        "version": 1,
        "planes": planes,
        "tolerance": CUT_TOLERANCE,
        "source": "native_cpp_cut_report",
    }
    planes_file.write_text(
        json.dumps(planes_document, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    cut_inspection_path = cut_directory / "closed_surface.inspection.json"
    _run(
        [
            str(geometry_cli), "inspect-stl",
            "--input", str(cut_stl),
            "--output", str(cut_inspection_path),
            "--events", str(events_directory / "surface_validation.events.jsonl"),
            "--implementation-id", "oecd_nea_vattenfall.generic_planar_cut",
            "--stage-id", "surface_validation",
        ],
        "Native C++ closed-shell inspection",
        ROOT,
    )
    if not cut_inspection_path.is_file():
        raise RuntimeError("Native C++ STL inspector did not create its topology report")
    cut_surface_validation = json.loads(
        cut_inspection_path.read_text(encoding="utf-8")
    )
    topology = cut_surface_validation.get("topology") or {}
    if (
        cut_report.get("analytic_geometry_metadata_read") is not False
        or cut_report.get("source_region_manifest_read") is not False
        or cut_report.get("closed_surface_is_closed") is not True
        or cut_surface_validation.get("triangle_count", 0) <= 0
        or cut_surface_validation.get("degenerate_triangle_count", 0) != 0
        or cut_surface_validation.get("topology_assessment") != "evaluated"
        or topology.get("is_closed_two_manifold") is not True
        or topology.get("is_closed_genus_zero_shell") is not True
        or topology.get("has_consistent_outward_orientation") is not True
        or topology.get("connected_component_count") != 1
    ):
        raise RuntimeError(
            "Native C++ three-plane cut failed its independent blind-input closed-shell inspection"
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
    stage_timings["native_cpp_cut_validation"] = time.perf_counter() - started

    geometry_contract = build_geometry_contract(geometry)
    print("Reconstructing and tetrahedralizing the native C++ cut shell...", flush=True)
    started = time.perf_counter()
    volume_report_path = mesh.with_suffix(".report.json")
    volume_command = [
        str(geometry_cli), "mesh-stl-volume",
        "--stl", str(cut_stl),
        "--region-manifest", str(manifest_path),
        "--msh", str(mesh),
        "--gmsh", gmsh_executable,
        "--msh-version", "4.1",
        "--report", str(volume_report_path),
        "--implementation-events", str(events_directory / "volume_mesh_generation.events.jsonl"),
        "--implementation-id", "oecd_nea_vattenfall.generic_planar_cut",
        "--working-directory", str(case_root),
        "--mesh-size-min", str(volume_mesh_size),
        "--mesh-size-max", str(volume_mesh_size),
        "--surface-angle-degrees", "40",
        "--curve-angle-degrees", "180",
        "--tjunction-main-diameter", str(geometry_contract["main_diameter"]),
        "--tjunction-branch-diameter", str(geometry_contract["branch_diameter"]),
        "--tjunction-main-inlet-length", str(geometry_contract["main_inlet_length"]),
        "--tjunction-main-outlet-length", str(geometry_contract["main_outlet_length"]),
        "--tjunction-branch-inlet-length", str(geometry_contract["branch_inlet_length"]),
    ]
    if containment_tolerance.strip().lower() != "auto":
        try:
            explicit_tolerance = float(containment_tolerance)
        except ValueError as error:
            raise ValueError("containment_tolerance must be a positive number or 'auto'") from error
        if not math.isfinite(explicit_tolerance) or explicit_tolerance <= 0.0:
            raise ValueError("containment_tolerance must be positive and finite, or 'auto'")
        volume_command.extend([
            "--tjunction-containment-tolerance", format(explicit_tolerance, ".17g")
        ])
    volume_execution = _run(
        volume_command,
        "Native C++ STL surface reconstruction and volume meshing",
        ROOT,
    )
    if not volume_report_path.is_file():
        raise RuntimeError(
            f"Native C++ STL volume mesher did not create its report: {volume_report_path}"
        )
    volume_report = json.loads(volume_report_path.read_text(encoding="utf-8"))
    stage_timings["native_cpp_volume_mesh_generation"] = time.perf_counter() - started
    if volume_report.get("validated") is not True:
        raise RuntimeError("Native C++ Generic Planar Cut failed the shared region-aware volume-mesh contract")
    # NativeVolumeMeshPipeline has already parsed MSH 4.1, checked exact
    # physical groups, validated tetrahedral boundary topology and checked
    # Boolean-union containment. Consume that report instead of invoking the
    # Python MSH reader a second time.
    summary = _native_mesh_summary(volume_report)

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
        "implementation": "native_cpp_occ_source_native_cpp_three_plane_cutter_native_cpp_stl_volume_mesher",
        "geometry_source": "native C++ OCC source shell + blind-input native C++ three-plane cut + native C++ STL volume mesher",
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
        "volume_surface_topology": "native_cpp_classify_reparametrize",
        "volume_mesh_algorithm_3d": 10,
        "geometry_containment_contract": geometry_contract,
        "containment_tolerance_request": containment_tolerance,
        "input_surface_stl_sha256": _sha256(cut_stl),
        "source_geometry_file": str(source_geo),
        "source_surface_mesh": str(source_msh),
        "source_surface_stl": str(source_stl),
        "source_surface_sha256": _sha256(source_stl),
        "source_surface_export": source_geometry_manifest.get("surface", {}),
        "commands": {
            "source_geometry": source_command,
            "native_three_plane_cut": cut_command,
            "native_stl_volume_mesh": volume_command,
        },
        "volume_mesh_execution": volume_execution,
        "native_volume_mesh_report": volume_report,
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
