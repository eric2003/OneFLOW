#!/usr/bin/env python3
"""90-degree pipe-bend OCC Native and OCC-to-STL mesh routes."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import time
from pathlib import Path

from tools.verification.implementation_events import (
    ImplementationStageEvent, prepare_implementation_event_directory,
)
from grid.stl_to_gmsh.surface_mesh_export import (
    export_msh2_surface_regions,
    read_msh2_surface_regions,
    sha256_file,
    write_binary_stl,
)

ROOT = Path(__file__).resolve().parents[6]
DEFAULTS = {
    "radius": 0.5,
    "bend_radius": 1.0,
    "inlet_length": 1.5,
    "outlet_length": 1.5,
    "angle_degrees": 90.0,
    "bend_divisions": 24,
}
EXPECTED_GROUPS = {
    (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")
}


def _sha(path: Path) -> str:
    return sha256_file(path)


def build_occ_geo(mesh_size: float = 0.25, msh_version: float = 4.1) -> str:
    """Build the 90-degree swept OCC solid and its semantic boundary groups."""
    if not math.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("mesh_size must be positive and finite")
    if msh_version not in {2.2, 4.1}:
        raise ValueError("msh_version must be 2.2 or 4.1")
    p = DEFAULTS
    radius = p["radius"]
    bend_radius = p["bend_radius"]
    angle = math.radians(p["angle_degrees"])
    stations = []
    for index in range(13):
        x = -p["inlet_length"] + p["inlet_length"] * index / 12
        stations.append(((x, 0.0, 0.0), (1.0, 0.0, 0.0)))
    for index in range(1, p["bend_divisions"] + 1):
        phi = angle * index / p["bend_divisions"]
        stations.append((
            (bend_radius * math.sin(phi), bend_radius * (1.0 - math.cos(phi)), 0.0),
            (math.cos(phi), math.sin(phi), 0.0),
        ))
    end = (bend_radius * math.sin(angle), bend_radius * (1.0 - math.cos(angle)), 0.0)
    tangent = (math.cos(angle), math.sin(angle), 0.0)
    for index in range(1, 13):
        distance = p["outlet_length"] * index / 12
        stations.append((tuple(end[k] + distance * tangent[k] for k in range(3)), tangent))

    start = stations[0][0]
    finish = stations[-1][0]
    lines = [
        'SetFactory("OpenCASCADE");',
        f"Mesh.MeshSizeMin = {mesh_size:.17g};",
        f"Mesh.MeshSizeMax = {mesh_size:.17g};",
        "Mesh.MeshSizeFromCurvature = 20;",
        f"Mesh.MshFileVersion = {msh_version:.1f};",
    ]
    point_tags = []
    for index, (center, _tangent) in enumerate(stations):
        tag = 1001 + index
        point_tags.append(tag)
        lines.append(
            f"Point({tag}) = {{{center[0]:.17g}, {center[1]:.17g}, "
            f"{center[2]:.17g}, {mesh_size:.17g}}};"
        )
    lines.extend([
        f"Spline(1001) = {{{', '.join(map(str, point_tags))}}};",
        "Wire(1001) = {1001};",
        f"Disk(1000) = {{{start[0]:.17g}, {start[1]:.17g}, {start[2]:.17g}, "
        f"{radius:.17g}, {radius:.17g}}};",
        f"Rotate {{{{0, 1, 0}}, {{{start[0]:.17g}, {start[1]:.17g}, "
        f"{start[2]:.17g}}}, Pi/2}} {{ Surface{{1000}}; }}",
        "pipe[] = Extrude { Surface{1000}; } Using Wire {1001};",
        "fluid[] = Volume{:};",
        "boundary[] = Abs(Boundary{ Volume{fluid[]}; });",
        "Delete { Surface{1000}; }",
        "boundary[] = Abs(Boundary{ Volume{fluid[]}; });",
    ])
    eps = max(1.0e-4, radius * 1.0e-2)
    search_radius = 2.5 * radius
    lines.extend([
        f"inlet[] = Surface In BoundingBox{{{start[0]-eps:.17g}, "
        f"{start[1]-search_radius:.17g}, {start[2]-search_radius:.17g}, "
        f"{start[0]+eps:.17g}, {start[1]+search_radius:.17g}, "
        f"{start[2]+search_radius:.17g}}};",
        f"outlet[] = Surface In BoundingBox{{{finish[0]-search_radius:.17g}, "
        f"{finish[1]-eps:.17g}, {finish[2]-search_radius:.17g}, "
        f"{finish[0]+search_radius:.17g}, {finish[1]+eps:.17g}, "
        f"{finish[2]+search_radius:.17g}}};",
        "wall[] = boundary[];",
        "wall[] -= inlet[];",
        "wall[] -= outlet[];",
        'Physical Surface("wall", 1) = {wall[]};',
        'Physical Surface("inflow", 2) = {inlet[]};',
        'Physical Surface("outflow", 3) = {outlet[]};',
        'Physical Volume("fluid_domain", 1) = {fluid[]};',
        "",
    ])
    return "\n".join(lines)


def _run_gmsh(gmsh: str, geo: Path, output: Path, dimension: int, fmt: str) -> float:
    output.parent.mkdir(parents=True, exist_ok=True)
    command = [gmsh, str(geo), f"-{dimension}", "-format", fmt, "-o", str(output)]
    started = time.perf_counter()
    try:
        result = subprocess.run(command, check=True, capture_output=True, text=True, timeout=180)
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(f"Gmsh {dimension}D {fmt} generation timed out after 180 seconds") from error
    except subprocess.CalledProcessError as error:
        detail = (error.stderr or error.stdout or str(error)).strip()
        raise RuntimeError(f"Gmsh {dimension}D {fmt} generation failed: {detail[-5000:]}") from error
    if not output.is_file() or output.stat().st_size == 0:
        raise RuntimeError(f"Gmsh did not create {output}")
    print(result.stdout.strip(), flush=True)
    return time.perf_counter() - started


def _validate_volume_mesh(mesh: Path) -> dict:
    from grid.stl_to_gmsh.converter import inspect_msh4

    summary = inspect_msh4(mesh)
    groups = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
    if groups != EXPECTED_GROUPS:
        raise RuntimeError(f"OCC Native Physical Groups {sorted(groups)} != {sorted(EXPECTED_GROUPS)}")
    counts = {
        (item["dimension"], item["name"]): item.get("element_count", 0)
        for item in summary["physical_groups"]
    }
    empty = sorted(f"{dim}:{name}" for dim, name in EXPECTED_GROUPS if counts.get((dim, name), 0) <= 0)
    if empty:
        raise RuntimeError(f"OCC Native has empty Physical Groups: {empty}")
    if summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
        raise RuntimeError("OCC Native mesh has no tetrahedra or boundary triangles")
    return summary

def _validate_volume_mesh_with_event(
    mesh: Path, events_dir: Path, implementation_id: str
) -> dict:
    """Record the Python CORE validation that actually inspects the OCC mesh."""
    with ImplementationStageEvent(
        events_dir / "surface_validation.events.jsonl",
        "surface_validation",
        language="python",
        implementation_id=implementation_id,
        module="run_pipe_bend_route",
    ):
        return _validate_volume_mesh(mesh)


def _parse_msh2(path: Path):
    return read_msh2_surface_regions(path, ("wall", "inflow", "outflow"))


def _write_stl(path: Path, nodes: dict, faces: list[tuple[int, int, int]], label: str) -> None:
    write_binary_stl(path, nodes, faces, label, header_prefix="OneFLOW 90-degree OCC surface")


def _export_occ_surface(surface_msh: Path, stl: Path) -> dict:
    artifacts = export_msh2_surface_regions(
        surface_msh, stl, ("wall", "inflow", "outflow"),
        header_prefix="OneFLOW 90-degree OCC surface",
    )
    manifest_path = artifacts["region_manifest_path"]
    geometry_manifest = {
        "schema": "oneflow.stl-geometry-manifest", "version": 1,
        "asset_id": "geometry.pipe_bend.90_degree.occ_to_stl",
        "geometry": "pipe_bend_90_degree", "geometry_source": "occ_to_stl", "units": "m",
        "parameters": DEFAULTS,
        "generator": {"name": "gmsh_opencascade_sweep", "version": "1.0", "source": "run_pipe_bend_route.py"},
        "surface_mesh": {"file": surface_msh.name, "sha256": _sha(surface_msh)},
        "stl_file": stl.name, "stl_sha256": _sha(stl),
        "region_manifest": manifest_path.name,
        "region_triangle_counts": artifacts["region_triangle_counts"],
    }
    stl.with_suffix(".geometry.json").write_text(
        json.dumps(geometry_manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return geometry_manifest


def run_case(case_directory: Path, *, gmsh: str, route: str, mesh_size: float = 0.25, geometry_executable: Path | None = None) -> Path:
    if route not in {"occ_native", "occ_to_stl"}:
        raise ValueError(f"Unsupported 90-degree pipe-bend OCC route: {route}")
    if not math.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("mesh_size must be positive and finite")
    executable = shutil.which(gmsh) or gmsh
    case_root = Path(case_directory).expanduser().resolve()
    input_dir, results_dir = case_root / "input", case_root / "results"
    events_dir = case_root / "events"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    prepare_implementation_event_directory(events_dir)
    implementation_id = f"pipe_bend.90_degree.{route}"
    geo = input_dir / "pipe_bend_90_degree_occ.geo"
    mesh = results_dir / "pipe_bend_90_degree.msh"
    for stale in (
        mesh, mesh.with_suffix(".report.json"),
        results_dir / "occ_route.report.json",
        events_dir / "source_geometry_generation.events.jsonl",
        events_dir / "surface_validation.events.jsonl",
    ):
        stale.unlink(missing_ok=True)
    if geometry_executable is None:
        with ImplementationStageEvent(
            events_dir / "source_geometry_generation.events.jsonl",
            "source_geometry_generation",
            implementation_id=implementation_id,
            module="run_pipe_bend_route",
        ):
            geo.write_text(build_occ_geo(mesh_size, 4.1 if route == "occ_native" else 2.2), encoding="ascii")
    elif route == "occ_native" and geometry_executable is not None:
        source_events = events_dir / "source_geometry_generation.events.jsonl"
        command = [
            str(geometry_executable), "pipe-bend-occ-geo", "--output", str(geo),
            "--mesh-size", str(mesh_size), "--msh-version", "4.1",
            "--events", str(source_events), "--implementation-id", implementation_id,
            "--stage-id", "source_geometry_generation",
        ]
        subprocess.run(command, cwd=ROOT, check=True, capture_output=True, text=True)
        if not geo.is_file() or geo.stat().st_size == 0:
            raise RuntimeError("Native C++ geometry program did not create the OCC GEO description")
    else:
        command = [
            str(geometry_executable), "pipe-bend-occ-geo", "--output", str(geo),
            "--mesh-size", str(mesh_size),
            "--msh-version", "4.1" if route == "occ_native" else "2.2",
        ]
        with ImplementationStageEvent(
            events_dir / "source_geometry_generation.events.jsonl",
            "source_geometry_generation",
            language="cpp",
            implementation_id=implementation_id,
            module="OneFLOW_Geometry_CLI",
        ):
            subprocess.run(command, cwd=ROOT, check=True, capture_output=True, text=True)
        if not geo.is_file() or geo.stat().st_size == 0:
            raise RuntimeError("Native C++ geometry program did not create the OCC GEO description")
    if route == "occ_native":
        if geometry_executable is None:
            elapsed = _run_gmsh(executable, geo, mesh, 3, "msh4")
            summary = _validate_volume_mesh_with_event(mesh, events_dir, implementation_id)
            report = {
                "schema": "oneflow.pipe-bend-route-report", "version": 1,
                "geometry_variant": "90_degree", "geometry_source": route,
                "geometry": str(geo), "mesh": str(mesh),
                "occ_native_elapsed_seconds": elapsed, "mesh_summary": summary,
                "validated": True,
            }
        else:
            volume_report_path = mesh.with_suffix(".report.json")
            volume_events_path = events_dir / "surface_validation.events.jsonl"
            command = [
                str(geometry_executable), "mesh-volume", "--geo", str(geo),
                "--msh", str(mesh), "--gmsh", executable, "--msh-version", "4.1",
                "--report", str(volume_report_path), "--events", str(volume_events_path),
                "--implementation-id", implementation_id, "--stage-id", "surface_validation",
                "--exact-physical-groups", "--require-group", "wall:2",
                "--require-group", "inflow:2", "--require-group", "outflow:2",
                "--require-group", "fluid_domain:3",
            ]
            started = time.perf_counter()
            subprocess.run(command, cwd=ROOT, check=True, capture_output=True, text=True)
            elapsed = time.perf_counter() - started
            volume_report = json.loads(volume_report_path.read_text(encoding="utf-8"))
            if volume_report.get("validated") is not True or volume_report.get("status") != "success":
                raise RuntimeError("Native C++ volume pipeline did not validate the OCC mesh")
            summary = volume_report.get("mesh_metrics", {})
            report = {
                "schema": "oneflow.pipe-bend-route-report", "version": 1,
                "geometry_variant": "90_degree", "geometry_source": route,
                "geometry": str(geo), "mesh": str(mesh),
                "occ_native_elapsed_seconds": elapsed, "mesh_summary": summary,
                "volume_mesh_report": str(volume_report_path),
                "validated": True,
            }
    else:
        surface_msh = input_dir / "pipe_bend_90_degree_occ_surface.msh"
        stl = input_dir / "pipe_bend_90_degree_occ.stl"
        for stale in (surface_msh, stl, stl.with_suffix(".geometry.json"), input_dir / "region_manifest.json"):
            stale.unlink(missing_ok=True)
        _run_gmsh(executable, geo, surface_msh, 2, "msh2")
        with ImplementationStageEvent(
            events_dir / "surface_export.events.jsonl",
            "surface_export",
            implementation_id=implementation_id,
            module="run_pipe_bend_route",
        ):
            geometry = _export_occ_surface(surface_msh, stl)
        from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh

        with ImplementationStageEvent(
            events_dir / "volume_mesh_generation.events.jsonl",
            "volume_mesh_generation",
            implementation_id=implementation_id,
            module="grid.stl_to_gmsh.generate_volume_mesh",
        ):
            mesh_report = generate_volume_mesh(stl, mesh, executable, mesh_size, mesh_size)
        if mesh_report.get("validated") is not True:
            raise RuntimeError("OCC-to-STL volume mesh did not pass the shared region-aware mesh contract")
        summary = _validate_volume_mesh_with_event(mesh, events_dir, implementation_id)
        report = {
            "schema": "oneflow.pipe-bend-route-report", "version": 1,
            "geometry_variant": "90_degree", "geometry_source": route,
            "geometry": str(geo), "surface_mesh": str(surface_msh),
            "stl": str(stl), "geometry_manifest": geometry,
            "mesh": str(mesh), "mesh_report": mesh_report,
            "mesh_summary": summary, "validated": True,
        }
    (results_dir / "occ_route.report.json").write_text(
        json.dumps(report, indent=2, sort_keys=True, default=str) + "\n", encoding="utf-8"
    )
    print(f"PASS: 90-degree pipe bend {route} generated and validated {mesh}", flush=True)
    return mesh


def main(route: str, *, use_cpp_geometry: bool = False) -> int:
    parser = argparse.ArgumentParser(description=f"Run the 90-degree pipe-bend {route} route")
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.25)
    parser.add_argument("--geometry-executable", type=Path)
    args = parser.parse_args()
    try:
        executable = args.geometry_executable
        if use_cpp_geometry and executable is None:
            from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
            executable = discover_geometry_executable()
        if executable is not None:
            executable = executable.expanduser().resolve()
            if not executable.is_file():
                raise FileNotFoundError(f"OneFLOWGeometry executable does not exist: {executable}")
        run_case(
            args.case_directory, gmsh=args.gmsh, route=route,
            mesh_size=args.mesh_size, geometry_executable=executable,
        )
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"90-degree pipe bend {route} failed: {error}\n")
    return 0
