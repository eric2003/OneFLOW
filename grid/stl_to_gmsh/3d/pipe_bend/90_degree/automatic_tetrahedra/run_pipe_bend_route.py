#!/usr/bin/env python3
"""90-degree pipe-bend OCC Native and OCC-to-STL mesh routes."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
import struct
import subprocess
import time
from pathlib import Path

from tools.verification.implementation_events import ImplementationStageEvent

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
    return hashlib.sha256(path.read_bytes()).hexdigest()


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


def _parse_msh2(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    names, nodes, faces = {}, {}, {name: [] for name in ("wall", "inflow", "outflow")}
    index = 0
    while index < len(lines):
        marker = lines[index].strip()
        if marker == "$PhysicalNames":
            count = int(lines[index + 1])
            for line in lines[index + 2:index + 2 + count]:
                dimension, tag, name = line.split(maxsplit=2)
                names[(int(dimension), int(tag))] = name.strip().strip('"')
            index += count + 3
        elif marker == "$Nodes":
            count = int(lines[index + 1])
            for line in lines[index + 2:index + 2 + count]:
                fields = line.split()
                nodes[int(fields[0])] = tuple(map(float, fields[1:4]))
            index += count + 3
        elif marker == "$Elements":
            count = int(lines[index + 1])
            for line in lines[index + 2:index + 2 + count]:
                fields = list(map(int, line.split()))
                if fields[1] != 2 or fields[2] < 1:
                    continue
                name = names.get((2, fields[3]))
                if name not in faces:
                    continue
                face = tuple(fields[3 + fields[2]:])
                if len(face) != 3:
                    raise ValueError("OCC surface mesh contains a non-TRI_3 element")
                faces[name].append(face)
            index += count + 3
        else:
            index += 1
    if not nodes or any(not faces[name] for name in faces):
        raise ValueError(f"OCC surface mesh is missing named regions: { {k: len(v) for k,v in faces.items()} }")
    return nodes, faces


def _write_stl(path: Path, nodes: dict, faces: list[tuple[int, int, int]], label: str) -> None:
    with path.open("wb") as stream:
        stream.write(f"OneFLOW 90-degree OCC surface: {label}".encode("ascii")[:80].ljust(80, b"\0"))
        stream.write(struct.pack("<I", len(faces)))
        for face in faces:
            a, b, c = (nodes[node] for node in face)
            ab = tuple(b[k] - a[k] for k in range(3))
            ac = tuple(c[k] - a[k] for k in range(3))
            normal = (
                ab[1]*ac[2] - ab[2]*ac[1],
                ab[2]*ac[0] - ab[0]*ac[2],
                ab[0]*ac[1] - ab[1]*ac[0],
            )
            length = math.sqrt(sum(value*value for value in normal))
            if length:
                normal = tuple(value / length for value in normal)
            stream.write(struct.pack("<12fH", *normal, *a, *b, *c, 0))


def _export_occ_surface(surface_msh: Path, stl: Path) -> dict:
    nodes, grouped = _parse_msh2(surface_msh)
    all_faces = [face for name in ("wall", "inflow", "outflow") for face in grouped[name]]
    _write_stl(stl, nodes, all_faces, "closed-fluid-domain")
    records = {}
    for name, faces in grouped.items():
        patch = stl.parent / f"{stl.stem}.{name}.stl"
        _write_stl(patch, nodes, faces, name)
        records[name] = {
            "file": patch.name, "sha256": _sha(patch), "triangle_count": len(faces)
        }
    region_manifest = {
        "schema": "oneflow.stl-surface-regions", "version": 1,
        "closed_surface_sha256": _sha(stl), "regions": records,
    }
    manifest_path = stl.parent / "region_manifest.json"
    manifest_path.write_text(json.dumps(region_manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    geometry_manifest = {
        "schema": "oneflow.stl-geometry-manifest", "version": 1,
        "asset_id": "geometry.pipe_bend.90_degree.occ_to_stl",
        "geometry": "pipe_bend_90_degree", "geometry_source": "occ_to_stl", "units": "m",
        "parameters": DEFAULTS,
        "generator": {"name": "gmsh_opencascade_sweep", "version": "1.0", "source": "run_pipe_bend_route.py"},
        "surface_mesh": {"file": surface_msh.name, "sha256": _sha(surface_msh)},
        "stl_file": stl.name, "stl_sha256": _sha(stl),
        "region_manifest": manifest_path.name,
        "region_triangle_counts": {name: len(faces) for name, faces in grouped.items()},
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
    if events_dir.exists():
        shutil.rmtree(events_dir)
    events_dir.mkdir(parents=True, exist_ok=True)
    implementation_id = f"pipe_bend.90_degree.{route}"
    geo = input_dir / "pipe_bend_90_degree_occ.geo"
    mesh = results_dir / "pipe_bend_90_degree.msh"
    if geometry_executable is None:
        with ImplementationStageEvent(
            events_dir / "source_geometry_generation.events.jsonl",
            "source_geometry_generation",
            implementation_id=implementation_id,
            module="run_pipe_bend_route",
        ):
            geo.write_text(build_occ_geo(mesh_size, 4.1 if route == "occ_native" else 2.2), encoding="ascii")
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
    for stale in (mesh, mesh.with_suffix(".report.json"), results_dir / "occ_route.report.json"):
        stale.unlink(missing_ok=True)

    if route == "occ_native":
        elapsed = _run_gmsh(executable, geo, mesh, 3, "msh4")
        summary = _validate_volume_mesh(mesh)
        report = {
            "schema": "oneflow.pipe-bend-route-report", "version": 1,
            "geometry_variant": "90_degree", "geometry_source": route,
            "geometry": str(geo), "mesh": str(mesh),
            "occ_native_elapsed_seconds": elapsed, "mesh_summary": summary,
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
        summary = _validate_volume_mesh(mesh)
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
