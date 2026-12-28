#!/usr/bin/env python3
"""Run the independent Python OCC-to-STL Crawford Y-junction route."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

REPOSITORY_ROOT = next(
    (parent for parent in Path(__file__).resolve().parents
     if (parent / "grid/case_catalog.json").is_file()),
    None,
)
if REPOSITORY_ROOT is None:
    raise RuntimeError("Cannot locate the OneFLOW repository root.")
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

CASE_ROOT = Path(__file__).resolve().parents[3]
GEOMETRY_PYTHON = CASE_ROOT / "geometry" / "python"
if str(GEOMETRY_PYTHON) not in sys.path:
    sys.path.insert(0, str(GEOMETRY_PYTHON))

from y_junction_occ import (  # noqa: E402
    LEG_IDS,
    build_flow_boundary_mapping,
    build_flow_domain_model,
    build_geo_text,
    build_junction_geometry_model,
    load_benchmark,
)
from grid.stl_to_gmsh.converter import inspect_msh4  # noqa: E402
from grid.stl_to_gmsh.gmsh_msh import read_surface_triangles  # noqa: E402
from grid.stl_to_gmsh.surface_mesh_export import (  # noqa: E402
    read_msh_surface_regions,
    sha256_file,
    write_binary_stl,
)
from grid.stl_import.reader import read_stl  # noqa: E402
from grid.stl_import.validation import analyze_surface  # noqa: E402
from tools.verification.implementation_events import (  # noqa: E402
    ImplementationStageEvent,
    refresh_implementation_event_directory,
)

DEFAULT_TIMEOUT_SECONDS = 60.0


def _validate_source_stl(stl: Path) -> dict[str, Any]:
    """Require the exported OCC surface to remain a valid closed, oriented shell."""
    if not stl.is_file() or stl.stat().st_size <= 84:
        raise RuntimeError(f"OCC-derived STL is missing or empty: {stl}")
    topology = analyze_surface(read_stl(stl))
    required = {
        "status": "valid",
        "closed": True,
        "edge_manifold": True,
        "consistently_oriented": True,
        "connected_component_count": 1,
        "volume_mesh_ready": True,
    }
    failures = {
        key: (topology.get(key), expected)
        for key, expected in required.items()
        if topology.get(key) != expected
    }
    if failures:
        raise RuntimeError(f"OCC-derived STL failed closed-shell validation: {failures}")
    return topology


def _validate_mesh(mesh: Path, boundary_mapping: dict[str, Any]) -> dict[str, Any]:
    """Require MSH 4.1, non-empty boundary patches, and a tetrahedral volume."""
    if not mesh.is_file() or mesh.stat().st_size <= 0:
        raise RuntimeError(f"Gmsh did not produce a non-empty MSH file: {mesh}")
    summary = inspect_msh4(mesh)
    if not str(summary.get("format", "")).startswith("4.1"):
        raise RuntimeError(f"Expected MSH 4.1 output, got {summary.get('format')!r}")
    expected_groups = {
        (2, "wall"),
        (3, "fluid_domain"),
        *((2, f"{port}_{role}") for port, role
          in boundary_mapping["port_boundary_roles"].items()),
    }
    actual = {
        (int(item["dimension"]), str(item["name"]))
        for item in summary.get("physical_groups", [])
    }
    if actual != expected_groups:
        raise RuntimeError(
            f"Y-junction Physical Groups {sorted(actual)} do not match "
            f"{sorted(expected_groups)}"
        )
    counts = {
        (int(item["dimension"]), str(item["name"])): int(item.get("element_count", 0))
        for item in summary.get("physical_groups", [])
    }
    empty = sorted(
        f"{dimension}:{name}" for dimension, name in expected_groups
        if counts.get((dimension, name), 0) <= 0
    )
    if empty:
        raise RuntimeError(f"Y-junction mesh has empty Physical Groups: {empty}")
    if int(summary.get("triangle_elements", 0)) <= 0:
        raise RuntimeError("Y-junction MSH has no TRI_3 boundary elements")
    if int(summary.get("tetrahedron_elements", 0)) <= 0:
        raise RuntimeError("Y-junction MSH has no TETRA_4 volume elements")
    return summary


def _export_occ_surface(
    surface_mesh: Path,
    stl: Path,
    region_names: tuple[str, ...],
    *,
    flow_configuration: str,
    junction_geometry: dict[str, Any],
    flow_domain: dict[str, Any],
    boundary_mapping: dict[str, Any],
    mesh_size_mm: float,
    route: str = "occ_to_stl",
) -> dict[str, Any]:
    """Export a closed OCC-derived shell and independently addressable port patches."""
    nodes, grouped_faces = read_msh_surface_regions(surface_mesh, region_names)
    port_faces: dict[str, list[tuple[int, int, int]]] = {
        "inflow": [], "outflow": [],
    }
    subregion_records: dict[str, dict[str, Any]] = {}
    region_triangle_counts: dict[str, int] = {}

    wall_faces = grouped_faces["wall"]
    wall_patch = stl.parent / f"{stl.stem}.wall.stl"
    write_binary_stl(
        wall_patch, nodes, wall_faces, "wall",
        header_prefix="OneFLOW Crawford Y-junction OCC-to-STL",
    )
    region_triangle_counts["wall"] = len(wall_faces)
    region_records = {
        "wall": {
            "file": wall_patch.name,
            "sha256": sha256_file(wall_patch),
            "triangle_count": len(wall_faces),
        }
    }

    for port in LEG_IDS:
        role = boundary_mapping["port_boundary_roles"][port]
        name = f"{port}_{role}"
        faces = grouped_faces[name]
        port_faces[role].extend(faces)
        patch = stl.parent / f"{stl.stem}.{name}.stl"
        write_binary_stl(
            patch, nodes, faces, name,
            header_prefix="OneFLOW Crawford Y-junction OCC-to-STL",
        )
        subregion_records[name] = {
            "parent_region": role,
            "file": patch.name,
            "sha256": sha256_file(patch),
            "triangle_count": len(faces),
        }
        region_triangle_counts[name] = len(faces)

    for role in ("inflow", "outflow"):
        faces = port_faces[role]
        if not faces:
            raise RuntimeError(f"Crawford Y-junction has no {role} port triangles")
        patch = stl.parent / f"{stl.stem}.{role}.stl"
        write_binary_stl(
            patch, nodes, faces, role,
            header_prefix="OneFLOW Crawford Y-junction OCC-to-STL",
        )
        region_records[role] = {
            "file": patch.name,
            "sha256": sha256_file(patch),
            "triangle_count": len(faces),
        }
        region_triangle_counts[role] = len(faces)

    closed_faces = [*wall_faces, *port_faces["inflow"], *port_faces["outflow"]]
    write_binary_stl(
        stl, nodes, closed_faces, "closed-fluid-domain",
        header_prefix="OneFLOW Crawford Y-junction OCC-to-STL",
    )
    source_topology = _validate_source_stl(stl)
    region_manifest = {
        "schema": "oneflow.stl-surface-regions",
        "version": 1,
        "organization": "partitioned",
        "closed_surface_sha256": sha256_file(stl),
        "regions": region_records,
        "subregions": subregion_records,
    }
    region_manifest_path = stl.parent / "region_manifest.json"
    region_manifest_path.write_text(
        json.dumps(region_manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    geometry_manifest = {
        "schema": "oneflow.stl-geometry-manifest",
        "version": 1,
        "asset_id": "geometry.pipe_y_junction.crawford_2005",
        "geometry": "crawford_2005_y_junction",
        "geometry_source": route,
        "units": "mm",
        "benchmark_id": junction_geometry.get("benchmark_id"),
        "flow_configuration": flow_configuration,
        "parameters": {
            "junction_geometry": junction_geometry,
            "flow_domain": flow_domain,
            "boundary_mapping": boundary_mapping,
            "mesh_size_mm": mesh_size_mm,
        },
        "generator": {
            "name": "gmsh_opencascade_surface_export",
            "version": "1.0",
            "source": "occ_to_stl/python/run_case.py",
            "route_entrypoint": f"{route}/python/run_case.py",
        },
        "surface_mesh": {
            "file": surface_mesh.name,
            "sha256": sha256_file(surface_mesh),
        },
        "stl_file": stl.name,
        "stl_sha256": sha256_file(stl),
        "source_topology": source_topology,
        "region_manifest": "region_manifest.json",
        "region_triangle_counts": region_triangle_counts,
    }
    manifest_path = stl.with_suffix(".geometry.json")
    manifest_path.write_text(
        json.dumps(geometry_manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return geometry_manifest


def run_case(
    case_directory: Path,
    gmsh: str = "gmsh",
    mesh_size_mm: float = 5.08,
    flow_configuration: str = "dividing",
    timeout_seconds: float = DEFAULT_TIMEOUT_SECONDS,
    *,
    refresh_events: bool = True,
    route: str = "occ_to_stl",
) -> Path:
    """Build an OCC shell, export/reimport STL, and tetrahedralize the STL domain."""
    if route not in {"occ_to_stl", "manual_stl"}:
        raise ValueError(f"Unsupported Y-junction STL route alias: {route!r}")
    implementation_id = (
        "pipe_y_junction.crawford_2005.occ_to_stl"
        if route == "occ_to_stl"
        else "pipe_y_junction.crawford_2005.manual_stl.python"
    )
    if not math.isfinite(mesh_size_mm) or mesh_size_mm <= 0.0:
        raise ValueError("mesh_size_mm must be positive and finite")
    if not math.isfinite(timeout_seconds) or timeout_seconds <= 0.0:
        raise ValueError("timeout_seconds must be positive and finite")
    workspace = Path(case_directory).expanduser().resolve()
    if workspace == REPOSITORY_ROOT or REPOSITORY_ROOT in workspace.parents:
        raise ValueError("Generated Y-junction assets must stay outside the source tree.")

    benchmark = load_benchmark()
    junction_geometry = build_junction_geometry_model(benchmark)
    flow_domain = build_flow_domain_model(
        benchmark, flow_configuration, junction_geometry
    )
    boundary_mapping = build_flow_boundary_mapping(
        benchmark, flow_configuration, flow_domain
    )
    region_names = (
        "wall",
        *(f"{port}_{boundary_mapping['port_boundary_roles'][port]}" for port in LEG_IDS),
    )

    inputs = workspace / "input" / flow_configuration
    results = workspace / "results"
    events = workspace / "events"
    inputs.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    events.mkdir(parents=True, exist_ok=True)
    if refresh_events:
        refresh_implementation_event_directory(events)

    stem = f"crawford_2005_y_junction_{flow_configuration}"
    route_stem = "occ" if route == "occ_to_stl" else "manual"
    geometry_file = inputs / f"{stem}.{route_stem}.geo"
    surface_mesh = inputs / f"{stem}.{route_stem}_surface.msh"
    stl_file = inputs / f"{stem}.{route_stem}.stl"
    mesh_file = results / f"{stem}.{route}.msh"
    report_file = results / f"{stem}.{route}.report.json"
    geometry_file.unlink(missing_ok=True)
    surface_mesh.unlink(missing_ok=True)
    stl_file.unlink(missing_ok=True)
    stl_file.with_suffix(".geometry.json").unlink(missing_ok=True)
    (inputs / "region_manifest.json").unlink(missing_ok=True)
    for name in ("wall", "inflow", "outflow", *region_names[1:]):
        (inputs / f"{stl_file.stem}.{name}.stl").unlink(missing_ok=True)
    mesh_file.unlink(missing_ok=True)
    mesh_file.with_suffix(".report.json").unlink(missing_ok=True)
    report_file.unlink(missing_ok=True)

    with ImplementationStageEvent(
        events / f"source_geometry_generation.{flow_configuration}.events.jsonl",
        "source_geometry_generation",
        implementation_id=implementation_id,
        module="y_junction_occ",
    ):
        geometry_file.write_text(
            build_geo_text(benchmark, flow_configuration, mesh_size_mm),
            encoding="ascii",
        )

    executable = shutil.which(gmsh) or gmsh
    with ImplementationStageEvent(
        events / f"surface_mesh_generation.{flow_configuration}.events.jsonl",
        "surface_mesh_generation",
        implementation_id=implementation_id,
        module="gmsh",
    ):
        try:
            process = subprocess.run(
                [
                    executable, str(geometry_file), "-2", "-format", "msh4",
                    "-o", str(surface_mesh),
                ],
                cwd=workspace,
                check=True,
                capture_output=True,
                text=True,
                timeout=timeout_seconds,
            )
        except subprocess.CalledProcessError as error:
            detail = error.stderr or error.stdout or str(error)
            raise RuntimeError(f"Gmsh OCC surface meshing failed: {detail[-8000:]}") from error
        except subprocess.TimeoutExpired as error:
            detail = error.stderr or error.stdout or "no process output was captured"
            raise RuntimeError(
                f"Gmsh OCC surface meshing timed out after {timeout_seconds:g} seconds: "
                f"{detail[-8000:]}"
            ) from error
        if not surface_mesh.is_file() or surface_mesh.stat().st_size <= 0:
            raise RuntimeError("Gmsh did not produce the OCC surface MSH file")
    with ImplementationStageEvent(
        events / f"surface_mesh_validation.{flow_configuration}.events.jsonl",
        "surface_mesh_validation",
        implementation_id=implementation_id,
        module="grid.stl_to_gmsh.gmsh_msh",
    ):
        _nodes, surface_regions, msh_version = read_surface_triangles(
            surface_mesh, required_groups=region_names
        )
        if msh_version != "4.1":
            raise RuntimeError(
                f"Expected an ASCII MSH 4.1 OCC surface mesh, got {msh_version!r}"
            )
        empty_regions = [name for name in region_names if not surface_regions.get(name)]
        if empty_regions:
            raise RuntimeError(
                f"OCC surface mesh has empty named regions: {empty_regions}"
            )

    with ImplementationStageEvent(
        events / f"surface_export.{flow_configuration}.events.jsonl",
        "surface_export",
        implementation_id=implementation_id,
        module="grid.stl_to_gmsh.surface_mesh_export",
    ):
        geometry_manifest = _export_occ_surface(
            surface_mesh,
            stl_file,
            region_names,
            flow_configuration=flow_configuration,
            junction_geometry=junction_geometry,
            flow_domain=flow_domain,
            boundary_mapping=boundary_mapping,
            mesh_size_mm=mesh_size_mm,
            route=route,
        )

    from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh

    with ImplementationStageEvent(
        events / f"volume_mesh_generation.{flow_configuration}.events.jsonl",
        "volume_mesh_generation",
        implementation_id=implementation_id,
        module="grid.stl_to_gmsh.generate_volume_mesh",
    ):
        mesh_report = generate_volume_mesh(
            stl_file,
            mesh_file,
            executable,
            mesh_size_mm,
            mesh_size_mm,
            physical_subregions=list(region_names[1:]),
            gmsh_timeout_seconds=timeout_seconds,
            surface_organization="partitioned",
            region_surface_topology="preserve",
        )
        if mesh_report.get("validated") is not True:
            raise RuntimeError(
                "OCC-to-STL volume meshing did not pass the shared region-aware mesh contract"
            )

    with ImplementationStageEvent(
        events / f"volume_mesh_validation.{flow_configuration}.events.jsonl",
        "volume_mesh_validation",
        implementation_id=implementation_id,
        module="run_case",
    ):
        summary = _validate_mesh(mesh_file, boundary_mapping)

    report = {
        "schema": "oneflow.y-junction.route-validation",
        "version": 1,
        "route": route,
        "implementation": "python",
        "implementation_id": implementation_id,
        "flow_configuration": flow_configuration,
        "domain_lengths_diameters": {
            leg_id: leg["length_diameters"]
            for leg_id, leg in flow_domain["legs"].items()
        },
        "domain_length_source": flow_domain["length_source"],
        "port_boundary_roles": boundary_mapping["port_boundary_roles"],
        "inflow_ports": boundary_mapping["inflow_ports"],
        "outflow_ports": boundary_mapping["outflow_ports"],
        "geometry_file": str(geometry_file),
        "surface_mesh_file": str(surface_mesh),
        "stl_file": str(stl_file),
        "geometry_manifest": geometry_manifest,
        "source_topology": geometry_manifest["source_topology"],
        "mesh_file": str(mesh_file),
        "mesh_report": mesh_report,
        "mesh_summary": summary,
        "gmsh": {
            "executable": executable,
            "surface_stdout_tail": process.stdout[-4000:],
            "surface_stderr_tail": process.stderr[-4000:],
        },
        "validated": True,
    }
    report_file.write_text(
        json.dumps(report, indent=2, sort_keys=True, default=str) + "\n",
        encoding="utf-8",
    )
    print(
        f"PASS: Crawford Y-junction {flow_configuration} {route} MSH 4.1 validated: "
        f"{mesh_file}",
        flush=True,
    )
    return mesh_file


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", default="gmsh")
    parser.add_argument("--mesh-size-mm", type=float, default=5.08)
    parser.add_argument(
        "--flow-configuration",
        choices=("dividing", "combining", "both"),
        default="both",
        help="Generate one flow configuration or both benchmark configurations (GUI default).",
    )
    parser.add_argument("--timeout-seconds", type=float, default=DEFAULT_TIMEOUT_SECONDS)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        configurations = (
            ("dividing", "combining")
            if args.flow_configuration == "both"
            else (args.flow_configuration,)
        )
        for index, configuration in enumerate(configurations):
            run_case(
                args.case_directory,
                args.gmsh,
                args.mesh_size_mm,
                configuration,
                args.timeout_seconds,
                refresh_events=(index == 0),
            )
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
        parser.exit(2, f"Y-junction occ_to_stl failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
