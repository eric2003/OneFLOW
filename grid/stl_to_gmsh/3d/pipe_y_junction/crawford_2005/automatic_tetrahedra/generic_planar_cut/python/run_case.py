#!/usr/bin/env python3
"""Run the blind-input, geometry-neutral three-plane Crawford Y-junction route."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[8]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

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
from grid.stl_import.reader import read_stl  # noqa: E402
from grid.stl_import.port_topology import (  # noqa: E402
    compare_port_boundary_topology,
    validate_cut_boundary_provenance,
)
from grid.stl_import.surface_validation import validate_surface_cut_artifacts  # noqa: E402
from grid.stl_import.validation import analyze_surface  # noqa: E402
from grid.stl_to_gmsh.converter import inspect_msh4  # noqa: E402
from grid.stl_to_gmsh.gmsh_msh import read_surface_triangles  # noqa: E402
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh  # noqa: E402
from grid.stl_to_gmsh.surface_mesh_export import (  # noqa: E402
    sha256_file,
    write_binary_stl,
)
from tools.verification.implementation_events import (  # noqa: E402
    ImplementationStageEvent,
    prepare_implementation_event_directory,
)

DEFAULT_SOURCE_SURFACE_MESH_SIZE_MM = 5.08
DEFAULT_VOLUME_MESH_SIZE_MM = 5.08
# Crawford's current acceptance target is an exact zero-inset terminal cut.
DEFAULT_CUT_INSET_DIAMETER_FACTOR = 0.0
VOLUME_SURFACE_TOPOLOGY = "classify_reparametrize"
CUT_TOLERANCE_MM = 1.0e-3
DEFAULT_TIMEOUT_SECONDS = 120.0


def build_cut_planes(
    flow_domain: dict[str, Any],
    boundary_mapping: dict[str, Any],
    diameter_mm: float,
    inset_diameter_factor: float = DEFAULT_CUT_INSET_DIAMETER_FACTOR,
) -> list[dict[str, Any]]:
    """Build three case-owned port planes without embedding CFD roles in the cutter."""
    if not math.isfinite(diameter_mm) or diameter_mm <= 0.0:
        raise ValueError("diameter_mm must be positive and finite")
    if not math.isfinite(inset_diameter_factor) or inset_diameter_factor < 0.0:
        raise ValueError("cut inset diameter factor must be finite and non-negative")
    roles = boundary_mapping.get("port_boundary_roles")
    legs = flow_domain.get("legs")
    if not isinstance(roles, dict) or set(roles) != set(LEG_IDS):
        raise ValueError("boundary mapping must assign every geometric port exactly once")
    if not isinstance(legs, dict) or set(legs) != set(LEG_IDS):
        raise ValueError("flow domain must contain all three geometric ports")

    inset_mm = diameter_mm * inset_diameter_factor
    planes = []
    for leg_id in LEG_IDS:
        leg = legs[leg_id]
        direction = tuple(float(value) for value in leg["direction"])
        length_mm = float(leg["length_mm"])
        cut_distance = length_mm - inset_mm
        if not math.isfinite(cut_distance) or cut_distance <= 0.0:
            raise ValueError(f"{leg_id} cut plane lies at or behind the junction origin")
        point = [float(value) * cut_distance for value in direction]
        planes.append({
            "name": leg_id,
            "point": point,
            "normal": list(direction),
            # Keep the half-space facing the junction; the new cap normal points outward.
            "keep_positive": False,
            "boundary": {
                "subregion_name": f"{leg_id}_{roles[leg_id]}",
                "parent_region": roles[leg_id],
            },
        })
    return planes


def _run(command: list[str], label: str, cwd: Path, timeout: float) -> dict[str, str]:
    try:
        result = subprocess.run(
            command, cwd=cwd, check=True, capture_output=True, text=True,
            timeout=timeout,
        )
    except subprocess.CalledProcessError as error:
        detail = error.stderr or error.stdout or str(error)
        raise RuntimeError(f"{label} failed: {detail[-8000:]}") from error
    except subprocess.TimeoutExpired as error:
        detail = error.stderr or error.stdout or "no process output was captured"
        raise RuntimeError(
            f"{label} timed out after {timeout:g} seconds: {str(detail)[-8000:]}"
        ) from error
    return {"stdout_tail": result.stdout[-4000:], "stderr_tail": result.stderr[-4000:]}


def _validate_source_stl(path: Path) -> dict[str, Any]:
    if not path.is_file() or path.stat().st_size == 0:
        raise RuntimeError(f"Source STL is missing or empty: {path}")
    from grid.stl_import.reader import read_stl

    topology = analyze_surface(read_stl(path))
    if (
        topology.get("status") != "valid"
        or topology.get("closed") is not True
        or topology.get("edge_manifold") is not True
        or topology.get("consistently_oriented") is not True
        or topology.get("connected_component_count") != 1
        or topology.get("volume_mesh_ready") is not True
    ):
        raise RuntimeError("Generated Y-junction source STL is not one valid closed shell")
    return topology


def _validate_mesh(mesh: Path, boundary_mapping: dict[str, Any]) -> dict[str, Any]:
    if not mesh.is_file() or mesh.stat().st_size == 0:
        raise RuntimeError(f"Gmsh did not produce a non-empty MSH file: {mesh}")
    summary = inspect_msh4(mesh)
    if not str(summary.get("format", "")).startswith("4.1"):
        raise RuntimeError(f"Expected MSH 4.1 output, got {summary.get('format')!r}")
    expected = {
        (2, "wall"),
        (3, "fluid_domain"),
        *((2, f"{port}_{role}") for port, role
          in boundary_mapping["port_boundary_roles"].items()),
    }
    actual = {
        (int(item["dimension"]), str(item["name"]))
        for item in summary.get("physical_groups", [])
    }
    if actual != expected:
        raise RuntimeError(
            f"Y-junction Physical Groups {sorted(actual)} do not match {sorted(expected)}"
        )
    counts = {
        (int(item["dimension"]), str(item["name"])): int(item.get("element_count", 0))
        for item in summary.get("physical_groups", [])
    }
    empty = sorted(
        f"{dimension}:{name}" for dimension, name in expected
        if counts.get((dimension, name), 0) <= 0
    )
    if empty:
        raise RuntimeError(f"Y-junction mesh has empty Physical Groups: {empty}")
    if int(summary.get("triangle_elements", 0)) <= 0:
        raise RuntimeError("Y-junction MSH has no TRI_3 boundary elements")
    if int(summary.get("tetrahedron_elements", 0)) <= 0:
        raise RuntimeError("Y-junction MSH has no TETRA_4 volume elements")
    return summary


def run_case(
    case_directory: Path,
    gmsh: str = "gmsh",
    volume_mesh_size_mm: float = DEFAULT_VOLUME_MESH_SIZE_MM,
    flow_configuration: str = "dividing",
    source_surface_mesh_size_mm: float = DEFAULT_SOURCE_SURFACE_MESH_SIZE_MM,
    cut_inset_diameter_factor: float = DEFAULT_CUT_INSET_DIAMETER_FACTOR,
    timeout_seconds: float = DEFAULT_TIMEOUT_SECONDS,
    geometry_executable: Path | None = None,
) -> Path:
    """Generate a source STL, cut it with the selected CORE, validate, then mesh."""
    for value, label in (
        (volume_mesh_size_mm, "volume_mesh_size_mm"),
        (source_surface_mesh_size_mm, "source_surface_mesh_size_mm"),
        (timeout_seconds, "timeout_seconds"),
    ):
        if not math.isfinite(value) or value <= 0.0:
            raise ValueError(f"{label} must be positive and finite")
    if not math.isfinite(cut_inset_diameter_factor) or cut_inset_diameter_factor < 0.0:
        raise ValueError("cut_inset_diameter_factor must be finite and non-negative")
    if flow_configuration not in ("dividing", "combining"):
        raise ValueError(f"Unsupported Y-junction flow configuration: {flow_configuration}")

    executable = shutil.which(gmsh) or (
        str(Path(gmsh).expanduser().resolve())
        if Path(gmsh).expanduser().is_file() else None
    )
    if not executable:
        raise FileNotFoundError(f"Gmsh executable was not found: {gmsh}")
    if geometry_executable is not None:
        geometry_executable = Path(geometry_executable).expanduser().resolve()
        if not geometry_executable.is_file():
            raise FileNotFoundError(f"OneFLOW_Geometry_CLI does not exist: {geometry_executable}")

    implementation_language = "cpp" if geometry_executable is not None else "python"
    implementation_id = (
        "pipe_y_junction.crawford_2005.generic_planar_cut."
        + implementation_language
    )
    workspace = Path(case_directory).expanduser().resolve()
    if workspace == ROOT or ROOT in workspace.parents:
        raise ValueError("Generated Y-junction assets must stay outside the OneFLOW source tree")

    benchmark = load_benchmark()
    junction = build_junction_geometry_model(benchmark)
    domain = build_flow_domain_model(benchmark, flow_configuration, junction)
    boundary = build_flow_boundary_mapping(benchmark, flow_configuration, domain)
    planes = build_cut_planes(
        domain, boundary, float(junction["diameter_mm"]), cut_inset_diameter_factor,
    )
    region_names = (
        "wall",
        *(f"{port}_{boundary['port_boundary_roles'][port]}" for port in LEG_IDS),
    )

    inputs = workspace / "input" / flow_configuration
    results = workspace / "results"
    events = workspace / "events"
    inputs.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    prepare_implementation_event_directory(events)

    stem = f"crawford_2005_y_junction_{flow_configuration}.generic_planar_cut"
    source_geo = inputs / f"{stem}.source.geo"
    source_msh = inputs / f"{stem}.source.surface.msh"
    source_stl = inputs / f"{stem}.source.stl"
    planes_file = inputs / f"{stem}.planes.json"
    cut_directory = inputs / f"{stem}.cut"
    mesh = results / f"{stem}.msh"
    route_report = results / f"{stem}.route-report.json"

    # Only remove artifacts owned by this invocation, all beneath its isolated workspace.
    for path in (
        source_geo, source_msh, source_stl, planes_file, mesh,
        mesh.with_suffix(".geo"), mesh.with_suffix(".report.json"), route_report,
    ):
        path.unlink(missing_ok=True)
    if cut_directory.exists():
        shutil.rmtree(cut_directory)

    timings: dict[str, float] = {}
    source_geo.write_text(
        build_geo_text(benchmark, flow_configuration, source_surface_mesh_size_mm),
        encoding="ascii",
    )
    with ImplementationStageEvent(
        events / "source_surface_mesh_generation.events.jsonl",
        "source_surface_mesh_generation",
        implementation_id=implementation_id,
        module="y_junction_occ",
    ):
        started = time.perf_counter()
        source_execution = _run(
            [executable, str(source_geo), "-2", "-format", "msh4", "-o", str(source_msh)],
            "Y-junction source surface meshing", workspace, timeout_seconds,
        )
        timings["source_surface_mesh_generation"] = time.perf_counter() - started

    with ImplementationStageEvent(
        events / "source_stl_export.events.jsonl",
        "source_stl_export",
        implementation_id=implementation_id,
        module="grid.stl_to_gmsh.surface_mesh_export",
    ):
        nodes, grouped_faces, msh_version = read_surface_triangles(
            source_msh, required_groups=region_names,
        )
        if msh_version != "4.1":
            raise RuntimeError(f"Expected source MSH 4.1, got {msh_version!r}")
        missing = [name for name in region_names if not grouped_faces.get(name)]
        if missing:
            raise RuntimeError(f"Source surface mesh has empty port/wall groups: {missing}")
        all_faces = [face for name in region_names for face in grouped_faces[name]]
        write_binary_stl(
            source_stl, nodes, all_faces, "blind-y-junction-source",
            header_prefix="OneFLOW Crawford Y-junction generic planar cut source",
        )
        source_topology = _validate_source_stl(source_stl)

    planes_document = {
        "schema": "oneflow.generic-multi-plane-cut-request",
        "version": 1,
        "planes": planes,
        "tolerance": CUT_TOLERANCE_MM,
        "generate_caps": True,
        # Cut-plane intersections within the geometric tolerance must be snapped
        # onto the requested plane so regenerated port caps are strictly planar.
        # This preserves perimeter topology while allowing sub-tolerance coordinate correction.
        "source_vertex_policy": "snap",
        # Zero inset is a real three-plane cut: remove coincident source caps
        # and reconstruct all three from the cut boundary loops.
        "regenerate_coincident_caps": cut_inset_diameter_factor == 0.0,
    }
    planes_file.write_text(
        json.dumps(planes_document, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    started = time.perf_counter()
    if geometry_executable is None:
        with ImplementationStageEvent(
            events / "surface_cut.events.jsonl",
            "surface_cut",
            implementation_id=implementation_id,
            module="grid.stl_import.cut_surface_cli",
        ):
            cut_execution = _run(
                [
                    sys.executable, "-B", "-m", "grid.stl_import.cut_surface_cli",
                    "--input", str(source_stl),
                    "--output-directory", str(cut_directory),
                    "--planes-json", str(planes_file),
                    "--events-file", str(events / "surface_cut_cli.events.jsonl"),
                    "--implementation-id", implementation_id,
                    "--stage-id", "surface_cut",
                    *(["--regenerate-coincident-caps"] if cut_inset_diameter_factor == 0.0 else []),
                ],
                "Generic three-plane STL cutting", ROOT, timeout_seconds,
            )
    else:
        cut_execution = _run(
            [
                str(geometry_executable), "cut-request",
                "--input", str(source_stl),
                "--request", str(planes_file),
                "--output-directory", str(cut_directory),
                "--events", str(events / "surface_cut.events.jsonl"),
                "--export-events", str(events / "cut_surface_export.events.jsonl"),
                "--implementation-id", implementation_id,
                "--stage-id", "surface_cut",
            ],
            "Native C++ generic three-plane STL cutting", ROOT, timeout_seconds,
        )
    timings["surface_cut"] = time.perf_counter() - started

    cut_stl = cut_directory / "closed_surface.stl"
    cut_manifest = cut_directory / "region_manifest.json"
    cut_report = cut_directory / "cut_report.json"
    validation_report_path = cut_directory / "surface_validation.report.json"
    with ImplementationStageEvent(
        events / "surface_validation.events.jsonl",
        "surface_validation",
        implementation_id=implementation_id,
        module="grid.stl_import.surface_validation",
    ):
        validation_report = validate_surface_cut_artifacts(
            cut_stl, cut_manifest, cut_report, planes,
            implementation_id=implementation_id,
            language=implementation_language,
        )
        validation_report_path.write_text(
            json.dumps(validation_report, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )

    # Zero inset coincides with the original end cap and must preserve its
    # 16 feature vertices. A nonzero inset intersects the triangulated side
    # wall; its boundary may have more vertices, each with auditable lineage.
    cut_summary = json.loads(cut_report.read_text(encoding="utf-8"))
    expected_source_sha256 = sha256_file(source_stl)
    if cut_summary.get("input_stl_sha256") != expected_source_sha256:
        raise RuntimeError(
            "Cut provenance report does not identify the exact source STL "
            "used by the Y-junction route"
        )
    port_topology_reports = {}
    inset_mm = junction["diameter_mm"] * cut_inset_diameter_factor
    plane_by_name = {plane["name"]: plane for plane in planes}
    for port in LEG_IDS:
        if cut_inset_diameter_factor == 0.0:
            subregion = f"{port}_{boundary['port_boundary_roles'][port]}"
            direction = tuple(float(value) for value in domain["legs"][port]["direction"])
            source_port_triangles = [
                tuple(
                    tuple(float(nodes[node_id][axis]) - direction[axis] * inset_mm for axis in range(3))
                    for node_id in face
                )
                for face in grouped_faces[subregion]
            ]
            cut_port_triangles = read_stl(cut_directory / f"{subregion}.stl")
            topology_report = compare_port_boundary_topology(
                source_port_triangles, cut_port_triangles,
                expected_vertex_count=16, relative_tolerance=2.0e-5,
            )
        else:
            plane = plane_by_name[port]
            topology_report = validate_cut_boundary_provenance(
                cut_summary.get("boundary_vertex_provenance", {}).get(port, []),
                plane_name=port, plane_point=tuple(float(v) for v in plane["point"]),
                plane_normal=tuple(float(v) for v in plane["normal"]),
                tolerance=CUT_TOLERANCE_MM,
                source_edge_records=cut_summary.get("source_edge_records"),
                source_edge_count=cut_summary.get("source_edge_count"),
            )
        port_topology_reports[port] = topology_report
        if not topology_report["passed"]:
            raise RuntimeError(
                f"Y-junction cut port {port} failed its "
                f"{topology_report.get('validation_mode', 'source perimeter')} "
                f"topology/provenance check: {json.dumps(topology_report, sort_keys=True)}"
            )
    with ImplementationStageEvent(
        events / "volume_mesh_generation.events.jsonl",
        "volume_mesh_generation",
        implementation_id=implementation_id,
        module="grid.stl_to_gmsh.generate_volume_mesh",
    ):
        started = time.perf_counter()
        volume_report = generate_volume_mesh(
            cut_stl, mesh, executable,
            volume_mesh_size_mm, volume_mesh_size_mm,
            physical_subregions=[
                f"{port}_{boundary['port_boundary_roles'][port]}" for port in LEG_IDS
            ],
            gmsh_timeout_seconds=timeout_seconds,
            surface_organization="partitioned",
            region_surface_topology=VOLUME_SURFACE_TOPOLOGY,
            gmsh_algorithm_3d=10,
        )
        if volume_report.get("validated") is not True:
            raise RuntimeError("Y-junction generic cut failed shared region-aware volume meshing")
        mesh_summary = _validate_mesh(mesh, boundary)
        timings["volume_mesh_generation"] = time.perf_counter() - started

    if cut_inset_diameter_factor == 0.0:
        caps = cut_summary.get("caps", {})
        missing_regeneration = [
            plane["boundary"]["subregion_name"]
            for plane in planes
            if (
                caps.get(plane["boundary"]["subregion_name"], {}).get("generated") is not True
                or caps.get(plane["boundary"]["subregion_name"], {}).get("reused_from_source") is not False
            )
        ]
        if missing_regeneration:
            raise RuntimeError(
                "Zero-inset Y-junction test must truly cut and regenerate all three "
                f"coincident port caps; failed ports: {missing_regeneration}"
            )

        def triangle_area(triangles):
            total = 0.0
            for a, b, c in triangles:
                ab = tuple(b[axis] - a[axis] for axis in range(3))
                ac = tuple(c[axis] - a[axis] for axis in range(3))
                cross = (
                    ab[1] * ac[2] - ab[2] * ac[1],
                    ab[2] * ac[0] - ab[0] * ac[2],
                    ab[0] * ac[1] - ab[1] * ac[0],
                )
                total += 0.5 * math.sqrt(sum(value * value for value in cross))
            return total

        # The source port patches and reconstructed cut caps are independently
        # triangulated. Compare their geometric area, not triangle connectivity.
        for port in LEG_IDS:
            subregion = f"{port}_{boundary['port_boundary_roles'][port]}"
            source_triangles = [
                tuple(nodes[node_id] for node_id in face)
                for face in grouped_faces[subregion]
            ]
            reconstructed_triangles = read_stl(cut_directory / f"{subregion}.stl")
            source_area = triangle_area(source_triangles)
            reconstructed_area = triangle_area(reconstructed_triangles)
            area_scale = max(source_area, 1.0)
            if abs(source_area - reconstructed_area) > area_scale * 2.0e-5:
                raise RuntimeError(
                    f"Zero-inset reconstructed cap {subregion} does not match its "
                    f"source end-face area: source={source_area:.12g}, "
                    f"reconstructed={reconstructed_area:.12g}"
                )

            def boundary_vertices(triangles):
                edge_uses = {}
                for triangle in triangles:
                    for index in range(3):
                        a, b = triangle[index], triangle[(index + 1) % 3]
                        edge = tuple(sorted((a, b)))
                        edge_uses[edge] = edge_uses.get(edge, 0) + 1
                return {
                    point
                    for edge, count in edge_uses.items()
                    if count == 1
                    for point in edge
                }

            source_boundary = boundary_vertices(source_triangles)
            reconstructed_boundary = boundary_vertices(reconstructed_triangles)
            boundary_scale = max(
                max((math.dist(a, b) for a in source_boundary for b in source_boundary), default=0.0),
                1.0,
            )
            boundary_tolerance = boundary_scale * 2.0e-5
            for source_point in source_boundary:
                distance = min(
                    (math.dist(source_point, point) for point in reconstructed_boundary),
                    default=math.inf,
                )
                if distance > boundary_tolerance:
                    raise RuntimeError(
                        f"Zero-inset reconstructed cap {subregion} boundary differs "
                        f"from its source end face by {distance:.12g} mm"
                    )
            for reconstructed_point in reconstructed_boundary:
                distance = min(
                    (math.dist(reconstructed_point, point) for point in source_boundary),
                    default=math.inf,
                )
                if distance > boundary_tolerance:
                    raise RuntimeError(
                        f"Zero-inset reconstructed cap {subregion} has boundary vertices "
                        f"outside its source end face by {distance:.12g} mm"
                    )
    report = {
        "schema": "oneflow.y-junction.route-validation",
        "version": 1,
        "route": "generic_planar_cut",
        "implementation": implementation_language,
        "implementation_id": implementation_id,
        "flow_configuration": flow_configuration,
        "geometry_source": "independently meshed source STL; blind-input shared multi-plane cutter",
        "geometric_port_identities": list(LEG_IDS),
        "port_boundary_roles": boundary["port_boundary_roles"],
        "inflow_ports": boundary["inflow_ports"],
        "outflow_ports": boundary["outflow_ports"],
        "domain_lengths_diameters": {
            port: leg["length_diameters"] for port, leg in domain["legs"].items()
        },
        "domain_length_source": domain["length_source"],
        "source_surface_mesh_size_mm": source_surface_mesh_size_mm,
        "volume_mesh_size_mm": volume_mesh_size_mm,
        "cut_inset_diameter_factor": cut_inset_diameter_factor,
        "cut_tolerance_mm": CUT_TOLERANCE_MM,
        "source_geometry_file": str(source_geo),
        "source_surface_mesh_file": str(source_msh),
        "source_stl_file": str(source_stl),
        "source_stl_sha256": sha256_file(source_stl),
        "source_surface_topology": source_topology,
        "source_surface_execution": source_execution,
        "cutting_planes": planes,
        "cut_execution": cut_execution,
        "cut_counts": cut_summary.get("counts", {}),
        "cut_caps": cut_summary.get("caps", {}),
        "port_boundary_topology": port_topology_reports,
        "cut_report": str(cut_report),
        "surface_validation_report": str(validation_report_path),
        "surface_validation": validation_report,
        "volume_mesh_report": volume_report,
        "mesh_file": str(mesh),
        "mesh_sha256": sha256_file(mesh),
        "mesh_summary": mesh_summary,
        "stage_timings_seconds": timings,
        "validated": True,
    }
    route_report.write_text(
        json.dumps(report, indent=2, sort_keys=True, default=str) + "\n",
        encoding="utf-8",
    )
    print(
        f"PASS: Crawford Y-junction {flow_configuration} generic planar cut "
        f"MSH 4.1 validated: {mesh}",
        flush=True,
    )
    return mesh


def main(*, use_cpp_core: bool = False) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", default="gmsh")
    parser.add_argument("--flow-configuration", choices=("dividing", "combining"), default="dividing")
    parser.add_argument("--source-surface-mesh-size-mm", type=float, default=DEFAULT_SOURCE_SURFACE_MESH_SIZE_MM)
    parser.add_argument("--volume-mesh-size-mm", type=float, default=DEFAULT_VOLUME_MESH_SIZE_MM)
    parser.add_argument("--cut-inset-diameter-factor", type=float, default=DEFAULT_CUT_INSET_DIAMETER_FACTOR)
    parser.add_argument("--timeout-seconds", type=float, default=DEFAULT_TIMEOUT_SECONDS)
    parser.add_argument("--geometry-executable", type=Path)
    args = parser.parse_args()
    try:
        geometry_executable = args.geometry_executable
        if use_cpp_core and geometry_executable is None:
            from tools.oneflow_gui.executable_discovery import discover_geometry_executable
            geometry_executable = discover_geometry_executable(ROOT)
        run_case(
            args.case_directory,
            args.gmsh,
            args.volume_mesh_size_mm,
            args.flow_configuration,
            args.source_surface_mesh_size_mm,
            args.cut_inset_diameter_factor,
            args.timeout_seconds,
            geometry_executable,
        )
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"Crawford Y-junction Generic Planar Cut failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
