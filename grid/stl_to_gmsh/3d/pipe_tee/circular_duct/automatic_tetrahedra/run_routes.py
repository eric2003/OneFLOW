"""Execution and validation for circular T-junction geometry and STL routes."""
from __future__ import annotations

import hashlib
import json
import math
import shutil
import struct
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True

from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh

from circular_tee_occ import OPERATING_MODES, export_surface, geo_text
from generate_circular_tee_manual import (
    BRANCH_RADIUS, MAIN_RADIUS, generate_surface,
)
from cut_planes import build_circular_tee_cut_planes

PARAMETRIZATION = Path(__file__).resolve().parents[1] / "parametrization"
if str(PARAMETRIZATION) not in sys.path:
    sys.path.insert(0, str(PARAMETRIZATION))
from remesh_circular_tee_wall import remesh_wall_surface

EXPECTED_STL_GROUPS = {
    (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain"),
}
ROUTES = ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut")
GENERIC_SOURCE_TERMINAL_EXTENSION = 0.12
GENERIC_SOURCE_SURFACE_SIZE_CAP = 0.25
MANUAL_STL_SURFACE_MAX_EDGE_LENGTH = 1.5
MANUAL_STL_REMESH_TARGET_SIZE = 0.75
MANUAL_STL_VOLUME_MAX_EDGE_LENGTH = 3.0


def _read_stl_triangles(path: Path) -> list[tuple[tuple[float, float, float], ...]]:
    raw = path.read_bytes()
    triangles = []
    if len(raw) >= 84:
        count = struct.unpack_from("<I", raw, 80)[0]
        if 84 + count * 50 == len(raw):
            for index in range(count):
                values = struct.unpack_from("<12fH", raw, 84 + index * 50)[3:12]
                triangles.append((
                    tuple(values[0:3]), tuple(values[3:6]), tuple(values[6:9]),
                ))
    if not triangles:
        vertices = []
        for line in raw.decode("utf-8-sig").splitlines():
            fields = line.strip().split()
            if fields and fields[0].lower() == "vertex" and len(fields) == 4:
                vertices.append(tuple(float(value) for value in fields[1:4]))
        if not vertices or len(vertices) % 3:
            raise ValueError(f"Cannot read STL triangles from {path}")
        triangles = [
            tuple(vertices[index:index + 3])
            for index in range(0, len(vertices), 3)
        ]
    return triangles


def _write_binary_stl(path: Path, triangles, label: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    header = f"OneFLOW circular T-junction {label}".encode("ascii")[:80]
    with path.open("wb") as stream:
        stream.write(header + bytes(80 - len(header)))
        stream.write(struct.pack("<I", len(triangles)))
        for triangle in triangles:
            a, b, c = triangle
            ux, uy, uz = (b[i] - a[i] for i in range(3))
            vx, vy, vz = (c[i] - a[i] for i in range(3))
            normal = (
                uy * vz - uz * vy,
                uz * vx - ux * vz,
                ux * vy - uy * vx,
            )
            length = math.sqrt(sum(value * value for value in normal))
            if length:
                normal = tuple(value / length for value in normal)
            stream.write(struct.pack(
                "<12fH", *normal, *a, *b, *c, 0,
            ))


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _extract_boundary_loops(stl_path: Path) -> list[list[tuple[float, float, float]]]:
    """Return ordered boundary loops from a triangle STL using the shared weld tolerance."""
    triangles = _read_stl_triangles(stl_path)
    points = [point for triangle in triangles for point in triangle]
    spans = [
        max(point[axis] for point in points) - min(point[axis] for point in points)
        for axis in range(3)
    ]
    diagonal = math.sqrt(sum(value * value for value in spans))
    tolerance = max(diagonal * 1.0e-8, 1.0e-10)
    vertex_ids: dict[tuple[int, int, int], int] = {}
    vertices: list[tuple[float, float, float]] = []
    edge_uses: dict[tuple[int, int], int] = {}
    for triangle in triangles:
        ids = []
        for point in triangle:
            key = tuple(int(round(value / tolerance)) for value in point)
            if key not in vertex_ids:
                vertex_ids[key] = len(vertices)
                vertices.append(point)
            ids.append(vertex_ids[key])
        for first, second in ((ids[0], ids[1]), (ids[1], ids[2]), (ids[2], ids[0])):
            edge = tuple(sorted((first, second)))
            edge_uses[edge] = edge_uses.get(edge, 0) + 1

    adjacency: dict[int, set[int]] = {}
    for (first, second), count in edge_uses.items():
        if count == 1:
            adjacency.setdefault(first, set()).add(second)
            adjacency.setdefault(second, set()).add(first)
        elif count != 2:
            raise ValueError(f"Remeshed wall has an edge used by {count} triangles")

    if not adjacency or any(len(neighbors) != 2 for neighbors in adjacency.values()):
        raise ValueError("Remeshed wall boundary is not a collection of closed loops")

    loops = []
    visited: set[int] = set()
    for start in adjacency:
        if start in visited:
            continue
        loop = [start]
        visited.add(start)
        previous = None
        current = start
        while True:
            candidates = [item for item in adjacency[current] if item != previous]
            if not candidates:
                raise ValueError("Remeshed wall boundary contains an open chain")
            following = candidates[0]
            if following == start:
                break
            if following in visited:
                raise ValueError("Remeshed wall boundary loops intersect or repeat vertices")
            loop.append(following)
            visited.add(following)
            previous, current = current, following
        if len(loop) < 3:
            raise ValueError("Remeshed wall boundary loop has fewer than three vertices")
        loops.append([vertices[index] for index in loop])
    return loops


def _rebuild_port_caps(
    remeshed_wall_stl: Path, manifest: dict, target_size: float,
) -> tuple[dict[str, list], dict[str, list]]:
    """Triangulate each planar port cap against the remeshed wall's exact boundary loop."""
    import gmsh

    subregions = manifest.get("subregions", {})
    if len(subregions) != 3:
        raise ValueError(
            "Circular T-junction remeshing requires three named port subregions; "
            f"found {len(subregions)}"
        )
    loops = _extract_boundary_loops(remeshed_wall_stl)
    if len(loops) != 3:
        raise ValueError(f"Remeshed circular tee wall must have three port loops; found {len(loops)}")

    # Match each remeshed loop to its original named port by geometric center.
    remaining = set(range(len(loops)))
    assignments: dict[str, list[tuple[float, float, float]]] = {}
    for name, item in subregions.items():
        if "center" in item:
            # Wall-only source manifests carry analytic cap centers without
            # triangulating the caps before wall reparametrization.
            source_center = tuple(float(value) for value in item["center"])
            if len(source_center) != 3 or not all(math.isfinite(value) for value in source_center):
                raise ValueError(f"Port {name} has an invalid analytic center: {item['center']}")
        else:
            # Backward compatibility for older closed-shell manifests.
            source_path = remeshed_wall_stl.parent.parent.parent / "input" / item["file"]
            if not source_path.is_file():
                source_path = remeshed_wall_stl.parent.parent / item["file"]
            source_triangles = _read_stl_triangles(source_path)
            source_points = [point for triangle in source_triangles for point in triangle]
            if not source_points:
                raise ValueError(f"Port {name} has no source cap geometry or analytic center")
            source_center = tuple(
                sum(point[axis] for point in source_points) / len(source_points)
                for axis in range(3)
            )
        ranked = sorted(
            (
                math.dist(
                    source_center,
                    tuple(
                        sum(point[axis] for point in loop) / len(loop)
                        for axis in range(3)
                    ),
                ),
                index,
            )
            for index, loop in enumerate(loops) if index in remaining
        )
        if not ranked:
            raise ValueError(f"No unmatched remeshed boundary loop remains for port {name}")
        distance, index = ranked[0]
        if distance > max(1.0e-4, target_size * 0.1):
            raise ValueError(
                f"Cannot match remeshed boundary loop to port {name}: center distance {distance}"
            )
        remaining.remove(index)
        assignments[name] = loops[index]
    if remaining:
        raise ValueError(f"Unassigned remeshed wall boundary loops: {sorted(remaining)}")

    initialized = False
    try:
        gmsh.initialize()
        initialized = True
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        gmsh.option.setNumber("Mesh.MeshSizeMin", target_size * 0.2)
        gmsh.option.setNumber("Mesh.MeshSizeMax", target_size)
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 1)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.model.add("circular_tee_port_caps")

        surface_tags: dict[str, int] = {}
        for name, loop in assignments.items():
            spans = [
                max(point[axis] for point in loop) - min(point[axis] for point in loop)
                for axis in range(3)
            ]
            normal_axis = min(range(3), key=lambda axis: spans[axis])
            if spans[normal_axis] > 1.0e-5:
                raise ValueError(
                    f"Port boundary {name} is not planar: coordinate spans {spans}"
                )
            point_tags = [
                gmsh.model.geo.addPoint(*point, target_size)
                for point in loop
            ]
            line_tags = [
                gmsh.model.geo.addLine(point_tags[index], point_tags[(index + 1) % len(point_tags)])
                for index in range(len(point_tags))
            ]
            curve_loop = gmsh.model.geo.addCurveLoop(line_tags)
            surface_tags[name] = gmsh.model.geo.addPlaneSurface([curve_loop])

        gmsh.model.geo.synchronize()
        for name, loop in assignments.items():
            # Keep every remeshed wall boundary vertex as a cap boundary vertex.
            # This makes the wall/cap seam conformal by construction.
            surface_tag = surface_tags[name]
            boundary = gmsh.model.getBoundary(
                [(2, surface_tag)], combined=False, oriented=False, recursive=False
            )
            for dimension, curve_tag in boundary:
                if dimension == 1:
                    gmsh.model.mesh.setTransfiniteCurve(curve_tag, 2)
        gmsh.model.mesh.generate(2)

        node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
        node_points = {
            int(tag): tuple(float(value) for value in coordinates[3 * index:3 * index + 3])
            for index, tag in enumerate(node_tags)
        }
        caps_by_subregion: dict[str, list] = {}
        for name, surface_tag in surface_tags.items():
            element_types, _, element_node_blocks = gmsh.model.mesh.getElements(2, surface_tag)
            triangles = []
            for element_type, element_nodes in zip(element_types, element_node_blocks):
                if int(element_type) != 2:
                    raise ValueError(
                        f"Port cap {name} contains non-linear/non-triangle element type {element_type}"
                    )
                for offset in range(0, len(element_nodes), 3):
                    ids = [int(value) for value in element_nodes[offset:offset + 3]]
                    triangles.append(tuple(node_points[node_id] for node_id in ids))
            if not triangles:
                raise ValueError(f"Gmsh generated no triangles for port cap {name}")
            caps_by_subregion[name] = triangles

        caps_by_region: dict[str, list] = {}
        for name, item in subregions.items():
            parent = item["parent_region"]
            caps_by_region.setdefault(parent, []).extend(caps_by_subregion[name])
        return caps_by_region, caps_by_subregion
    finally:
        if initialized:
            gmsh.finalize()


def _edge_boundary_directions(triangles: list) -> dict:
    """Return directed boundary edges keyed by tolerance-welded endpoint IDs."""
    edge_uses: dict[tuple, list[tuple]] = {}
    for triangle in triangles:
        keys = [
            tuple(int(round(float(value) / 1.0e-10)) for value in point)
            for point in triangle
        ]
        if len(set(keys)) != 3:
            raise ValueError("Triangle became degenerate during orientation validation")
        for index in range(3):
            start, end = keys[index], keys[(index + 1) % 3]
            edge = tuple(sorted((start, end)))
            edge_uses.setdefault(edge, []).append((start, end))
    if any(len(uses) > 2 for uses in edge_uses.values()):
        raise ValueError("Surface contains a non-manifold edge during orientation validation")
    return {
        edge: uses[0] for edge, uses in edge_uses.items() if len(uses) == 1
    }


def _orient_caps_and_shell(wall_triangles: list, caps_by_subregion: dict[str, list]) -> tuple[list, dict, float]:
    """Orient each cap opposite to its wall seam, then make the closed shell outward."""
    wall_boundary = _edge_boundary_directions(wall_triangles)
    if len(wall_boundary) == 0:
        raise ValueError("Remeshed wall unexpectedly has no open port boundaries")
    covered_edges = set()
    for name, triangles in caps_by_subregion.items():
        cap_boundary = _edge_boundary_directions(triangles)
        if not cap_boundary:
            raise ValueError(f"Rebuilt port cap {name} has no boundary")
        missing = set(cap_boundary) - set(wall_boundary)
        if missing:
            raise ValueError(
                f"Rebuilt port cap {name} does not use the remeshed wall boundary "
                f"({len(missing)} unmatched edges)"
            )
        overlap = covered_edges.intersection(cap_boundary)
        if overlap:
            raise ValueError(f"Multiple rebuilt port caps claim the same wall seam: {name}")
        covered_edges.update(cap_boundary)
        same = sum(cap_boundary[edge] == wall_boundary[edge] for edge in cap_boundary)
        opposite = sum(
            cap_boundary[edge] == (wall_boundary[edge][1], wall_boundary[edge][0])
            for edge in cap_boundary
        )
        if same == len(cap_boundary):
            caps_by_subregion[name] = [
                (triangle[0], triangle[2], triangle[1]) for triangle in triangles
            ]
        elif opposite != len(cap_boundary):
            raise ValueError(
                f"Port cap {name} has inconsistent seam winding: "
                f"{same} same-direction and {opposite} opposite-direction edges"
            )
    if covered_edges != set(wall_boundary):
        raise ValueError(
            "Rebuilt port caps do not cover every remeshed wall boundary edge: "
            f"{len(set(wall_boundary) - covered_edges)} edges remain"
        )

    def signed_volume(triangles):
        total = 0.0
        for a, b, c in triangles:
            total += (
                a[0] * (b[1] * c[2] - b[2] * c[1])
                + a[1] * (b[2] * c[0] - b[0] * c[2])
                + a[2] * (b[0] * c[1] - b[1] * c[0])
            ) / 6.0
        return total

    combined = list(wall_triangles)
    for triangles in caps_by_subregion.values():
        combined.extend(triangles)
    volume = signed_volume(combined)
    if not math.isfinite(volume) or abs(volume) <= 1.0e-12:
        raise ValueError(f"Rebuilt closed shell has invalid signed volume: {volume}")
    if volume < 0.0:
        wall_triangles = [
            (triangle[0], triangle[2], triangle[1]) for triangle in wall_triangles
        ]
        for name, triangles in caps_by_subregion.items():
            caps_by_subregion[name] = [
                (triangle[0], triangle[2], triangle[1]) for triangle in triangles
            ]
        volume = -volume
    return wall_triangles, caps_by_subregion, volume


def _integrate_remeshed_wall(
    surface_file: Path, remeshed_wall_stl: Path, remeshing_report: dict,
) -> dict:
    """Replace only the wall patch, retain port caps, and rebuild region evidence."""
    from grid.stl_to_gmsh.remesh_sparse_surface import audit_stl_surface_topology

    region_manifest_path = surface_file.parent / "region_manifest.json"
    manifest = json.loads(region_manifest_path.read_text(encoding="utf-8"))
    regions = manifest.get("regions", {})
    if not {"wall", "inflow", "outflow"}.issubset(regions):
        raise ValueError("Circular Manual STL region manifest must contain wall/inflow/outflow")

    wall_path = surface_file.parent / regions["wall"]["file"]
    inflow_path = surface_file.parent / regions["inflow"]["file"]
    outflow_path = surface_file.parent / regions["outflow"]["file"]
    wall_triangles = _read_stl_triangles(remeshed_wall_stl)
    if not wall_triangles:
        raise ValueError("Remeshed wall must contain triangles")

    target_size = float(remeshing_report["target_mesh_size"])
    caps_by_region, caps_by_subregion = _rebuild_port_caps(
        remeshed_wall_stl, manifest, target_size,
    )
    if set(caps_by_region) != {"inflow", "outflow"}:
        raise ValueError(
            f"Rebuilt port caps must cover inflow/outflow regions: {sorted(caps_by_region)}"
        )
    inflow_triangles = caps_by_region["inflow"]
    outflow_triangles = caps_by_region["outflow"]
    wall_triangles, caps_by_subregion, signed_shell_volume = _orient_caps_and_shell(
        wall_triangles, caps_by_subregion,
    )
    caps_by_region = {}
    for name, item in manifest["subregions"].items():
        caps_by_region.setdefault(item["parent_region"], []).extend(caps_by_subregion[name])
    inflow_triangles = caps_by_region["inflow"]
    outflow_triangles = caps_by_region["outflow"]

    _write_binary_stl(wall_path, wall_triangles, "outward-oriented reparametrized wall patch")
    for name, triangles in caps_by_subregion.items():
        _write_binary_stl(
            surface_file.parent / manifest["subregions"][name]["file"],
            triangles, f"reconstructed {name} port cap",
        )
        manifest["subregions"][name]["sha256"] = _sha256_file(
            surface_file.parent / manifest["subregions"][name]["file"]
        )
        manifest["subregions"][name]["triangle_count"] = len(triangles)
    _write_binary_stl(inflow_path, inflow_triangles, "reconstructed inflow port caps")
    _write_binary_stl(outflow_path, outflow_triangles, "reconstructed outflow port cap")
    combined = wall_triangles + inflow_triangles + outflow_triangles
    _write_binary_stl(surface_file, combined, "reparametrized closed fluid-domain shell")

    for name, path, triangles in (
        ("wall", wall_path, wall_triangles),
        ("inflow", inflow_path, inflow_triangles),
        ("outflow", outflow_path, outflow_triangles),
    ):
        regions[name]["sha256"] = _sha256_file(path)
        regions[name]["triangle_count"] = len(triangles)
    manifest["closed_surface_sha256"] = _sha256_file(surface_file)
    region_manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    geometry_manifest_path = surface_file.with_suffix(".geometry.json")
    geometry = json.loads(geometry_manifest_path.read_text(encoding="utf-8"))
    geometry["stl_sha256"] = _sha256_file(surface_file)
    case_root = surface_file.parent.parent
    geometry["generator"]["surface_remeshing"] = {
        "algorithm": "gmsh_classify_surfaces_for_reparametrization",
        "source_wall_stl": str(
            Path(remeshing_report["input_stl"]).resolve().relative_to(case_root)
        ).replace("\\\\", "/"),
        "remeshed_wall_stl": str(
            remeshed_wall_stl.resolve().relative_to(case_root)
        ).replace("\\\\", "/"),
        "target_mesh_size": remeshing_report["target_mesh_size"],
        "mesh_metrics": remeshing_report["mesh_metrics"],
        "source_wall_topology": remeshing_report["source_wall_topology"],
        "wall_topology": remeshing_report["wall_topology"],
        "port_cap_reconstruction": "gmsh_planar_triangulation_on_remeshed_wall_boundary",
        "closed_shell_signed_volume": signed_shell_volume,
        "orientation_policy": "match_wall_boundary_then_positive_signed_volume",
    }
    geometry["surface"]["triangle_count"] = len(combined)
    geometry["surface"]["region_triangle_counts"] = {
        name: regions[name]["triangle_count"] for name in ("wall", "inflow", "outflow")
    }
    geometry["surface"]["port_subregion_triangle_counts"] = {
        name: manifest["subregions"][name]["triangle_count"]
        for name in sorted(manifest["subregions"])
    }
    geometry_manifest_path.write_text(
        json.dumps(geometry, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    shell_topology = audit_stl_surface_topology(surface_file)
    shell_topology["euler_characteristic"] = (
        shell_topology["unique_vertex_count"]
        - shell_topology["edge_count"]
        + shell_topology["triangle_count"]
    )
    if shell_topology["euler_characteristic"] != 2:
        raise RuntimeError(
            "Reparametrized closed shell must remain genus-zero (Euler characteristic 2): "
            f"{shell_topology['euler_characteristic']}"
        )
    if shell_topology["boundary_edge_count"] != 0:
        raise RuntimeError(
            "Reparametrized wall does not stitch to the original port caps: "
            f"{shell_topology['boundary_edge_count']} boundary edges remain"
        )
    if shell_topology["nonmanifold_edge_count"] != 0:
        raise RuntimeError("Reparametrized closed shell contains non-manifold edges")
    if shell_topology["duplicate_triangle_count"] != 0:
        raise RuntimeError("Reparametrized closed shell contains duplicate triangles")
    if shell_topology["face_component_count"] != 1:
        raise RuntimeError("Reparametrized closed shell is disconnected")
    return {
        "region_manifest": str(region_manifest_path),
        "geometry_manifest": str(geometry_manifest_path),
        "wall_stl": str(wall_path),
        "closed_shell_topology": shell_topology,
        "region_triangle_counts": geometry["surface"]["region_triangle_counts"],
    }


def _run(command: list[str], label: str, cwd: Path) -> dict:
    try:
        result = subprocess.run(
            command, check=True, capture_output=True, text=True,
            cwd=cwd, timeout=600,
        )
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        detail = getattr(error, "stderr", None) or getattr(error, "stdout", None) or str(error)
        raise RuntimeError(f"{label} failed: {str(detail)[-8000:]}") from error
    return {"stdout_tail": result.stdout[-4000:], "stderr_tail": result.stderr[-4000:]}


def _expected_native_groups(mode: str) -> set[tuple[int, str]]:
    groups = {(2, "wall"), (3, "fluid_domain")}
    groups.update((2, subregion) for _region, subregion in OPERATING_MODES[mode].values())
    return groups


def _validate_mesh(mesh: Path, route: str, mode: str) -> dict:
    if not mesh.is_file():
        raise RuntimeError(f"{route} did not produce the expected mesh: {mesh}")
    summary = inspect_msh4(mesh)
    actual = {
        (item["dimension"], item["name"])
        for item in summary["physical_groups"]
    }
    expected = _expected_native_groups(mode) if route == "occ_native" else EXPECTED_STL_GROUPS
    if actual != expected:
        raise RuntimeError(
            f"{route} Physical Groups {sorted(actual)} do not match {sorted(expected)}"
        )
    counts = {
        (item["dimension"], item["name"]): item.get("element_count", 0)
        for item in summary["physical_groups"]
    }
    empty = sorted(
        f"{dimension}:{name}" for dimension, name in expected
        if counts.get((dimension, name), 0) <= 0
    )
    if empty:
        raise RuntimeError(f"{route} has empty Physical Groups: {empty}")
    if summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
        raise RuntimeError(f"{route} must contain TETRA_4 volume and TRI_3 boundary elements")
    return summary


def _run_generic_planar_cut(
    inputs: Path, mode: str, gmsh: str, mesh_size: float,
) -> tuple[Path, dict, dict]:
    # Generate a clean OCC shell, extend its terminals, then let the
    # geometry-agnostic multi-plane cutter construct the three end caps.
    # This avoids the legacy T-junction SDF/marching-tetrahedra surface generator.
    source_surface = inputs / "generic_planar_cut_source.stl"
    geometry_file = inputs / "generic_planar_cut_source.geo"
    surface_msh = inputs / "generic_planar_cut_source.msh"
    source_mesh_size = min(mesh_size, GENERIC_SOURCE_SURFACE_SIZE_CAP)
    geometry_file.write_text(
        geo_text(
            source_mesh_size, mode, preserve_ports=True,
            terminal_extension=GENERIC_SOURCE_TERMINAL_EXTENSION,
            mesh_size_from_curvature=False,
        ),
        encoding="ascii",
    )
    surface_msh.unlink(missing_ok=True)
    source_surface.unlink(missing_ok=True)
    source_meshing = _run(
        [gmsh, str(geometry_file), "-2", "-format", "msh2", "-o", str(surface_msh)],
        "Generic Planar Cut OCC source-surface meshing",
        inputs,
    )
    exported = export_surface(surface_msh, source_surface, mode, refinement_levels=0)

    mapping = OPERATING_MODES[mode]
    planes = []
    for plane in build_circular_tee_cut_planes():
        parent_region, subregion = mapping[plane["name"]]
        planes.append({
            **plane,
            "subregion": subregion,
            "parent_region": parent_region,
        })
    planes_file = inputs / "generic_planar_cut_planes.json"
    planes_file.write_text(json.dumps({
        "schema": "oneflow.generic-multi-plane-cut-request",
        "version": 1,
        "planes": planes,
        "tolerance": 1.0e-8,
    }, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    cut_directory = inputs / "generic_planar_cut"
    if cut_directory.exists():
        shutil.rmtree(cut_directory)
    repository_root = Path(__file__).resolve().parents[6]
    execution = _run(
        [
            sys.executable, "-B", "-m", "grid.stl_import.cut_surface_cli",
            "--input", str(source_surface),
            "--output-directory", str(cut_directory),
            "--planes-json", str(planes_file),
            "--tolerance", "1e-8",
        ],
        "Generic multi-plane STL surface cutting",
        repository_root,
    )
    report_path = cut_directory / "cut_report.json"
    report = json.loads(report_path.read_text(encoding="utf-8"))
    report["source_shell_terminal_extension"] = GENERIC_SOURCE_TERMINAL_EXTENSION
    report["source_surface_mesh_size"] = source_mesh_size
    report["source_mesh_size_from_curvature"] = False
    report["source_surface_refinement_levels"] = 0
    report["source_geometry_method"] = "Gmsh OpenCASCADE BooleanUnion"
    report["source_meshing"] = source_meshing
    report["source_surface_export"] = exported["surface"]
    report["planes_file"] = str(planes_file)
    report["execution"] = execution
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    artifacts = report["artifacts"]
    return Path(artifacts["closed_surface"]), report, {
        "source_surface_file": str(source_surface),
        "surface_file": artifacts["closed_surface"],
        "region_manifest": artifacts["region_manifest"],
        "source_geometry_file": str(geometry_file),
        "source_surface_mesh": str(surface_msh),
        "source_surface_export": exported,
    }
    
def run_route(
    route: str,
    case_directory: Path,
    gmsh: str,
    mesh_size: float = 3.0,
    operating_mode: str = "main_left_branch_inlets",
) -> Path:
    if route not in ROUTES:
        raise ValueError(f"Unsupported circular T-junction route: {route}")
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    if not math.isfinite(mesh_size) or mesh_size <= 0.0:
        raise ValueError("mesh_size must be positive and finite")
    executable = shutil.which(gmsh) or gmsh
    root = Path(case_directory).expanduser().resolve()
    repository_root = Path(__file__).resolve().parents[6]
    if root == repository_root or repository_root in root.parents:
        raise ValueError("Generated T-junction assets must stay outside the OneFLOW source tree.")
    inputs, results = root / "input", root / "results"
    inputs.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    mesh = results / "circular_tee.msh"
    route_report_path = results / "circular_tee.route-report.json"
    mesh.unlink(missing_ok=True)
    route_report_path.unlink(missing_ok=True)
    mesh.with_suffix(".report.json").unlink(missing_ok=True)

    geometry_file = None
    surface_file = None
    source_surface_file = None
    wall_remeshing_report = None
    wall_remeshing_artifacts = None
    surface_export = None
    geometry_report = None
    cut_report = None
    gmsh_report = {}
    volume_report = None

    if route == "occ_native":
        geometry_file = inputs / "circular_tee_occ_native.geo"
        geometry_file.write_text(
            geo_text(mesh_size, operating_mode, preserve_ports=False)
            + "\nMesh.MshFileVersion = 4.1;\n",
            encoding="ascii",
        )
        gmsh_report = _run(
            [executable, str(geometry_file), "-3", "-format", "msh4", "-o", str(mesh)],
            "OCC Native circular T-junction volume meshing", root,
        )
    elif route == "occ_to_stl":
        geometry_file = inputs / "circular_tee_occ_to_stl.geo"
        surface_mesh_size = mesh_size
        geometry_file.write_text(
            geo_text(surface_mesh_size, operating_mode, preserve_ports=True),
            encoding="ascii",
        )
        surface_msh = inputs / "circular_tee_occ_surface.msh"
        surface_file = inputs / "circular_tee_occ.stl"
        surface_msh.unlink(missing_ok=True)
        surface_file.unlink(missing_ok=True)
        gmsh_report = _run(
            [executable, str(geometry_file), "-2", "-format", "msh2", "-o", str(surface_msh)],
            "OCC surface meshing", root,
        )
        exported = export_surface(surface_msh, surface_file, operating_mode)
        surface_export = {
            "stl": str(exported["stl"]),
            "geometry_manifest": str(exported["geometry_manifest"]),
            "region_manifest": str(exported["region_manifest"]),
            "surface": exported["surface"],
        }
        volume_report = generate_volume_mesh(
            surface_file, mesh, executable, mesh_size * 0.5, mesh_size,
            region_surface_topology="reparametrize", gmsh_timeout_seconds=600,
        )
        if volume_report.get("validated") is not True:
            raise RuntimeError("OCC-to-STL circular T-junction failed the shared volume-mesh contract")
    elif route == "manual_stl":
        # The coarse wall is only a source for Gmsh's parametrization. Do not
        # require its combined wall/cap shell to be closed here: the wall is
        # remeshed first and the original named caps are reattached afterwards.
        generated = generate_surface(
            root, MANUAL_STL_SURFACE_MAX_EDGE_LENGTH, operating_mode,
            validate_closed_shell=False,
        )
        surface_file = generated["stl"]
        source_wall_stl = surface_file.with_name(f"{surface_file.stem}.wall.stl")
        wall_mesh = results / "surface-remeshing" / "circular_tee_wall.msh"
        wall_remeshing_report = remesh_wall_surface(
            source_wall_stl, wall_mesh, MANUAL_STL_REMESH_TARGET_SIZE,
            True, 40.0, 180.0, MAIN_RADIUS, BRANCH_RADIUS,
        )
        if wall_remeshing_report.get("status") != "PASS":
            raise RuntimeError(
                "Circular Manual STL parametrizable-patch wall remeshing failed: "
                f"{wall_remeshing_report.get('error', wall_remeshing_report)}"
            )
        wall_remeshing_artifacts = _integrate_remeshed_wall(
            surface_file, Path(wall_remeshing_report["surface_stl"]),
            wall_remeshing_report,
        )
        geometry_report = json.loads(
            generated["geometry_manifest"].read_text(encoding="utf-8")
        )
        manual_volume_max = min(mesh_size, MANUAL_STL_VOLUME_MAX_EDGE_LENGTH)
        manual_volume_min = min(mesh_size * 0.5, manual_volume_max)
        volume_report = generate_volume_mesh(
            surface_file, mesh, executable, manual_volume_min, manual_volume_max,
            region_surface_topology="preserve", gmsh_timeout_seconds=600,
        )
        if volume_report.get("validated") is not True:
            raise RuntimeError("Manual STL circular T-junction failed the shared volume-mesh contract")
    elif route == "generic_planar_cut":
        surface_file, cut_report, cut_artifacts = _run_generic_planar_cut(
            inputs, operating_mode, executable, mesh_size,
        )
        source_surface_file = cut_artifacts["source_surface_file"]
        geometry_file = Path(cut_artifacts["source_geometry_file"])
        surface_export = {
            "stl": source_surface_file,
            "surface_msh": cut_artifacts["source_surface_mesh"],
            "surface": cut_artifacts["source_surface_export"]["surface"],
            "refinement_levels": 0,
        }
        volume_report = generate_volume_mesh(
            surface_file, mesh, executable, mesh_size, mesh_size,
            region_surface_topology="reparametrize", gmsh_timeout_seconds=600,
        )
        if volume_report.get("validated") is not True:
            raise RuntimeError("Generic Planar Cut circular T-junction failed the shared volume-mesh contract")

    summary = _validate_mesh(mesh, route, operating_mode)
    report = {
        "schema": "oneflow.circular-tee.route-validation",
        "version": 1,
        "route": route,
        "geometry_source": route,
        "geometry_input_policy": "blind_input_no_geometry_metadata" if route == "generic_planar_cut" else "route_native_geometry",
        "geometry_variant": "circular_duct",
        "operating_mode": operating_mode,
        "geometry_file": str(geometry_file) if geometry_file else None,
        "surface_file": str(surface_file) if surface_file else None,
        "source_surface_file": str(source_surface_file) if source_surface_file else None,
        "surface_export": surface_export,
        "geometry_metrics": geometry_report.get("surface") if geometry_report else None,
        "cut_report": cut_report,
        "mesh_file": str(mesh),
        "mesh_summary": summary,
        "volume_mesh_report": str(mesh.with_suffix(".report.json")) if route != "occ_native" else None,
        "surface_remeshing": {
            "applies": route != "occ_native",
            "method": (
                "OCC native surface discretization" if route == "occ_native"
                else (
                    "Gmsh ClassifySurfaces(forReparametrization=True) + CreateGeometry + "
                    "wall-only 2-D remesh + original named port-cap reattachment"
                    if route == "manual_stl" else
                    "OCC surface discretization/export + shared region-aware STL remesher"
                )
            ),
            "target_mesh_size": (
                MANUAL_STL_REMESH_TARGET_SIZE if route == "manual_stl" else mesh_size
            ) if route != "occ_native" else None,
            "length_units": geometry_report.get("units") if geometry_report else "mm",
            "generic_source_surface_mesh_size": cut_report.get("source_surface_mesh_size") if route == "generic_planar_cut" else None,
            "manual_stl_source_wall_actual_max_edge_length": (
                geometry_report.get("generator", {}).get("discretization", {}).get("actual_max_edge_length")
                if route == "manual_stl" else None
            ),
            "manual_stl_remeshed_wall_actual_max_edge_length": (
                wall_remeshing_report.get("mesh_metrics", {}).get("edge_length", {}).get("maximum")
                if wall_remeshing_report else None
            ),
            "manual_stl_source_wall_triangle_count": (
                wall_remeshing_report.get("source_wall_topology", {}).get("triangle_count")
                if wall_remeshing_report else None
            ),
            "manual_stl_remeshed_wall_triangle_count": (
                wall_remeshing_report.get("mesh_metrics", {}).get("surface_triangle_count")
                if wall_remeshing_report else None
            ),
            "requested_volume_mesh_size": mesh_size if route != "occ_native" else None,
            "effective_volume_mesh_size_min": (
                min(mesh_size * 0.5, MANUAL_STL_VOLUME_MAX_EDGE_LENGTH)
                if route == "manual_stl" else mesh_size * 0.5
            ) if route != "occ_native" else None,
            "effective_volume_mesh_size": (
                min(mesh_size, MANUAL_STL_VOLUME_MAX_EDGE_LENGTH)
                if route == "manual_stl" else mesh_size
            ) if route != "occ_native" else None,
            "region_surface_topology": (
                "native" if route == "occ_native" else
                "preserve" if route == "manual_stl" else
                "reparametrize"
            ),
            "wall_remeshing_strategy": (
                "force_parametrizable_patches" if route == "manual_stl" else None
            ),
            "wall_remeshing": wall_remeshing_report,
            "wall_remeshing_artifacts": wall_remeshing_artifacts,
        },
        "gmsh_diagnostics": gmsh_report,
        "validated": True,
    }
    route_report_path.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"PASS: circular T-junction {route} mesh validated: {mesh}", flush=True)
    return mesh


def build_parser(route: str):
    import argparse
    parser = argparse.ArgumentParser(description=f"Run the circular T-junction {route} route.")
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=3.0)
    parser.add_argument(
        "--operating-mode", choices=tuple(OPERATING_MODES),
        default="main_left_branch_inlets",
    )
    return parser


def main(route: str) -> int:
    parser = build_parser(route)
    args = parser.parse_args()
    try:
        run_route(route, args.case_directory, args.gmsh, args.mesh_size, args.operating_mode)
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(2, f"{route} circular T-junction failed: {error}\n")
    return 0
