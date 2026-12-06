#!/usr/bin/env python3
"""Generate the independent coarse circular-comparison T-junction STL without OCC."""
from __future__ import annotations

from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
import struct

import numpy as np

from grid.stl_to_gmsh.pipe_tee_square_occ import OPERATING_MODES

MAIN_RADIUS = 0.5
BRANCH_RADIUS = 0.5
MAIN_HALF_LENGTH = 2.0
BRANCH_LENGTH = 2.5

_CUBE_CORNERS = (
    (0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
    (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1),
)
_TETRAHEDRA = (
    (0, 5, 1, 6), (0, 1, 2, 6), (0, 2, 3, 6),
    (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6),
)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _capped_cylinder_sdf(radial, axial, radius: float, half_length: float):
    radial_distance = radial - radius
    axial_distance = np.abs(axial) - half_length
    outside = np.sqrt(
        np.maximum(radial_distance, 0.0) ** 2
        + np.maximum(axial_distance, 0.0) ** 2
    )
    inside = np.minimum(np.maximum(radial_distance, axial_distance), 0.0)
    return outside + inside


def _union_sdf(x, y, z, main_half_length=MAIN_HALF_LENGTH, branch_length=BRANCH_LENGTH):
    main = _capped_cylinder_sdf(
        np.sqrt(y * y + z * z), x, MAIN_RADIUS, main_half_length
    )
    branch_half_length = 0.5 * branch_length
    branch = _capped_cylinder_sdf(
        np.sqrt(x * x + y * y), z - branch_half_length,
        BRANCH_RADIUS, branch_half_length,
    )
    return np.minimum(main, branch)


def _orient_closed_surface(vertices, faces):
    edge_uses = defaultdict(list)
    for face_index, (a, b, c) in enumerate(faces):
        for start, end in ((a, b), (b, c), (c, a)):
            edge = (start, end) if start < end else (end, start)
            edge_uses[edge].append((face_index, 1 if start < end else -1))
    invalid = [uses for uses in edge_uses.values() if len(uses) != 2]
    if invalid:
        counts = {}
        for uses in invalid:
            counts[len(uses)] = counts.get(len(uses), 0) + 1
        raise ValueError(f"Marching-tetrahedra surface is not closed: edge-use counts {counts}")
    adjacency = [[] for _ in faces]
    for uses in edge_uses.values():
        (first, first_direction), (second, second_direction) = uses
        flip_neighbor = first_direction == second_direction
        adjacency[first].append((second, flip_neighbor))
        adjacency[second].append((first, flip_neighbor))
    flips = {}
    components = 0
    for root in range(len(faces)):
        if root in flips:
            continue
        components += 1
        flips[root] = False
        pending = [root]
        while pending:
            current = pending.pop()
            for neighbor, flip_neighbor in adjacency[current]:
                required = flips[current] ^ flip_neighbor
                if neighbor in flips:
                    if flips[neighbor] != required:
                        raise ValueError("Marching-tetrahedra orientation constraints are inconsistent")
                else:
                    flips[neighbor] = required
                    pending.append(neighbor)
    if components != 1:
        raise ValueError(f"Manual circular comparison T-junction surface has {components} components")
    oriented = [
        (a, c, b) if flips[index] else (a, b, c)
        for index, (a, b, c) in enumerate(faces)
    ]
    signed_volume = 0.0
    for a_id, b_id, c_id in oriented:
        a, b, c = vertices[a_id], vertices[b_id], vertices[c_id]
        signed_volume += (
            a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
        ) / 6.0
    if signed_volume < 0.0:
        oriented = [(a, c, b) for a, b, c in oriented]
        signed_volume = -signed_volume
    euler = len(vertices) - len(edge_uses) + len(oriented)
    if euler != 2 or signed_volume <= 0.0:
        raise ValueError(
            f"Manual circular T-junction surface is not a positive genus-zero shell "
            f"(Euler={euler}, volume={signed_volume:.9g})"
        )
    return oriented, {
        "vertices": len(vertices), "edges": len(edge_uses),
        "triangles": len(oriented), "euler_characteristic": euler,
        "signed_volume": signed_volume,
    }


def _marching_tetrahedra(mesh_size: float, terminal_extension: float = 0.0):
    step = min(max(mesh_size, 0.04), 0.08)
    source_main_half_length = MAIN_HALF_LENGTH + terminal_extension
    source_branch_length = BRANCH_LENGTH + terminal_extension
    # Keep at least one full grid layer outside each closed cap and radial extent.
    # Asymmetric fractional offsets avoid placing exact zero-level nodes on the caps.
    x_values = np.arange(
        -source_main_half_length - step * 1.1,
        source_main_half_length + step * 1.1 + step * 0.5, step,
    )
    y_values = np.arange(
        -MAIN_RADIUS - step * 1.1,
        MAIN_RADIUS + step * 1.1 + step * 0.5, step,
    )
    z_values = np.arange(
        -MAIN_RADIUS - step * 1.1,
        source_branch_length + step * 1.1 + step * 0.5, step,
    )
    x_grid, y_grid, z_grid = np.meshgrid(
        x_values, y_values, z_values, indexing="ij"
    )
    scalar = _union_sdf(x_grid, y_grid, z_grid, source_main_half_length, source_branch_length)
    nx, ny, nz = scalar.shape
    vertices = []
    faces = []
    edge_vertices = {}
    grid_vertices = {}

    def global_id(i, j, k):
        return (i * ny + j) * nz + k

    def intersect(first_id, second_id, first_point, second_point, first_value, second_value):
        epsilon = 1.0e-12
        if abs(first_value) <= epsilon:
            if first_id not in grid_vertices:
                grid_vertices[first_id] = len(vertices)
                vertices.append(first_point)
            return grid_vertices[first_id]
        if abs(second_value) <= epsilon:
            if second_id not in grid_vertices:
                grid_vertices[second_id] = len(vertices)
                vertices.append(second_point)
            return grid_vertices[second_id]
        key = (first_id, second_id) if first_id < second_id else (second_id, first_id)
        if key not in edge_vertices:
            fraction = first_value / (first_value - second_value)
            point = first_point + fraction * (second_point - first_point)
            edge_vertices[key] = len(vertices)
            vertices.append(point)
        return edge_vertices[key]

    for i in range(nx - 1):
        for j in range(ny - 1):
            for k in range(nz - 1):
                ids = [
                    global_id(i + dx, j + dy, k + dz)
                    for dx, dy, dz in _CUBE_CORNERS
                ]
                points = [
                    np.array((x_values[i + dx], y_values[j + dy], z_values[k + dz]))
                    for dx, dy, dz in _CUBE_CORNERS
                ]
                values = [
                    float(scalar[i + dx, j + dy, k + dz])
                    for dx, dy, dz in _CUBE_CORNERS
                ]
                for tetrahedron in _TETRAHEDRA:
                    inside = [corner for corner in tetrahedron if values[corner] < 0.0]
                    outside = [corner for corner in tetrahedron if values[corner] >= 0.0]
                    if not inside or not outside:
                        continue
                    intersections = []
                    for inside_corner in inside:
                        for outside_corner in outside:
                            vertex_id = intersect(
                                ids[inside_corner], ids[outside_corner],
                                points[inside_corner], points[outside_corner],
                                values[inside_corner], values[outside_corner],
                            )
                            if vertex_id not in intersections:
                                intersections.append(vertex_id)
                    if len(intersections) == 3:
                        faces.append(tuple(intersections))
                    elif len(intersections) == 4:
                        polygon = np.asarray([vertices[index] for index in intersections])
                        center = polygon.mean(axis=0)
                        normal = (
                            np.mean([points[index] for index in outside], axis=0)
                            - np.mean([points[index] for index in inside], axis=0)
                        )
                        normal_length = np.linalg.norm(normal)
                        if normal_length <= 1.0e-14:
                            continue
                        normal /= normal_length
                        u = polygon[0] - center
                        u_length = np.linalg.norm(u)
                        if u_length <= 1.0e-14:
                            continue
                        u /= u_length
                        v = np.cross(normal, u)
                        angles = [
                            math.atan2(
                                float(np.dot(point - center, v)),
                                float(np.dot(point - center, u)),
                            )
                            for point in polygon
                        ]
                        ordered = [intersections[index] for index in np.argsort(angles)]
                        faces.append((ordered[0], ordered[1], ordered[2]))
                        faces.append((ordered[0], ordered[2], ordered[3]))
    faces = [face for face in faces if len(set(face)) == 3]
    if len(faces) < 20:
        raise ValueError(f"Manual circular T-junction surface is too coarse ({len(faces)} triangles)")
    oriented, topology = _orient_closed_surface(vertices, faces)
    return vertices, oriented, step, {
        "grid_dimensions": [nx, ny, nz],
        "grid_node_count": int(nx * ny * nz),
        "surface_topology": topology,
    }


def _write_stl(path: Path, vertices, faces, label: str):
    with path.open("wb") as stream:
        header = f"OneFLOW circular comparison T-junction manual STL {label}".encode("ascii")[:80]
        stream.write(header.ljust(80, b"\0"))
        stream.write(struct.pack("<I", len(faces)))
        for face in faces:
            a, b, c = (vertices[index] for index in face)
            ab = b - a
            ac = c - a
            normal = np.cross(ab, ac)
            length = float(np.linalg.norm(normal))
            if length:
                normal /= length
            stream.write(struct.pack(
                "<12fH", float(normal[0]), float(normal[1]), float(normal[2]),
                float(a[0]), float(a[1]), float(a[2]),
                float(b[0]), float(b[1]), float(b[2]),
                float(c[0]), float(c[1]), float(c[2]), 0,
            ))


def generate_surface(
    case_directory: Path, mesh_size: float, operating_mode: str,
    *, terminal_extension: float = 0.0,
):
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    if not math.isfinite(mesh_size) or mesh_size <= 0.0:
        raise ValueError("Mesh size must be positive and finite.")
    if not math.isfinite(terminal_extension) or terminal_extension < 0.0:
        raise ValueError("Terminal extension must be finite and non-negative.")
    case_directory = case_directory.expanduser().resolve()
    repository_root = Path(__file__).resolve().parents[6]
    if case_directory == repository_root or repository_root in case_directory.parents:
        raise ValueError("Generated T-junction assets must stay outside the OneFLOW source tree.")
    input_dir = case_directory / "input"
    input_dir.mkdir(parents=True, exist_ok=True)
    vertices, faces, step, mesh_report = _marching_tetrahedra(mesh_size, terminal_extension)
    source_main_half_length = MAIN_HALF_LENGTH + terminal_extension
    source_branch_length = BRANCH_LENGTH + terminal_extension
    tolerance = max(step * 1.0e-5, 1.0e-9)
    port_faces = {"main_left": [], "main_right": [], "branch": []}
    wall_faces = []
    for face in faces:
        points = [vertices[index] for index in face]
        if all(abs(float(point[0]) + source_main_half_length) <= tolerance for point in points):
            port_faces["main_left"].append(face)
        elif all(abs(float(point[0]) - source_main_half_length) <= tolerance for point in points):
            port_faces["main_right"].append(face)
        elif all(abs(float(point[2]) - source_branch_length) <= tolerance for point in points):
            port_faces["branch"].append(face)
        else:
            wall_faces.append(face)
    if not wall_faces or any(not port_faces[name] for name in port_faces):
        raise ValueError(
            "Manual circular T-junction surface did not produce all wall and port caps: "
            f"wall={len(wall_faces)}, ports={ {k: len(v) for k, v in port_faces.items()} }"
        )
    mapping = OPERATING_MODES[operating_mode]
    regions = {"wall": list(wall_faces), "inflow": [], "outflow": []}
    subregions = {}
    for port, (region, subregion) in mapping.items():
        regions[region].extend(port_faces[port])
        subregions[subregion] = (region, port_faces[port])
    all_faces = regions["wall"] + regions["inflow"] + regions["outflow"]
    stl = input_dir / "circular_tee_manual.stl"
    _write_stl(stl, vertices, all_faces, "closed fluid-domain surface")
    region_records = {}
    for name, group_faces in regions.items():
        patch = input_dir / f"{stl.stem}.{name}.stl"
        _write_stl(patch, vertices, group_faces, name)
        region_records[name] = {
            "file": patch.name, "sha256": _sha(patch),
            "triangle_count": len(group_faces),
        }
    subregion_records = {}
    for name, (parent, group_faces) in subregions.items():
        patch = input_dir / f"{stl.stem}.{name}.stl"
        _write_stl(patch, vertices, group_faces, name)
        subregion_records[name] = {
            "file": patch.name, "sha256": _sha(patch),
            "triangle_count": len(group_faces), "parent_region": parent,
        }
    region_manifest = input_dir / "region_manifest.json"
    region_manifest.write_text(json.dumps({
        "schema": "oneflow.stl-surface-regions", "version": 1,
        "closed_surface_sha256": _sha(stl),
        "regions": region_records, "subregions": subregion_records,
    }, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    geometry = {
        "schema": "oneflow.generated-geometry", "version": 1,
        "geometry": "circular_duct_comparison_pipe_tee",
        "geometry_source": "manual_stl", "geometry_variant": "circular_duct",
        "operating_mode": operating_mode, "units": "m",
        "parameters": {
            "main_pipe_diameter": 1.0,
            "main_length": 4.0 + 2.0 * terminal_extension,
            "source_terminal_extension": terminal_extension,
            "branch_pipe_diameter": 1.0, "branch_start_plane_z": 0.0, "branch_extension_above_main": 2.0 + terminal_extension, "branch_end_plane_z": 2.5 + terminal_extension,
            "main_axis": "+X", "branch_axis": "+Z",
            "junction": "Union of perpendicular circular fluid bores; source branch extends from z=0.0 to z=2.5 plus terminal extension",
        },
        "generator": {
            "kind": "python_signed_distance_marching_tetrahedra",
            "surface_approximation": "Faceted approximation sampled on a Cartesian grid; not exact CAD.",
            "surface_step": step, **mesh_report,
        },
        "region_manifest": region_manifest.name,
        "stl_file": stl.name, "stl_sha256": _sha(stl),
        "surface": {
            "triangle_count": len(all_faces),
            "region_triangle_counts": {name: len(group_faces) for name, group_faces in regions.items()},
            "port_subregion_triangle_counts": {name: len(group_faces) for name, (_parent, group_faces) in subregions.items()},
        },
    }
    sidecar = stl.with_suffix(".geometry.json")
    sidecar.write_text(json.dumps(geometry, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return {"stl": stl, "geometry_manifest": sidecar,
            "region_manifest": region_manifest, "surface": geometry["surface"],
            "topology": mesh_report["surface_topology"]}
