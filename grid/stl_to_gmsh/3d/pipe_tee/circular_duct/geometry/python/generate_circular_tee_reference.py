#!/usr/bin/env python3
"""Generate an analytic-intersection, conforming circular T-junction STL."""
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
DEFAULT_SURFACE_MAX_EDGE_LENGTH = 0.06


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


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
        raise ValueError(f"Analytic circular T-junction surface is not closed: edge-use counts {counts}")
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
                        raise ValueError("Analytic circular T-junction orientation constraints are inconsistent")
                else:
                    flips[neighbor] = required
                    pending.append(neighbor)
    if components != 1:
        raise ValueError(f"Analytic circular T-junction surface has {components} components")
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
            f"Analytic circular T-junction is not a positive genus-zero shell "
            f"(Euler={euler}, volume={signed_volume:.9g})"
        )
    return oriented, {
        "vertices": len(vertices), "edges": len(edge_uses),
        "triangles": len(oriented), "euler_characteristic": euler,
        "signed_volume": signed_volume,
    }


def _parametric_surface(max_edge_length: float, terminal_extension: float = 0.0):
    """Build the exposed cylinder union with shared analytic intersection nodes.

    The cylinder intersection is x=+/-z, y=+/-sqrt(R^2-z^2).  The main
    cylinder and branch cylinder use the same z/angle samples on this curve,
    so the two surface patches are conforming rather than intersecting meshes.
    """
    if not math.isfinite(max_edge_length) or max_edge_length <= 0.0:
        raise ValueError("Surface maximum edge length must be positive and finite.")
    if not math.isfinite(terminal_extension) or terminal_extension < 0.0:
        raise ValueError("Terminal extension must be finite and non-negative.")

    radius = MAIN_RADIUS
    main_half = MAIN_HALF_LENGTH + terminal_extension
    branch_top = BRANCH_LENGTH + terminal_extension
    step = max_edge_length / 2.2
    n_half_x = max(1, math.ceil(main_half / step))
    n_curve_half = max(4, math.ceil((math.pi * radius / 2.0) / step))
    n_curve_half += n_curve_half % 2
    n_curve = 2 * n_curve_half
    # At z=radius the two exposed branch-cylinder arcs span the complete
    # circumference. Their shared angular increment is pi/(2*n_curve_half),
    # so the upper cylindrical wall must reuse exactly those seam vertices.
    n_branch_circumference = 4 * n_curve_half
    n_branch_top = max(1, math.ceil((branch_top - radius) / step))
    n_cap_radial = max(1, math.ceil(radius / step))
    vertices = []
    faces = []
    vertex_ids = {}

    def vertex(point):
        key = tuple(round(float(value), 12) for value in point)
        index = vertex_ids.get(key)
        if index is None:
            index = len(vertices)
            vertex_ids[key] = index
            vertices.append(np.asarray(key, dtype=float))
        return index

    def add_grid(rows):
        ids = [[vertex(point) for point in row] for row in rows]
        for row in range(len(ids) - 1):
            for col in range(len(ids[row]) - 1):
                quad = (
                    ids[row][col], ids[row][col + 1],
                    ids[row + 1][col + 1], ids[row + 1][col],
                )
                unique = tuple(dict.fromkeys(quad))
                if len(unique) == 3:
                    faces.append(unique)
                elif len(unique) == 4:
                    a, b, c, d = quad
                    faces.extend(((a, b, c), (a, c, d)))

    def connect_ordered_rings(inner, inner_parameters, outer, outer_parameters):
        """Join two ordered open parameter rows without normalized-index slivers."""
        inner_parameters = list(inner_parameters) + [float(inner_parameters[0]) + 2.0 * math.pi]
        outer_parameters = list(outer_parameters) + [float(outer_parameters[0]) + 2.0 * math.pi]
        inner = list(inner) + [inner[0]]
        outer = list(outer) + [outer[0]]
        i = j = 0
        while i < len(inner) - 1 or j < len(outer) - 1:
            next_inner = inner_parameters[i + 1] if i < len(inner) - 1 else math.inf
            next_outer = outer_parameters[j + 1] if j < len(outer) - 1 else math.inf
            if abs(next_inner - next_outer) <= 1.0e-12:
                faces.extend((
                    (inner[i], inner[i + 1], outer[j + 1]),
                    (inner[i], outer[j + 1], outer[j]),
                ))
                i += 1
                j += 1
            elif next_inner < next_outer:
                faces.append((inner[i], inner[i + 1], outer[j]))
                i += 1
            else:
                faces.append((inner[i], outer[j + 1], outer[j]))
                j += 1

    def add_disk(axis: str, fixed: float, boundary_points):
        boundary = [vertex(point) for point in boundary_points]
        if axis == "x":
            boundary_angles = np.unwrap([
                math.atan2(float(point[2]), float(point[1]))
                for point in boundary_points
            ])
        else:
            boundary_angles = np.unwrap([
                math.atan2(float(point[1]), float(point[0]))
                for point in boundary_points
            ])
        if any(
            boundary_angles[index + 1] <= boundary_angles[index]
            for index in range(len(boundary_angles) - 1)
        ):
            raise ValueError("Circular end-cap boundary samples are not consistently ordered")

        center_point = (
            (fixed, 0.0, 0.0) if axis == "x" else (0.0, 0.0, fixed)
        )
        center = vertex(center_point)
        # Use concentric rings whose circumferential spacing is comparable to
        # the boundary spacing. A fixed dense ring count at every radius makes
        # tiny triangles near the cap center; these rings shrink in population
        # with radius and are joined in physical angular coordinates.
        ring_fractions = (0.08, 0.16, 0.32, 0.50, 0.70, 0.85, 0.93)
        inner_rings = []
        for fraction in ring_fractions:
            count = max(6, int(round(len(boundary) * fraction)))
            ring_angles = np.linspace(
                float(boundary_angles[0]),
                float(boundary_angles[0]) + 2.0 * math.pi,
                count,
                endpoint=False,
            )
            ring = []
            for angle in ring_angles:
                if axis == "x":
                    ring.append(vertex((
                        fixed, radius * fraction * math.cos(float(angle)),
                        radius * fraction * math.sin(float(angle)),
                    )))
                else:
                    ring.append(vertex((
                        radius * fraction * math.cos(float(angle)),
                        radius * fraction * math.sin(float(angle)), fixed,
                    )))
            inner_rings.append((ring, ring_angles))

        first_ring, first_angles = inner_rings[0]
        for j in range(len(first_ring)):
            faces.append((center, first_ring[j], first_ring[(j + 1) % len(first_ring)]))
        for (inner, inner_angles), (outer, outer_angles) in zip(
            inner_rings, inner_rings[1:]
        ):
            connect_ordered_rings(inner, inner_angles, outer, outer_angles)
        connect_ordered_rings(
            inner_rings[-1][0], inner_rings[-1][1],
            boundary, boundary_angles,
        )

    # Main cylinder: lower half is continuous; the upper half is split into
    # left and right exposed strips by the branch-cylinder intersection.
    theta_all = np.linspace(-math.pi / 2.0, math.pi / 2.0, n_curve + 1)
    theta_lower = theta_all[:n_curve_half + 1]
    theta_upper = theta_all[n_curve_half:]
    x_full = np.linspace(-main_half, main_half, 2 * n_half_x + 1)
    x_left_fraction = np.linspace(0.0, 1.0, n_half_x + 1)
    for sign in (1.0, -1.0):
        lower_rows = []
        for theta in theta_lower:
            z = radius * math.sin(float(theta))
            y = sign * radius * math.cos(float(theta))
            lower_rows.append([(x, y, z) for x in x_full])
        add_grid(lower_rows)

        left_rows, right_rows = [], []
        for theta in theta_upper:
            z = radius * math.sin(float(theta))
            y = sign * radius * math.cos(float(theta))
            left_rows.append([
                (-main_half + fraction * (main_half - z), y, z)
                for fraction in x_left_fraction
            ])
            right_rows.append([
                (z + fraction * (main_half - z), y, z)
                for fraction in x_left_fraction
            ])
        add_grid(left_rows)
        add_grid(right_rows)

    # Branch cylinder: the exposed arc collapses to a point at the
    # intersection-curve endpoint. A fixed number of beta samples there
    # creates many near-zero edges. Grow the row resolution with its physical
    # arc length, then zipper-triangulate adjacent rows. This removes the
    # artificial tiny elements while keeping the analytic intersection nodes
    # shared with the main-cylinder patches.
    alpha_values = np.linspace(0.0, math.pi / 2.0, n_curve_half + 1)

    def add_transition_rows(rows, row_parameters):
        row_ids = [[vertex(point) for point in row] for row in rows]
        if len(row_ids[0]) == 1:
            for j in range(len(row_ids[1]) - 1):
                faces.append((row_ids[0][0], row_ids[1][j], row_ids[1][j + 1]))
        for lower, upper, lower_q, upper_q in zip(
            row_ids[1:], row_ids[2:], row_parameters[1:], row_parameters[2:]
        ):
            i = j = 0
            while i < len(lower) - 1 or j < len(upper) - 1:
                next_lower = lower_q[i + 1] if i < len(lower) - 1 else math.inf
                next_upper = upper_q[j + 1] if j < len(upper) - 1 else math.inf
                if abs(next_lower - next_upper) <= 1.0e-12:
                    faces.extend((
                        (lower[i], lower[i + 1], upper[j + 1]),
                        (lower[i], upper[j + 1], upper[j]),
                    ))
                    i += 1
                    j += 1
                elif next_lower < next_upper:
                    faces.append((lower[i], lower[i + 1], upper[j]))
                    i += 1
                else:
                    faces.append((lower[i], upper[j + 1], upper[j]))
                    j += 1

    for center_angle in (math.pi / 2.0, 3.0 * math.pi / 2.0):
        arc_rows = []
        row_parameters = []
        for row_index, alpha in enumerate(alpha_values):
            alpha = float(alpha)
            if row_index == 0:
                q_values = np.asarray([0.0])
            elif row_index % 2 == 0:
                q_values = np.arange(-row_index, row_index + 1, dtype=float) * (
                    alpha_values[1] - alpha_values[0]
                )
            else:
                delta_alpha = alpha_values[1] - alpha_values[0]
                interior = (
                    np.arange(2 * row_index, dtype=float) - row_index + 0.5
                ) * delta_alpha
                q_values = np.concatenate((
                    np.asarray([-alpha]), interior, np.asarray([alpha])
                ))
            beta = q_values / alpha if alpha > 1.0e-14 else np.asarray([0.0])
            z = radius * math.sin(alpha)
            arc_rows.append([
                (
                    radius * math.cos(center_angle + float(q)),
                    radius * math.sin(center_angle + float(q)),
                    z,
                )
                for q in q_values
            ])
            row_parameters.append(q_values)
        add_transition_rows(arc_rows, row_parameters)

    full_angles = np.linspace(
        0.0, 2.0 * math.pi, n_branch_circumference, endpoint=False
    )
    branch_z = np.linspace(radius, branch_top, n_branch_top + 1)
    branch_rows = [
        [
            (radius * math.cos(float(angle)),
             radius * math.sin(float(angle)), float(z))
            for angle in full_angles
        ]
        for z in branch_z
    ]
    # Close the periodic seam explicitly.
    periodic_rows = [row + [row[0]] for row in branch_rows]
    add_grid(periodic_rows)

    # Exact circular end caps.  Their boundary vertices are reused from the
    # corresponding cylindrical wall discretization.
    cap_angles = theta_all
    for x in (-main_half, main_half):
        boundary = [
            (x, radius * math.cos(float(theta)), radius * math.sin(float(theta)))
            for theta in cap_angles
        ]
        boundary.extend(
            (x, -radius * math.cos(float(theta)), radius * math.sin(float(theta)))
            for theta in cap_angles[-2:0:-1]
        )
        add_disk("x", x, boundary)

    branch_boundary = [
        (radius * math.cos(float(angle)),
         radius * math.sin(float(angle)), branch_top)
        for angle in full_angles
    ]
    add_disk("z", branch_top, branch_boundary)

    # Remove any accidental duplicate/zero-area triangles before topology
    # validation; no geometric welding tolerance is applied beyond 1e-12 m.
    clean_faces = []
    for face in faces:
        if len(set(face)) != 3:
            continue
        a, b, c = (vertices[index] for index in face)
        if np.linalg.norm(np.cross(b - a, c - a)) > 1.0e-14:
            clean_faces.append(face)
    oriented, topology = _orient_closed_surface(vertices, clean_faces)
    edge_lengths = []
    areas = []
    for a_id, b_id, c_id in oriented:
        a, b, c = (vertices[index] for index in (a_id, b_id, c_id))
        edge_lengths.extend((
            float(np.linalg.norm(b - a)),
            float(np.linalg.norm(c - b)),
            float(np.linalg.norm(a - c)),
        ))
        areas.append(float(np.linalg.norm(np.cross(b - a, c - a)) * 0.5))
    edge_records = []
    for face in oriented:
        for start, end in ((face[0], face[1]), (face[1], face[2]), (face[2], face[0])):
            length = float(np.linalg.norm(vertices[end] - vertices[start]))
            edge_records.append((length, start, end))
    edge_records.sort(key=lambda item: item[0])
    sorted_edge_lengths = [item[0] for item in edge_records]
    shortest_edges = [
        {
            "length": length,
            "start": vertices[start].tolist(),
            "end": vertices[end].tolist(),
        }
        for length, start, end in edge_records[:20]
    ]
    report = {
        "surface_method": "analytic_cylinder_intersection_parametric_triangulation",
        "intersection": {
            "equations": ["x = +z", "x = -z", "y = +/-sqrt(R^2-z^2)"],
            "radius": radius,
            "shared_curve_segments_per_half": n_curve_half,
        },
        "discretization": {
            "requested_max_edge_length": max_edge_length,
            "actual_max_edge_length": max(edge_lengths),
            "minimum_edge_length": sorted_edge_lengths[0],
            "shortest_edges": shortest_edges,
            "edge_count_below_10_percent_target": sum(
                length < max_edge_length * 0.10 for length in sorted_edge_lengths
            ),
            "median_edge_length": float(np.median(sorted_edge_lengths)),
            "p95_edge_length": float(np.percentile(sorted_edge_lengths, 95)),
            "minimum_triangle_area": min(areas),
            "maximum_edge_endpoints": [list(vertices[index]) for index in max(
                ((a_id, b_id) for face in oriented for a_id, b_id in ((face[0], face[1]), (face[1], face[2]), (face[2], face[0]))),
                key=lambda edge: float(np.linalg.norm(vertices[edge[1]] - vertices[edge[0]])),
            )],
            "main_axial_segments_per_half": n_half_x,
            "junction_curve_segments_per_half": n_curve_half,
            "branch_half_circumference_segments": n_branch_circumference // 2,
            "branch_axial_segments_above_intersection": n_branch_top,
            "cap_radial_segments": 7,
        },
        "surface_topology": topology,
    }
    if report["discretization"]["actual_max_edge_length"] > max_edge_length * 1.05:
        raise ValueError(
            "Parametric STL discretization exceeded its maximum edge-length target: "
            f"{report['discretization']['actual_max_edge_length']:.6g} > {max_edge_length:.6g}"
        )
    return vertices, oriented, report


def _write_stl(path: Path, vertices, faces, label: str):
    with path.open("wb") as stream:
        header = f"OneFLOW circular T-junction analytic Manual STL {label}".encode("ascii")[:80]
        stream.write(header + bytes(80 - len(header)))
        stream.write(struct.pack("<I", len(faces)))
        for face in faces:
            a, b, c = (vertices[index] for index in face)
            normal = np.cross(b - a, c - a)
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
        raise ValueError("Surface maximum edge length must be positive and finite.")
    if not math.isfinite(terminal_extension) or terminal_extension < 0.0:
        raise ValueError("Terminal extension must be finite and non-negative.")
    case_directory = case_directory.expanduser().resolve()
    repository_root = Path(__file__).resolve().parents[6]
    if case_directory == repository_root or repository_root in case_directory.parents:
        raise ValueError("Generated T-junction assets must stay outside the OneFLOW source tree.")
    input_dir = case_directory / "input"
    input_dir.mkdir(parents=True, exist_ok=True)

    vertices, faces, mesh_report = _parametric_surface(mesh_size, terminal_extension)
    main_half = MAIN_HALF_LENGTH + terminal_extension
    branch_top = BRANCH_LENGTH + terminal_extension
    tolerance = 1.0e-9
    port_faces = {"main_left": [], "main_right": [], "branch": []}
    wall_faces = []
    for face in faces:
        points = [vertices[index] for index in face]
        if all(abs(float(point[0]) + main_half) <= tolerance for point in points):
            port_faces["main_left"].append(face)
        elif all(abs(float(point[0]) - main_half) <= tolerance for point in points):
            port_faces["main_right"].append(face)
        elif all(abs(float(point[2]) - branch_top) <= tolerance for point in points):
            port_faces["branch"].append(face)
        else:
            wall_faces.append(face)
    if not wall_faces or any(not port_faces[name] for name in port_faces):
        raise ValueError(
            "Analytic circular T-junction surface did not produce all wall and port caps: "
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
            "branch_pipe_diameter": 1.0,
            "branch_start_plane_z": 0.0,
            "branch_extension_above_main": 2.0 + terminal_extension,
            "branch_end_plane_z": 2.5 + terminal_extension,
            "main_axis": "+X", "branch_axis": "+Z",
            "junction": "Union of perpendicular circular fluid bores with analytically shared cylinder-intersection nodes",
        },
        "generator": {
            "kind": "analytic_cylinder_intersection_parametric_triangulation",
            "surface_approximation": "Piecewise planar triangles sampled directly on exact cylindrical surfaces; intersection curve nodes are shared exactly",
            **mesh_report,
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
    return {
        "stl": stl, "geometry_manifest": sidecar,
        "region_manifest": region_manifest, "surface": geometry["surface"],
        "topology": mesh_report["surface_topology"],
        "discretization": mesh_report["discretization"],
    }
