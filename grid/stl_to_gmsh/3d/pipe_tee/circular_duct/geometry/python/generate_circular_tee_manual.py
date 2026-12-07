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

MAIN_RADIUS = 10.0
BRANCH_RADIUS = 8.0
MAIN_HALF_LENGTH = 30.0
BRANCH_LENGTH = 40.0
DEFAULT_SURFACE_MAX_EDGE_LENGTH = 1.5


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()



def _orient_open_surface(vertices, faces):
    """Orient one connected manifold surface while allowing boundary edges.

    This is used only for the coarse source shell before Gmsh wall
    reparametrization. Boundary closure is deliberately deferred until the
    remeshed wall has been stitched to its original port caps.
    """
    edge_uses = defaultdict(list)
    for face_index, (a, b, c) in enumerate(faces):
        for start, end in ((a, b), (b, c), (c, a)):
            edge = (start, end) if start < end else (end, start)
            edge_uses[edge].append((face_index, 1 if start < end else -1))
    nonmanifold = [edge for edge, uses in edge_uses.items() if len(uses) > 2]
    if nonmanifold:
        raise ValueError(
            "Coarse circular T-junction source has non-manifold edges: "
            f"{len(nonmanifold)}"
        )
    adjacency = [[] for _ in faces]
    for uses in edge_uses.values():
        if len(uses) != 2:
            continue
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
                        raise ValueError(
                            "Coarse circular T-junction source has inconsistent "
                            "surface orientation constraints"
                        )
                else:
                    flips[neighbor] = required
                    pending.append(neighbor)
    if components != 1:
        raise ValueError(
            "Coarse circular T-junction source must be one connected surface; "
            f"found {components}"
        )
    oriented = [
        (a, c, b) if flips[index] else (a, b, c)
        for index, (a, b, c) in enumerate(faces)
    ]
    boundary_edges = sum(len(uses) == 1 for uses in edge_uses.values())
    return oriented, {
        "vertices": len(vertices),
        "edges": len(edge_uses),
        "triangles": len(oriented),
        "euler_characteristic": len(vertices) - len(edge_uses) + len(oriented),
        "signed_volume": None,
        "boundary_edge_count": boundary_edges,
        "nonmanifold_edge_count": 0,
        "connected_component_count": components,
        "closed_shell_validation": "deferred_until_wall_remesh_and_cap_assembly",
    }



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
        examples = []
        for edge, uses in edge_uses.items():
            if len(uses) != 2:
                examples.append({
                    "vertices": [int(edge[0]), int(edge[1])],
                    "coordinates": [
                        np.asarray(vertices[edge[0]], dtype=float).tolist(),
                        np.asarray(vertices[edge[1]], dtype=float).tolist(),
                    ],
                    "triangle_uses": len(uses),
                })
                if len(examples) >= 8:
                    break
        raise ValueError(
            "Analytic circular T-junction surface is not closed: "
            f"edge-use counts {counts}; boundary edge examples {examples}"
        )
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


def _parametric_surface(
    max_edge_length: float, terminal_extension: float = 0.0,
    *, validate_closed_shell: bool = True,
):
    """Triangulate the exposed walls of two unequal, perpendicular cylinders.

    The main cylinder is aligned with X and the branch with +Z. Their radii
    differ, so the shared intersection loop is parameterized by y:
        x = +/-sqrt(R_branch**2 - y**2)
        z = sqrt(R_main**2 - y**2)
    The main and branch wall patches reuse the exact same loop vertices.
    """
    if not math.isfinite(max_edge_length) or max_edge_length <= 0.0:
        raise ValueError("Surface maximum edge length must be positive and finite.")
    if not math.isfinite(terminal_extension) or terminal_extension < 0.0:
        raise ValueError("Terminal extension must be finite and non-negative.")
    if MAIN_RADIUS <= 0.0 or BRANCH_RADIUS <= 0.0:
        raise ValueError("Cylinder radii must be positive.")
    if BRANCH_RADIUS > MAIN_RADIUS:
        raise ValueError(
            "This T-junction construction requires branch radius <= main radius."
        )

    main_radius = MAIN_RADIUS
    branch_radius = BRANCH_RADIUS
    main_half = MAIN_HALF_LENGTH + terminal_extension
    branch_top = BRANCH_LENGTH + terminal_extension
    step = max_edge_length / 2.2
    n_main_axial_half = max(1, math.ceil(main_half / step))
    n_main_half_circle = max(12, math.ceil(math.pi * main_radius / step))
    n_main_half_circle += n_main_half_circle % 2
    n_branch_circumference = max(
        16, math.ceil(2.0 * math.pi * branch_radius / step)
    )
    n_branch_circumference += n_branch_circumference % 2
    n_branch_axial = max(
        1, math.ceil((branch_top - math.sqrt(
            main_radius * main_radius - branch_radius * branch_radius
        )) / step)
    )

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
        inner_parameters = list(inner_parameters) + [
            float(inner_parameters[0]) + 2.0 * math.pi
        ]
        outer_parameters = list(outer_parameters) + [
            float(outer_parameters[0]) + 2.0 * math.pi
        ]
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

    def add_disk(axis: str, fixed: float, boundary_points, disk_radius: float):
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
        # Keep every radial transition comfortably below the requested
        # surface size. Sparse fixed fractions create oversized cap triangles
        # even when the cylindrical wall itself is correctly discretized.
        ring_start_fraction = 0.08
        ring_end_fraction = 0.96
        maximum_radial_step = max_edge_length * 0.25
        radial_intervals = max(
            1,
            math.ceil(
                (ring_end_fraction - ring_start_fraction)
                * disk_radius / maximum_radial_step
            ),
        )
        ring_fractions = np.linspace(
            ring_start_fraction, ring_end_fraction,
            radial_intervals + 1,
        )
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
                        fixed, disk_radius * fraction * math.cos(float(angle)),
                        disk_radius * fraction * math.sin(float(angle)),
                    )))
                else:
                    ring.append(vertex((
                        disk_radius * fraction * math.cos(float(angle)),
                        disk_radius * fraction * math.sin(float(angle)), fixed,
                    )))
            inner_rings.append((ring, ring_angles))

        first_ring, first_angles = inner_rings[0]
        for index in range(len(first_ring)):
            faces.append((
                center, first_ring[index], first_ring[(index + 1) % len(first_ring)]
            ))
        for (inner, inner_angles), (outer, outer_angles) in zip(
            inner_rings, inner_rings[1:]
        ):
            connect_ordered_rings(inner, inner_angles, outer, outer_angles)
        connect_ordered_rings(
            inner_rings[-1][0], inner_rings[-1][1],
            boundary, boundary_angles,
        )

    # The branch circumference is the master discretization of the analytic
    # intersection loop. Its y coordinates are mapped exactly onto the main
    # cylinder's angular coordinate.
    beta_uniform = np.linspace(
        0.0, 2.0 * math.pi, n_branch_circumference, endpoint=False
    )

    # The STL topology audit welds coordinates at a scale tied to the model
    # diagonal. Do not retain two angular samples closer than that geometric
    # tolerance: their wall vertices can be distinct in float64 but collapse
    # to the same vertex after STL float32 serialization and coordinate
    # welding. Prefer exact quadrant samples over nearby uniform samples.
    angular_weld_tolerance = 5.0e-7

    def merge_angles(preferred, secondary):
        result = []
        for value in sorted(float(item) for item in preferred):
            if not result or value - result[-1] > angular_weld_tolerance:
                result.append(value)
        for value in sorted(float(item) for item in secondary):
            if all(
                abs(value - existing) > angular_weld_tolerance
                for existing in result
            ):
                result.append(value)
        return sorted(result)

    beta_values = merge_angles(
        (0.0, math.pi / 2.0, 3.0 * math.pi / 2.0),
        beta_uniform,
    )
    n_branch_circumference = len(beta_values)
    intersection_thetas = [
        math.acos(max(
            -1.0,
            min(1.0, branch_radius * math.sin(float(beta)) / main_radius),
        ))
        for beta in beta_values
    ]
    # Construct the intersection vertices once. Both cylinder patches must
    # reuse these exact coordinates; independently evaluating sin/cos and
    # sqrt on each surface can create distinct rounded STL vertices and leave
    # cracks along the junction even when the analytic coordinates agree.
    intersection_points_by_beta = {}
    intersection_points_by_theta = {}
    for beta in beta_values:
        x = branch_radius * math.cos(float(beta))
        y = branch_radius * math.sin(float(beta))
        z = math.sqrt(max(0.0, main_radius * main_radius - y * y))
        point = (x, y, z)
        beta_key = round(float(beta), 12)
        theta_key = round(math.acos(max(-1.0, min(1.0, y / main_radius))), 12)
        intersection_points_by_beta[beta_key] = point
        sides = intersection_points_by_theta.setdefault(theta_key, {})
        if x < -1.0e-10:
            sides[-1] = point
        elif x > 1.0e-10:
            sides[1] = point
        else:
            sides[-1] = point
            sides[1] = point
    theta_uniform = np.linspace(0.0, math.pi, n_main_half_circle + 1)
    # Keep uniform main-cylinder rows outside the branch footprint. Inside
    # the footprint, use only theta values mapped from the branch-loop nodes,
    # so every wall-boundary edge has an exactly matching branch-wall edge.
    theta_uniform_outside = [
        float(theta) for theta in theta_uniform
        if abs(main_radius * math.cos(float(theta)))
        >= branch_radius * (1.0 - 1.0e-12)
    ]
    # Keep analytic intersection samples authoritative. A uniform sample that
    # nearly coincides with one of them would create a very thin strip whose
    # distinct float64 vertices collapse during STL coordinate welding.
    theta_upper = merge_angles(
        (*intersection_thetas, 0.0, math.pi),
        theta_uniform_outside,
    )
    theta_lower = [value + math.pi for value in theta_upper]
    theta_full = theta_upper + theta_lower[1:-1]
    x_full = np.linspace(-main_half, main_half, 2 * n_main_axial_half + 1)
    x_half_fraction = np.linspace(0.0, 1.0, n_main_axial_half + 1)

    # Main-cylinder lower half remains continuous. The upper half is split
    # around the branch cylinder; the two patch boundaries reuse the branch
    # intersection loop vertices exactly.
    lower_rows = []
    for theta in theta_lower:
        y = main_radius * math.cos(float(theta))
        z = main_radius * math.sin(float(theta))
        lower_rows.append([(float(x), y, z) for x in x_full])
    add_grid(lower_rows)

    left_rows, right_rows = [], []
    for theta in theta_upper:
        y = main_radius * math.cos(float(theta))
        z = main_radius * math.sin(float(theta))
        if abs(abs(y) - branch_radius) <= branch_radius * 1.0e-10:
            x_intersection = 0.0
        elif abs(y) < branch_radius:
            x_intersection = math.sqrt(max(
                0.0, branch_radius * branch_radius - y * y
            ))
        else:
            x_intersection = 0.0
        shared_points = intersection_points_by_theta.get(
            round(float(theta), 12), {}
        )
        left_boundary = shared_points.get(-1)
        right_boundary = shared_points.get(1)
        left_row = [
            (
                -main_half + fraction * (main_half - x_intersection),
                y, z,
            )
            for fraction in x_half_fraction
        ]
        right_row = [
            (
                x_intersection + fraction * (main_half - x_intersection),
                y, z,
            )
            for fraction in x_half_fraction
        ]
        if left_boundary is not None:
            left_row[-1] = left_boundary
        if right_boundary is not None:
            right_row[0] = right_boundary
        left_rows.append(left_row)
        right_rows.append(right_row)
    add_grid(left_rows)
    add_grid(right_rows)

    # The exposed branch wall starts exactly on the intersection loop and
    # grows to the branch terminal plane. Its periodic seam is explicitly
    # closed, and the bottom row shares nodes with both main-wall patches.
    branch_rows = []
    for fraction in np.linspace(0.0, 1.0, n_branch_axial + 1):
        row = []
        for beta in beta_values:
            intersection_point = intersection_points_by_beta[
                round(float(beta), 12)
            ]
            x, y, z_intersection = intersection_point
            z = z_intersection + float(fraction) * (
                branch_top - z_intersection
            )
            row.append(
                intersection_point if fraction == 0.0 else (x, y, z)
            )
        branch_rows.append(row + [row[0]])
    add_grid(branch_rows)

    # Closed-shell production geometry needs terminal caps. Wall-only
    # reparametrization studies must not build them: cap triangulation is
    # unrelated work and can dominate source generation for long pipes.
    if validate_closed_shell:
        for x in (-main_half, main_half):
            boundary = [
                (
                    x,
                    main_radius * math.cos(float(theta)),
                    main_radius * math.sin(float(theta)),
                )
                for theta in theta_full
            ]
            add_disk("x", x, boundary, main_radius)

        branch_boundary = [
            (
                branch_radius * math.cos(float(beta)),
                branch_radius * math.sin(float(beta)),
                branch_top,
            )
            for beta in beta_values
        ]
        add_disk("z", branch_top, branch_boundary, branch_radius)

    clean_faces = []
    for face in faces:
        if len(set(face)) != 3:
            continue
        a, b, c = (vertices[index] for index in face)
        if np.linalg.norm(np.cross(b - a, c - a)) > 1.0e-14:
            clean_faces.append(face)
    if validate_closed_shell:
        oriented, topology = _orient_closed_surface(vertices, clean_faces)
    else:
        oriented, topology = _orient_open_surface(vertices, clean_faces)
    edge_records = []
    areas = []
    for face_index, (a_id, b_id, c_id) in enumerate(oriented):
        a, b, c = (vertices[index] for index in (a_id, b_id, c_id))
        for start, end in ((a_id, b_id), (b_id, c_id), (c_id, a_id)):
            length = float(np.linalg.norm(vertices[end] - vertices[start]))
            edge_records.append((length, start, end, face_index))
        areas.append(float(np.linalg.norm(np.cross(b - a, c - a)) * 0.5))
    edge_records.sort(key=lambda item: item[0])
    sorted_edge_lengths = [item[0] for item in edge_records]
    def describe_edges(records):
        return [
            {
                "length": length,
                "start_vertex": int(start),
                "end_vertex": int(end),
                "face_index": int(face_index),
                "start": vertices[start].tolist(),
                "end": vertices[end].tolist(),
            }
            for length, start, end, face_index in records
        ]
    shortest_edges = describe_edges(edge_records[:20])
    longest_edges = describe_edges(list(reversed(edge_records[-20:])))
    report = {
        "surface_method": "analytic_unequal_cylinder_intersection_parametric_triangulation",
        "intersection": {
            "units": "mm",
            "equations": [
                "x = +/-sqrt(R_branch^2-y^2)",
                "z = sqrt(R_main^2-y^2)",
                "|y| <= R_branch",
            ],
            "main_radius": main_radius,
            "branch_radius": branch_radius,
            "shared_curve_segments": n_branch_circumference,
        },
        "discretization": {
            "requested_max_edge_length": max_edge_length,
            "actual_max_edge_length": max(sorted_edge_lengths),
            "minimum_edge_length": sorted_edge_lengths[0],
            "shortest_edges": shortest_edges,
            "longest_edges": longest_edges,
            "edge_count_below_10_percent_target": sum(
                length < max_edge_length * 0.10 for length in sorted_edge_lengths
            ),
            "median_edge_length": float(np.median(sorted_edge_lengths)),
            "p95_edge_length": float(np.percentile(sorted_edge_lengths, 95)),
            "minimum_triangle_area": min(areas),
            "main_axial_segments_per_half": n_main_axial_half,
            "main_circumference_segments_per_half": n_main_half_circle,
            "junction_curve_segments": n_branch_circumference,
            "branch_circumference_segments": n_branch_circumference,
            "branch_axial_segments_above_intersection": n_branch_axial,
            "cap_radial_segments": (
                int(max(
                    math.ceil(
                        (0.96 - 0.08) * radius / (max_edge_length * 0.25)
                    ) + 1
                    for radius in (main_radius, branch_radius)
                )) if validate_closed_shell else 0
            ),
            "cap_maximum_radial_step": (
                max_edge_length * 0.25 if validate_closed_shell else None
            ),
        },
        "surface_topology": topology,
    }
    if report["discretization"]["actual_max_edge_length"] > max_edge_length * 1.05:
        raise ValueError(
            "Parametric STL discretization exceeded its maximum edge-length target: "
            f"{report['discretization']['actual_max_edge_length']:.6g} > {max_edge_length:.6g}; "
            "longest edges (length, endpoints, face index): "
            f"{json.dumps(longest_edges[:8], sort_keys=True)}"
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
    *, terminal_extension: float = 0.0, validate_closed_shell: bool = True,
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

    vertices, faces, mesh_report = _parametric_surface(
        mesh_size, terminal_extension, validate_closed_shell=validate_closed_shell
    )
    main_half = MAIN_HALF_LENGTH + terminal_extension
    branch_top = BRANCH_LENGTH + terminal_extension
    tolerance = 1.0e-9
    port_faces = {"main_left": [], "main_right": [], "branch": []}
    wall_faces = []
    if validate_closed_shell:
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
        if any(not port_faces[name] for name in port_faces):
            raise ValueError(
                "Analytic circular T-junction surface did not produce all port caps: "
                f"{ {k: len(v) for k, v in port_faces.items()} }"
            )
    else:
        wall_faces = list(faces)
    if not wall_faces:
        raise ValueError("Analytic circular T-junction surface produced no wall faces")

    mapping = OPERATING_MODES[operating_mode]
    # Keep the named-port contract stable for both closed-shell generation
    # and the open-wall -> remesh -> cap-reconstruction pipeline. In wall-only
    # mode the cap files are intentionally empty placeholders; the exact
    # analytic port centers are sufficient to match remeshed boundary loops.
    regions = {"wall": list(wall_faces), "inflow": [], "outflow": []}
    subregions = {}
    port_centers = {
        "main_left": (-main_half, 0.0, 0.0),
        "main_right": (main_half, 0.0, 0.0),
        "branch": (0.0, 0.0, branch_top),
    }
    for port, (region, subregion) in mapping.items():
        if validate_closed_shell:
            regions[region].extend(port_faces[port])
        subregions[subregion] = (region, port_faces[port], port_centers[port])
    all_faces = (
        regions["wall"] + regions["inflow"] + regions["outflow"]
        if validate_closed_shell else regions["wall"]
    )
    stl = input_dir / "circular_tee_manual.stl"
    surface_description = (
        "closed fluid-domain surface"
        if validate_closed_shell else "open wall-only surface"
    )
    _write_stl(stl, vertices, all_faces, surface_description)
    region_records = {}
    for name, group_faces in regions.items():
        patch = input_dir / f"{stl.stem}.{name}.stl"
        _write_stl(patch, vertices, group_faces, name)
        region_records[name] = {
            "file": patch.name, "sha256": _sha(patch),
            "triangle_count": len(group_faces),
        }
    subregion_records = {}
    for name, (parent, group_faces, center) in subregions.items():
        patch = input_dir / f"{stl.stem}.{name}.stl"
        _write_stl(patch, vertices, group_faces, name)
        subregion_records[name] = {
            "file": patch.name, "sha256": _sha(patch),
            "triangle_count": len(group_faces), "parent_region": parent,
            "center": [float(value) for value in center],
        }
    region_manifest = input_dir / "region_manifest.json"
    manifest_data = {
        "schema": "oneflow.stl-surface-regions", "version": 1,
        "surface_sha256": _sha(stl),
        "surface_kind": "closed_fluid_domain" if validate_closed_shell else "open_wall_only",
        "regions": region_records, "subregions": subregion_records,
    }
    if validate_closed_shell:
        manifest_data["closed_surface_sha256"] = manifest_data["surface_sha256"]
    region_manifest.write_text(
        json.dumps(manifest_data, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    geometry = {
        "schema": "oneflow.generated-geometry", "version": 1,
        "geometry": "circular_duct_comparison_pipe_tee",
        "geometry_source": "manual_stl", "geometry_variant": "circular_duct",
        "operating_mode": operating_mode, "units": "mm",
        "parameters": {
            "main_pipe_diameter": 2.0 * MAIN_RADIUS,
            "main_length": 2.0 * MAIN_HALF_LENGTH + 2.0 * terminal_extension,
            "main_x_min": -MAIN_HALF_LENGTH - terminal_extension,
            "main_x_max": MAIN_HALF_LENGTH + terminal_extension,
            "source_terminal_extension": terminal_extension,
            "branch_pipe_diameter": 2.0 * BRANCH_RADIUS,
            "branch_start_plane_z": 0.0,
            "branch_length_from_main_axis": BRANCH_LENGTH + terminal_extension,
            "branch_exposed_length_above_main": (
                BRANCH_LENGTH - MAIN_RADIUS + terminal_extension
            ),
            "branch_end_plane_z": BRANCH_LENGTH + terminal_extension,
            "main_axis": "+X", "branch_axis": "+Z",
            "junction": "Union of perpendicular unequal-radius circular fluid bores with analytically shared cylinder-intersection nodes",
        },
        "generator": {
            "kind": "analytic_cylinder_intersection_parametric_triangulation",
            "surface_approximation": "Piecewise planar triangles sampled directly on exact unequal-radius cylindrical surfaces; intersection curve nodes are shared exactly",
            "closed_shell_validation": (
                "passed" if validate_closed_shell else
                "deferred_until_wall_remesh_and_cap_assembly"
            ),
            **mesh_report,
        },
        "region_manifest": region_manifest.name,
        "stl_file": stl.name, "stl_sha256": _sha(stl),
        "surface": {
            "triangle_count": len(all_faces),
            "region_triangle_counts": {name: len(group_faces) for name, group_faces in regions.items()},
            "port_subregion_triangle_counts": {name: len(group_faces) for name, (_parent, group_faces, _center) in subregions.items()},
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
