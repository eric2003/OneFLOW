"""Reusable topology and planar-cap tools for remeshed open STL surfaces.

The helpers are geometry-neutral: callers provide an open wall triangle surface
and the original cutting-plane definitions. No CFD boundary roles or case
identities are inferred here.
"""
from __future__ import annotations

import math
from collections import defaultdict
from typing import Iterable, Mapping, Sequence

from grid.stl_import.reader import Point, Triangle


class SurfaceRemeshError(ValueError):
    """An open surface cannot be safely reconstructed into planar caps."""


def _vertex_key(point: Point, tolerance: float) -> tuple[int, int, int]:
    return tuple(int(round(float(value) / tolerance)) for value in point)


def extract_boundary_loops(
    triangles: Iterable[Triangle], tolerance: float,
) -> list[list[Point]]:
    """Extract ordered, closed boundary loops from a triangle surface.

    Interior edges must have exactly two incident triangles. Boundary vertices
    must have degree two; branched chains and non-manifold edges are rejected.
    """
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise SurfaceRemeshError("weld tolerance must be positive and finite")
    vertices: dict[tuple[int, int, int], Point] = {}
    edge_uses: dict[tuple[tuple[int, int, int], tuple[int, int, int]], int] = defaultdict(int)
    boundary_edges = []
    triangle_count = 0
    for triangle in triangles:
        if len(triangle) != 3:
            raise SurfaceRemeshError("surface contains a non-triangle facet")
        keys = [_vertex_key(point, tolerance) for point in triangle]
        if len(set(keys)) != 3:
            raise SurfaceRemeshError("surface contains a degenerate triangle after welding")
        for key, point in zip(keys, triangle):
            vertices.setdefault(key, tuple(float(value) for value in point))
        for index in range(3):
            edge = tuple(sorted((keys[index], keys[(index + 1) % 3])))
            edge_uses[edge] += 1
            if edge_uses[edge] > 2:
                raise SurfaceRemeshError("surface contains a non-manifold edge")
        triangle_count += 1
    if triangle_count == 0:
        raise SurfaceRemeshError("cannot extract boundaries from an empty surface")

    adjacency: dict[tuple[int, int, int], set[tuple[int, int, int]]] = defaultdict(set)
    for edge, count in edge_uses.items():
        if count == 1:
            first, second = edge
            adjacency[first].add(second)
            adjacency[second].add(first)
    if not adjacency:
        raise SurfaceRemeshError("surface has no open boundary loops")
    if any(len(neighbors) != 2 for neighbors in adjacency.values()):
        raise SurfaceRemeshError("surface boundary contains an open or branched chain")

    loops: list[list[Point]] = []
    visited: set[tuple[int, int, int]] = set()
    for start in sorted(adjacency):
        if start in visited:
            continue
        loop = [start]
        visited.add(start)
        previous = None
        current = start
        while True:
            candidates = sorted(item for item in adjacency[current] if item != previous)
            if not candidates:
                raise SurfaceRemeshError("surface boundary contains an open chain")
            following = candidates[0]
            if following == start:
                break
            if following in visited:
                raise SurfaceRemeshError("surface boundary loops intersect or repeat vertices")
            loop.append(following)
            visited.add(following)
            previous, current = current, following
        if len(loop) < 3:
            raise SurfaceRemeshError("surface boundary loop has fewer than three vertices")
        loops.append([vertices[key] for key in loop])
    return loops


def _normalized_plane(plane: Mapping) -> tuple[Point, Point, str]:
    name = plane.get("name")
    point = plane.get("point")
    normal = plane.get("normal")
    if not isinstance(name, str) or not name:
        raise SurfaceRemeshError("cutting plane has no non-empty name")
    if not isinstance(point, (list, tuple)) or len(point) != 3:
        raise SurfaceRemeshError(f"cutting plane {name!r} has an invalid point")
    if not isinstance(normal, (list, tuple)) or len(normal) != 3:
        raise SurfaceRemeshError(f"cutting plane {name!r} has an invalid normal")
    p = tuple(float(value) for value in point)
    n = tuple(float(value) for value in normal)
    if not all(math.isfinite(value) for value in (*p, *n)):
        raise SurfaceRemeshError(f"cutting plane {name!r} contains non-finite values")
    length = math.sqrt(sum(value * value for value in n))
    if length <= 0.0:
        raise SurfaceRemeshError(f"cutting plane {name!r} has a zero normal")
    return p, tuple(value / length for value in n), name


def match_boundary_loops_to_planes(
    loops: Sequence[Sequence[Point]],
    planes: Sequence[Mapping],
    tolerance: float,
) -> dict[str, list[Point]]:
    """Match each open boundary loop to exactly one requested cutting plane.

    Matching uses the maximum point-to-plane distance, not axis-aligned
    bounding boxes, so arbitrary oblique cuts are supported.
    """
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise SurfaceRemeshError("plane tolerance must be positive and finite")
    normalized = [_normalized_plane(plane) for plane in planes]
    names = [item[2] for item in normalized]
    if len(set(names)) != len(names):
        raise SurfaceRemeshError("cutting plane names must be unique")
    if len(loops) != len(normalized):
        raise SurfaceRemeshError(
            f"expected {len(normalized)} boundary loops, found {len(loops)}"
        )

    candidates: dict[int, list[tuple[float, str]]] = {}
    for loop_index, loop in enumerate(loops):
        if len(loop) < 3:
            raise SurfaceRemeshError("boundary loop has fewer than three vertices")
        matches = []
        for point, normal, name in normalized:
            residual = max(
                abs(sum((float(vertex[axis]) - point[axis]) * normal[axis]
                        for axis in range(3)))
                for vertex in loop
            )
            if residual <= tolerance:
                matches.append((residual, name))
        candidates[loop_index] = matches

    assignments: dict[str, list[Point]] = {}
    used_loops: set[int] = set()
    for point, normal, name in normalized:
        matching = [
            (residual, index)
            for index, matches in candidates.items()
            for residual, candidate_name in matches if candidate_name == name
        ]
        if len(matching) != 1:
            raise SurfaceRemeshError(
                f"cutting plane {name!r} matches {len(matching)} boundary loops; expected exactly one"
            )
        residual, index = matching[0]
        if index in used_loops:
            raise SurfaceRemeshError("one boundary loop was assigned to multiple cutting planes")
        used_loops.add(index)
        assignments[name] = list(loops[index])
    if len(used_loops) != len(loops):
        raise SurfaceRemeshError("one or more boundary loops do not match a requested cutting plane")
    return assignments


def _projection_basis(normal: Point) -> tuple[Point, Point]:
    reference = min(
        ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
        key=lambda axis: abs(sum(axis[i] * normal[i] for i in range(3))),
    )
    cross = (
        reference[1] * normal[2] - reference[2] * normal[1],
        reference[2] * normal[0] - reference[0] * normal[2],
        reference[0] * normal[1] - reference[1] * normal[0],
    )
    length = math.sqrt(sum(value * value for value in cross))
    u = tuple(value / length for value in cross)
    v = (
        normal[1] * u[2] - normal[2] * u[1],
        normal[2] * u[0] - normal[0] * u[2],
        normal[0] * u[1] - normal[1] * u[0],
    )
    return u, v


def validate_planar_loop(
    loop: Sequence[Point], plane: Mapping, tolerance: float,
) -> dict:
    """Validate planarity and non-zero projected area for an arbitrary plane."""
    point, normal, name = _normalized_plane(plane)
    if len(loop) < 3:
        raise SurfaceRemeshError(f"cut boundary {name!r} has fewer than three vertices")
    residuals = [
        abs(sum((vertex[axis] - point[axis]) * normal[axis] for axis in range(3)))
        for vertex in loop
    ]
    maximum = max(residuals)
    if maximum > tolerance:
        raise SurfaceRemeshError(
            f"cut boundary {name!r} is not planar: maximum residual {maximum:.9g}"
        )
    u, v = _projection_basis(normal)
    origin = loop[0]
    projected = [
        (sum((p[i] - origin[i]) * u[i] for i in range(3)),
         sum((p[i] - origin[i]) * v[i] for i in range(3)))
        for p in loop
    ]
    twice_area = sum(
        projected[i][0] * projected[(i + 1) % len(projected)][1]
        - projected[(i + 1) % len(projected)][0] * projected[i][1]
        for i in range(len(projected))
    )
    if abs(twice_area) <= tolerance * tolerance:
        raise SurfaceRemeshError(f"cut boundary {name!r} encloses zero planar area")
    return {
        "plane": name,
        "vertex_count": len(loop),
        "maximum_planarity_residual": maximum,
        "projected_area": abs(twice_area) * 0.5,
    }


def rebuild_planar_caps(
    gmsh,
    loops_by_plane: Mapping[str, Sequence[Point]],
    planes: Sequence[Mapping],
    target_size: float,
) -> dict[str, list[Triangle]]:
    """Generate quality-controlled planar caps using the exact remeshed wall loops.

    The caller must initialize Gmsh and provide a fresh model. Every original
    wall-loop vertex is inserted as a cap boundary vertex, making the seam
    conformal by construction. Gmsh performs a 2-D surface triangulation;
    no center-point fan is constructed by application code.
    """
    if not math.isfinite(target_size) or target_size <= 0.0:
        raise SurfaceRemeshError("cap target size must be positive and finite")
    plane_by_name = {str(plane.get("name")): plane for plane in planes}
    if set(loops_by_plane) != set(plane_by_name):
        raise SurfaceRemeshError("cap loops and cutting-plane names do not match exactly")
    gmsh.model.add("oneflow_planar_cut_caps")
    gmsh.option.setNumber("Mesh.MeshSizeMin", target_size * 0.2)
    gmsh.option.setNumber("Mesh.MeshSizeMax", target_size)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 1)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)

    surfaces: dict[str, int] = {}
    for name, loop in loops_by_plane.items():
        validate_planar_loop(loop, plane_by_name[name], max(target_size * 1.0e-7, 1.0e-10))
        point_tags = [gmsh.model.geo.addPoint(*point, target_size) for point in loop]
        line_tags = [
            gmsh.model.geo.addLine(point_tags[index], point_tags[(index + 1) % len(point_tags)])
            for index in range(len(point_tags))
        ]
        curve_loop = gmsh.model.geo.addCurveLoop(line_tags)
        surfaces[name] = gmsh.model.geo.addPlaneSurface([curve_loop])
    gmsh.model.geo.synchronize()
    # Each input wall edge is represented by one explicit CAD curve. Keep
    # exactly its two endpoint nodes so the cap seam cannot drift or gain
    # unmatched subdivisions relative to the remeshed wall.
    for surface_tag in surfaces.values():
        for dimension, curve_tag in gmsh.model.getBoundary(
            [(2, surface_tag)], combined=False, oriented=False, recursive=False
        ):
            if int(dimension) == 1:
                gmsh.model.mesh.setTransfiniteCurve(int(curve_tag), 2)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.Optimize", 1)
    gmsh.model.mesh.generate(2)

    node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
    node_points = {
        int(tag): tuple(float(value) for value in coordinates[3 * index:3 * index + 3])
        for index, tag in enumerate(node_tags)
    }
    result: dict[str, list[Triangle]] = {}
    for name, surface_tag in surfaces.items():
        element_types, _, element_node_blocks = gmsh.model.mesh.getElements(2, surface_tag)
        triangles: list[Triangle] = []
        for element_type, element_nodes in zip(element_types, element_node_blocks):
            if int(element_type) != 2:
                raise SurfaceRemeshError(
                    f"cap {name!r} contains unsupported Gmsh element type {element_type}"
                )
            for offset in range(0, len(element_nodes), 3):
                ids = [int(value) for value in element_nodes[offset:offset + 3]]
                triangles.append(tuple(node_points[node_id] for node_id in ids))
        if not triangles:
            raise SurfaceRemeshError(f"Gmsh generated no triangles for cap {name!r}")
        result[name] = triangles
    return result
