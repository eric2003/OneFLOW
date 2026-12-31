"""Generic plane cutting for closed STL triangle surfaces.

This module deliberately knows nothing about cylinders, radii, centerlines or
analytic surface equations. It clips an input triangle shell against one or
more user-supplied planes, extracts the resulting boundary loops and
triangulates planar end caps. The two-plane API remains available for simple
inlet/outlet geometries; the multi-plane API supports branching multi-port shells.
"""
from __future__ import annotations

import math
from collections import Counter, defaultdict
from typing import Iterable

from grid.stl_import.indexed_surface import (
    EdgeIntersectionCache, IndexedSurface, VertexProvenance,
)
from grid.stl_import.reader import Point, Triangle
from grid.stl_import.surface import StlGeometryError, _weld_vertices


def _sub(a: Point, b: Point) -> Point:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a: Point, b: Point) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Point, b: Point) -> Point:
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def _norm(vector: Point) -> float:
    return math.sqrt(_dot(vector, vector))


def _unit(vector: Point, label: str) -> Point:
    length = _norm(vector)
    if not math.isfinite(length) or length <= 0.0:
        raise StlGeometryError(f"{label} must be finite and non-zero")
    return (vector[0]/length, vector[1]/length, vector[2]/length)


def _plane_distance(point: Point, origin: Point, normal: Point) -> float:
    return _dot(_sub(point, origin), normal)


def _project(point: Point, origin: Point, normal: Point) -> Point:
    distance = _plane_distance(point, origin, normal)
    return (point[0]-distance*normal[0], point[1]-distance*normal[1],
            point[2]-distance*normal[2])


def _clean(points: list[Point], tolerance: float) -> list[Point]:
    result = []
    for point in points:
        if not result or math.dist(point, result[-1]) > tolerance:
            result.append(point)
    if len(result) > 1 and math.dist(result[0], result[-1]) <= tolerance:
        result.pop()
    return result


def _clip_polygon(
    polygon: list[Point],
    origin: Point,
    normal: Point,
    keep_positive: bool,
    tolerance: float,
    source_vertices: set[Point] | None = None,
) -> list[Point]:
    if not polygon:
        return []
    def signed(point):
        return _plane_distance(point, origin, normal)
    def inside(distance):
        return distance >= -tolerance if keep_positive else distance <= tolerance

    def retained_vertex(point, distance):
        # Preserve original STL coordinates. Vertices introduced by an
        # earlier plane are projected when they enter this plane's tolerance
        # band, but the same retained coordinate is also used when an edge
        # intersection lands on that endpoint.
        is_source_vertex = source_vertices is None or point in source_vertices
        if is_source_vertex:
            return point
        if abs(distance) <= tolerance:
            return _project(point, origin, normal)
        return point

    result = []
    previous = polygon[-1]
    previous_distance = signed(previous)
    previous_inside = inside(previous_distance)
    for current in polygon:
        current_distance = signed(current)
        current_inside = inside(current_distance)
        if current_inside != previous_inside:
            # Evaluate a shared mesh-edge intersection in a canonical
            # endpoint order. Adjacent STL facets traverse their common edge
            # in opposite directions; evaluating the interpolation in each
            # facet's local order can produce slightly different floating-
            # point coordinates for what must be one topological vertex.
            edge_start, edge_end = sorted((previous, current))
            start_distance = signed(edge_start)
            end_distance = signed(edge_end)

            # A point in the plane tolerance band is already treated as
            # inside. Intersecting the same edge against the mathematical
            # zero plane would create a second point very close to that
            # endpoint. This is especially visible for binary STL: float32
            # serialization can move an intended station-ring vertex by a
            # few nanometres, and the resulting interpolation can create
            # artificial 1e-8..1e-7 m sliver edges on otherwise regular
            # geometry. Reuse the in-band endpoint instead of manufacturing
            # a nearby intersection.
            if abs(start_distance) <= tolerance:
                intersection = retained_vertex(edge_start, start_distance)
            elif abs(end_distance) <= tolerance:
                intersection = retained_vertex(edge_end, end_distance)
            else:
                edge_denominator = start_distance - end_distance
                if abs(edge_denominator) <= 1.0e-30:
                    raise StlGeometryError("unstable triangle-plane intersection")
                edge_fraction = start_distance / edge_denominator
                intersection = tuple(
                    edge_start[axis]
                    + edge_fraction * (edge_end[axis] - edge_start[axis])
                    for axis in range(3)
                )
                intersection = _project(intersection, origin, normal)
            result.append(intersection)
        if current_inside:
            result.append(retained_vertex(current, current_distance))
        previous, previous_distance, previous_inside = (
            current, current_distance, current_inside
        )
    return _clean(result, tolerance)



def _clip_polygon_ids(
    polygon: list[int],
    surface: IndexedSurface,
    origin: Point,
    normal: Point,
    plane_name: str,
    keep_positive: bool,
    tolerance: float,
    intersection_cache: EdgeIntersectionCache,
    source_vertex_ids: set[int] | None = None,
) -> list[int]:
    """Clip an indexed polygon while preserving shared vertex/edge identity.

    Every proper crossing is keyed by the canonical indexed edge and plane
    name. Thus adjacent facets, including facets traversing a shared edge in
    opposite directions, receive the exact same generated vertex ID.
    """
    if not polygon:
        return []

    registry = surface.registry

    def distance(vertex_id: int) -> float:
        return _plane_distance(registry.point(vertex_id), origin, normal)

    def inside(value: float) -> bool:
        return value >= -tolerance if keep_positive else value <= tolerance

    def retained(vertex_id: int, signed_distance: float) -> int:
        if source_vertex_ids is not None and vertex_id not in source_vertex_ids:
            if abs(signed_distance) <= tolerance:
                projected = _project(registry.point(vertex_id), origin, normal)
                return registry.project(
                    vertex_id,
                    projected,
                    VertexProvenance(
                        kind="plane_projection",
                        plane_name=plane_name,
                    ),
                )
        return vertex_id

    result: list[int] = []
    previous_id = polygon[-1]
    previous_distance = distance(previous_id)
    previous_inside = inside(previous_distance)

    for current_id in polygon:
        current_distance = distance(current_id)
        current_inside = inside(current_distance)

        if current_inside != previous_inside:
            if abs(previous_distance) <= tolerance:
                intersection_id = retained(previous_id, previous_distance)
            elif abs(current_distance) <= tolerance:
                intersection_id = retained(current_id, current_distance)
            else:
                edge_id = surface.edge_id(previous_id, current_id)
                first_id, second_id = surface.edge_vertices[edge_id]
                first_point = registry.point(first_id)
                second_point = registry.point(second_id)
                first_distance = _plane_distance(first_point, origin, normal)
                second_distance = _plane_distance(second_point, origin, normal)
                denominator = first_distance - second_distance
                if abs(denominator) <= 1.0e-30:
                    raise StlGeometryError("unstable indexed triangle-plane intersection")
                fraction = first_distance / denominator
                intersection = tuple(
                    first_point[axis]
                    + fraction * (second_point[axis] - first_point[axis])
                    for axis in range(3)
                )
                intersection = _project(intersection, origin, normal)
                intersection_id = intersection_cache.get_or_add(
                    surface, edge_id, plane_name, intersection
                )
            result.append(intersection_id)

        if current_inside:
            result.append(retained(current_id, current_distance))

        previous_id = current_id
        previous_distance = current_distance
        previous_inside = current_inside

    # Polygon-local cleanup is by identity, never by a second coordinate weld.
    cleaned: list[int] = []
    for vertex_id in result:
        if not cleaned or vertex_id != cleaned[-1]:
            cleaned.append(vertex_id)
    if len(cleaned) > 1 and cleaned[0] == cleaned[-1]:
        cleaned.pop()
    return cleaned

def _validate_shell(triangles: list[Triangle], tolerance: float) -> None:
    if not triangles:
        raise StlGeometryError("STL contains no triangles")
    raw = [point for triangle in triangles for point in triangle]
    points, triangle_ids = _weld_vertices(raw, tolerance)
    uses = defaultdict(list)
    adjacency = defaultdict(set)
    signed_volume = 0.0
    for triangle, ids in zip(triangles, triangle_ids):
        if len(set(ids)) != 3:
            raise StlGeometryError("STL contains a degenerate triangle after vertex welding")
        a, b, c = triangle
        signed_volume += (
            a[0] * (b[1]*c[2] - b[2]*c[1])
            + a[1] * (b[2]*c[0] - b[0]*c[2])
            + a[2] * (b[0]*c[1] - b[1]*c[0])
        ) / 6.0
        for index in range(3):
            first, second = ids[index], ids[(index+1) % 3]
            uses[tuple(sorted((first, second)))].append(
                1 if first < second else -1
            )
            adjacency[first].add(second)
            adjacency[second].add(first)
    if any(len(values) != 2 or sum(values) != 0 for values in uses.values()):
        raise StlGeometryError("generic cutting requires one closed, consistently oriented, two-manifold STL shell")
    if not math.isfinite(signed_volume) or signed_volume <= tolerance**3:
        raise StlGeometryError("STL triangle winding must point outward and enclose positive volume")
    pending, visited = [0], set()
    while pending:
        current = pending.pop()
        if current in visited:
            continue
        visited.add(current)
        pending.extend(adjacency[current] - visited)
    if len(visited) != len(points):
        raise StlGeometryError("generic cutting requires one connected STL shell")



def _validate_indexed_shell(
    surface: IndexedSurface,
    tolerance: float,
    triangles: list[tuple[int, int, int]] | None = None,
) -> None:
    """Validate a closed, oriented shell without reconstructing vertex identity."""
    indexed_triangles = surface.triangles if triangles is None else triangles
    if not indexed_triangles:
        raise StlGeometryError("STL contains no triangles")

    edge_uses: dict[tuple[int, int], list[int]] = defaultdict(list)
    adjacency: dict[int, set[int]] = defaultdict(set)
    signed_volume = 0.0

    used_vertices = {vertex_id for ids in indexed_triangles for vertex_id in ids}
    for ids in indexed_triangles:
        if len(set(ids)) != 3:
            raise StlGeometryError("STL contains a degenerate indexed triangle")
        a, b, c = (surface.registry.point(vertex_id) for vertex_id in ids)
        if _norm(_cross(_sub(b, a), _sub(c, a))) <= tolerance * tolerance:
            raise StlGeometryError("STL contains a degenerate triangle after vertex indexing")
        signed_volume += (
            a[0] * (b[1]*c[2] - b[2]*c[1])
            + a[1] * (b[2]*c[0] - b[0]*c[2])
            + a[2] * (b[0]*c[1] - b[1]*c[0])
        ) / 6.0
        for index in range(3):
            first, second = ids[index], ids[(index + 1) % 3]
            edge_uses[tuple(sorted((first, second)))].append(
                1 if first < second else -1
            )
            adjacency[first].add(second)
            adjacency[second].add(first)

    if any(len(uses) != 2 or sum(uses) != 0 for uses in edge_uses.values()):
        raise StlGeometryError(
            "generic cutting requires one closed, consistently oriented, "
            "two-manifold indexed STL shell"
        )
    if not math.isfinite(signed_volume) or signed_volume <= tolerance ** 3:
        raise StlGeometryError(
            "STL triangle winding must point outward and enclose positive volume"
        )

    pending = [indexed_triangles[0][0]]
    visited: set[int] = set()
    while pending:
        current = pending.pop()
        if current in visited:
            continue
        visited.add(current)
        pending.extend(adjacency[current] - visited)
    if visited != used_vertices:
        raise StlGeometryError("generic cutting requires one connected indexed STL shell")

def _extract_loop(edges: list[tuple[int, int]], points: list[Point], label: str) -> list[Point]:
    if len(edges) < 3:
        raise StlGeometryError(f"{label} cut did not produce a closed boundary loop")
    adjacency = defaultdict(set)
    for a, b in edges:
        adjacency[a].add(b)
        adjacency[b].add(a)
    if any(len(neighbors) != 2 for neighbors in adjacency.values()):
        raise StlGeometryError(f"{label} cut boundary is open, branched, or self-touching")
    start, current, previous = min(adjacency), min(adjacency), -1
    ordered = [start]
    while True:
        candidates = adjacency[current] - ({previous} if previous >= 0 else set())
        following = min(candidates)
        if following == start:
            break
        if following in ordered:
            raise StlGeometryError(f"{label} cut boundary repeats a vertex")
        ordered.append(following)
        previous, current = current, following
        if len(ordered) > len(adjacency):
            raise StlGeometryError(f"{label} cut boundary traversal did not close")
    if len(ordered) != len(adjacency):
        raise StlGeometryError(f"{label} cut produced multiple boundary loops")
    return [points[index] for index in ordered]



def _extract_loop_ids(edges: list[tuple[int, int]], label: str) -> list[int]:
    """Extract one ordered boundary loop without converting IDs to coordinates."""
    if len(edges) < 3:
        raise StlGeometryError(f"{label} cut did not produce a closed boundary loop")
    adjacency: dict[int, set[int]] = defaultdict(set)
    for first, second in edges:
        adjacency[first].add(second)
        adjacency[second].add(first)
    if any(len(neighbors) != 2 for neighbors in adjacency.values()):
        raise StlGeometryError(f"{label} cut boundary is open, branched, or self-touching")
    start = min(adjacency)
    current = start
    previous = -1
    ordered = [start]
    while True:
        candidates = adjacency[current] - ({previous} if previous >= 0 else set())
        following = min(candidates)
        if following == start:
            break
        if following in ordered:
            raise StlGeometryError(f"{label} cut boundary repeats a vertex")
        ordered.append(following)
        previous, current = current, following
        if len(ordered) > len(adjacency):
            raise StlGeometryError(f"{label} cut boundary traversal did not close")
    if len(ordered) != len(adjacency):
        raise StlGeometryError(f"{label} cut produced multiple boundary loops")
    return ordered


def _extract_cap_loop_ids(
    triangles: list[tuple[int, int, int]], label: str
) -> list[int]:
    """Extract a reusable cap perimeter directly from indexed triangles."""
    if not triangles:
        raise StlGeometryError(f"{label} reusable cap contains no triangles")
    edge_counts = Counter()
    for ids in triangles:
        if len(set(ids)) != 3:
            raise StlGeometryError(f"{label} reusable cap contains a degenerate triangle")
        for index in range(3):
            edge_counts[tuple(sorted((ids[index], ids[(index + 1) % 3])))] += 1
    if any(count > 2 for count in edge_counts.values()):
        raise StlGeometryError(f"{label} reusable cap contains non-manifold edges")
    boundary = [edge for edge, count in edge_counts.items() if count == 1]
    return _extract_loop_ids(sorted(boundary), label)

def _extract_cap_loop(
    triangles: list[Triangle], tolerance: float, label: str
) -> list[Point]:
    """Extract the perimeter of an already accepted, reusable cap patch."""
    if not triangles:
        raise StlGeometryError(f"{label} reusable cap contains no triangles")
    raw = [point for triangle in triangles for point in triangle]
    points, triangle_ids = _weld_vertices(raw, tolerance)
    edge_counts = Counter()
    for ids in triangle_ids:
        if len(set(ids)) != 3:
            raise StlGeometryError(f"{label} reusable cap contains a degenerate triangle")
        for index in range(3):
            edge_counts[tuple(sorted((ids[index], ids[(index + 1) % 3])))] += 1
    if any(count > 2 for count in edge_counts.values()):
        raise StlGeometryError(f"{label} reusable cap contains non-manifold edges")
    boundary_edges = sorted(
        edge for edge, count in edge_counts.items() if count == 1
    )
    return _extract_loop(boundary_edges, points, label)


def _find_existing_cap(
    triangles: list[Triangle],
    origin: Point,
    normal: Point,
    outward_normal: Point,
    tolerance: float,
    label: str,
) -> set[int]:
    """Find and validate a complete source cap coincident with a cut plane.

    A coplanar patch is reusable only when its complete boundary is shared
    with the retained side surface and its winding already points outwards.
    Merely finding coplanar triangles is not enough: that could be a partial
    patch or an unrelated coplanar wall.
    """
    candidates = {
        index for index, triangle in enumerate(triangles)
        if all(abs(_plane_distance(point, origin, normal)) <= tolerance
               for point in triangle)
    }
    if not candidates:
        return set()

    raw = [point for triangle in triangles for point in triangle]
    points, triangle_ids = _weld_vertices(raw, tolerance)
    cap_edges = Counter()
    side_edges = Counter()
    for index, ids in enumerate(triangle_ids):
        target = cap_edges if index in candidates else side_edges
        for edge_index in range(3):
            target[tuple(sorted((ids[edge_index], ids[(edge_index + 1) % 3])))] += 1

    if any(count > 2 for count in cap_edges.values()):
        raise StlGeometryError(f"{label} coincident cap contains non-manifold edges")
    boundary_edges = {edge for edge, count in cap_edges.items() if count == 1}
    if len(boundary_edges) < 3:
        raise StlGeometryError(f"{label} coincident cap has no valid perimeter")

    shared_boundary = {
        edge for edge, count in side_edges.items()
        if count == 1 and all(
            abs(_plane_distance(points[vertex], origin, normal)) <= 2 * tolerance
            for vertex in edge
        )
    }
    if boundary_edges != shared_boundary:
        cap_only = sorted(boundary_edges - shared_boundary)
        side_only = sorted(shared_boundary - boundary_edges)

        def describe_edges(edges):
            return [
                [list(points[a]), list(points[b])]
                for a, b in edges[:8]
            ]

        raise StlGeometryError(
            f"{label} coplanar triangles do not form a complete reusable cap: "
            f"cap_boundary_edges={len(boundary_edges)}, "
            f"shared_side_boundary_edges={len(shared_boundary)}, "
            f"cap_only_edges={len(cap_only)} {describe_edges(cap_only)}, "
            f"side_only_edges={len(side_only)} {describe_edges(side_only)}"
        )

    for index in candidates:
        a, b, c = (points[vertex] for vertex in triangle_ids[index])
        oriented_area = _dot(_cross(_sub(b, a), _sub(c, a)), outward_normal)
        if oriented_area <= tolerance * tolerance:
            raise StlGeometryError(
                f"{label} coincident cap winding does not match the required outward direction"
            )

    _extract_loop(sorted(boundary_edges), points, label)
    return candidates



def _find_existing_cap_ids(
    triangles: list[tuple[int, int, int]],
    surface: IndexedSurface,
    origin: Point,
    normal: Point,
    outward_normal: Point,
    tolerance: float,
    label: str,
) -> set[int]:
    """Find a complete coplanar cap using shared indexed vertex identities."""
    registry = surface.registry
    candidates = {
        index for index, ids in enumerate(triangles)
        if all(abs(_plane_distance(registry.point(vertex_id), origin, normal)) <= tolerance
               for vertex_id in ids)
    }
    if not candidates:
        return set()

    cap_edges = Counter()
    side_edges = Counter()
    for index, ids in enumerate(triangles):
        target = cap_edges if index in candidates else side_edges
        for edge_index in range(3):
            target[tuple(sorted((ids[edge_index], ids[(edge_index + 1) % 3])))] += 1

    if any(count > 2 for count in cap_edges.values()):
        raise StlGeometryError(f"{label} coincident cap contains non-manifold edges")
    boundary_edges = {edge for edge, count in cap_edges.items() if count == 1}
    if len(boundary_edges) < 3:
        raise StlGeometryError(f"{label} coincident cap has no valid perimeter")
    shared_boundary = {
        edge for edge, count in side_edges.items()
        if count == 1 and all(
            abs(_plane_distance(registry.point(vertex_id), origin, normal))
            <= 2.0 * tolerance for vertex_id in edge
        )
    }
    if boundary_edges != shared_boundary:
        cap_only = sorted(boundary_edges - shared_boundary)
        side_only = sorted(shared_boundary - boundary_edges)
        def describe(edges):
            return [
                [list(registry.point(first)), list(registry.point(second))]
                for first, second in edges[:8]
            ]
        raise StlGeometryError(
            f"{label} coplanar triangles do not form a complete reusable cap: "
            f"cap_boundary_edges={len(boundary_edges)}, "
            f"shared_side_boundary_edges={len(shared_boundary)}, "
            f"cap_only_edges={len(cap_only)} {describe(cap_only)}, "
            f"side_only_edges={len(side_only)} {describe(side_only)}"
        )

    for index in candidates:
        a, b, c = (registry.point(vertex_id) for vertex_id in triangles[index])
        oriented_area = _dot(_cross(_sub(b, a), _sub(c, a)), outward_normal)
        if oriented_area <= tolerance * tolerance:
            raise StlGeometryError(
                f"{label} coincident cap winding does not match the required outward direction"
            )
    _extract_loop_ids(sorted(boundary_edges), label)
    return candidates

def _orient2(a, b, c):
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])


def _triangulate_cap_indices(
    loop: list[Point],
    plane_normal: Point,
    outward_normal: Point,
    tolerance: float,
) -> list[tuple[int, int, int]]:
    """Ear-clip a planar loop and return indices into the original loop."""
    reference = min(((1.,0.,0.), (0.,1.,0.), (0.,0.,1.)),
                    key=lambda axis: abs(_dot(axis, plane_normal)))
    u = _unit(_cross(reference, plane_normal), "projection basis")
    v = _cross(plane_normal, u)
    origin = loop[0]
    points2 = [(_dot(_sub(p, origin), u), _dot(_sub(p, origin), v)) for p in loop]
    area2 = sum(
        points2[i][0]*points2[(i+1)%len(points2)][1]
        - points2[(i+1)%len(points2)][0]*points2[i][1]
        for i in range(len(points2))
    )
    if abs(area2) <= tolerance*tolerance:
        raise StlGeometryError("cut boundary encloses zero area")
    winding = 1.0 if area2 > 0 else -1.0
    remaining = list(range(len(loop)))
    triangles: list[tuple[int, int, int]] = []
    area_tolerance = tolerance*tolerance

    def contains(p, a, b, c):
        return (winding*_orient2(a,b,p) >= -area_tolerance
                and winding*_orient2(b,c,p) >= -area_tolerance
                and winding*_orient2(c,a,p) >= -area_tolerance)

    while len(remaining) > 3:
        found = False
        for position, current in enumerate(remaining):
            previous = remaining[position-1]
            following = remaining[(position+1) % len(remaining)]
            a, b, c = points2[previous], points2[current], points2[following]
            if winding*_orient2(a,b,c) <= area_tolerance:
                continue
            if any(contains(points2[other],a,b,c)
                   for other in remaining if other not in (previous,current,following)):
                continue
            triangles.append((previous,current,following))
            del remaining[position]
            found = True
            break
        if not found:
            raise StlGeometryError("cut boundary could not be triangulated as a simple planar polygon")
    triangles.append(tuple(remaining))
    oriented = []
    for first, second, third in triangles:
        a, b, c = loop[first], loop[second], loop[third]
        if _dot(_cross(_sub(b,a),_sub(c,a)),outward_normal) < 0:
            second, third = third, second
        oriented.append((first,second,third))
    return oriented


def _triangulate_cap(
    loop: list[Point], plane_normal: Point,
    outward_normal: Point, tolerance: float,
) -> list[Triangle]:
    indices = _triangulate_cap_indices(
        loop, plane_normal, outward_normal, tolerance
    )
    return [tuple(loop[index] for index in triangle) for triangle in indices]


def _triangulate_cap_ids(
    loop_ids: list[int],
    surface: IndexedSurface,
    plane_normal: Point,
    outward_normal: Point,
    tolerance: float,
) -> list[tuple[int, int, int]]:
    loop = [surface.registry.point(vertex_id) for vertex_id in loop_ids]
    triangles = _triangulate_cap_indices(
        loop, plane_normal, outward_normal, tolerance
    )
    return [tuple(loop_ids[index] for index in triangle) for triangle in triangles]


def _trace_vertex_provenance(
    surface: IndexedSurface,
    vertex_id: int,
    ancestors: frozenset[int] = frozenset(),
) -> dict:
    """Return the complete, auditable source lineage for a boundary vertex."""
    if vertex_id in ancestors:
        raise StlGeometryError(
            f"cyclic vertex provenance detected for indexed vertex {vertex_id}"
        )
    origins = surface.registry.provenance(vertex_id)
    if not origins:
        raise StlGeometryError(
            f"boundary vertex {vertex_id} has no recorded geometric provenance"
        )
    next_ancestors = ancestors | {vertex_id}
    records = []
    for origin in origins:
        record = {"kind": origin.kind}
        for name in (
            "source_occurrence",
            "source_edge_id",
            "intersected_edge_id",
            "plane_name",
        ):
            value = getattr(origin, name)
            if value is not None:
                record[name] = list(value) if name == "source_occurrence" else value
        if origin.parent_vertex_ids:
            record["parents"] = [
                _trace_vertex_provenance(surface, parent_id, next_ancestors)
                for parent_id in origin.parent_vertex_ids
            ]
        records.append(record)
    return {
        "vertex_id": vertex_id,
        "point": list(surface.registry.point(vertex_id)),
        "origins": records,
    }


def cut_closed_surface_between_planes(
    triangles: Iterable[Triangle],
    inlet_point: Point,
    inlet_normal: Point,
    outlet_point: Point,
    outlet_normal: Point,
    tolerance: float = 1.0e-8,
    inlet_keep_positive: bool = True,
    outlet_keep_positive: bool = False,
    generate_caps: bool = True,
    source_vertex_policy: str = "preserve",
) -> dict:
    """Compatibility adapter for the generic named-plane cutter.

    The legacy inlet/outlet arguments and result keys are preserved, but all
    clipping, cap reuse, welding and topology work is performed by
    :func:`cut_closed_surface_by_planes`.
    """
    result = cut_closed_surface_by_planes(
        list(triangles),
        [
            {
                "name": "inlet",
                "point": inlet_point,
                "normal": inlet_normal,
                "keep_positive": inlet_keep_positive,
            },
            {
                "name": "outlet",
                "point": outlet_point,
                "normal": outlet_normal,
                "keep_positive": outlet_keep_positive,
            },
        ],
        tolerance=tolerance,
        generate_caps=generate_caps,
        source_vertex_policy=source_vertex_policy,
    )
    inlet = result["planes"]["inlet"]
    outlet = result["planes"]["outlet"]
    inlet_cap = result["cap_triangles"]["inlet"]
    outlet_cap = result["cap_triangles"]["outlet"]
    return {
        "side_triangles": result["side_triangles"],
        "boundary_vertex_ids": result["boundary_vertex_ids"],
        "boundary_edge_ids": result["boundary_edge_ids"],
        "boundary_vertex_provenance": result["boundary_vertex_provenance"],
        "side_triangle_vertex_ids": result["side_triangle_vertex_ids"],
        "cap_triangle_vertex_ids": result["cap_triangle_vertex_ids"],
        "inlet_loop": result["boundary_loops"]["inlet"],
        "outlet_loop": result["boundary_loops"]["outlet"],
        "inlet_cap_triangles": inlet_cap,
        "outlet_cap_triangles": outlet_cap,
        "closed_triangles": result["closed_triangles"],
        "closed_surface_is_closed": result["closed_surface_is_closed"],
        "open_boundary_edge_count": result["open_boundary_edge_count"],
        "inlet_cap_generated": inlet["cap_generated"],
        "outlet_cap_generated": outlet["cap_generated"],
        "source_triangle_count": result["source_triangle_count"],
        "side_triangle_count": result["side_triangle_count"],
        "removed_degenerate_triangle_count": result["removed_degenerate_triangle_count"],
        "welded_vertex_count": result["welded_vertex_count"],
        "inlet_loop_vertex_count": inlet["loop_vertex_count"],
        "outlet_loop_vertex_count": outlet["loop_vertex_count"],
        "inlet_cap_triangle_count": len(inlet_cap),
        "outlet_cap_triangle_count": len(outlet_cap),
        "inlet_cap_reused": inlet["cap_reused"],
        "outlet_cap_reused": outlet["cap_reused"],
    }


def _cut_closed_surface(
    triangles: Iterable[Triangle],
    planes: list[dict],
    tolerance: float = 1.0e-8,
    generate_caps: bool = True,
    force_regenerate_coincident_caps: bool = False,
    minimum_plane_count: int = 2,
    source_vertex_policy: str = "preserve",
) -> dict:
    """Clip one closed shell by any number of named planes and cap each port.

    The operation is geometry-agnostic: each plane supplies only a stable name,
    point, normal and retained half-space. All cap loops are extracted from the
    clipped shell and validated independently before the complete shell is
    accepted. Plane intersections at shared cut edges are rejected explicitly.
    """
    source = list(triangles)
    if source_vertex_policy not in ("preserve", "snap"):
        raise StlGeometryError(
            "source_vertex_policy must be 'preserve' or 'snap'"
        )
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise StlGeometryError("tolerance must be positive and finite")
    if not isinstance(planes, list) or len(planes) < minimum_plane_count:
        raise StlGeometryError(
            "generic cutting requires at least " + str(minimum_plane_count) + " plane(s)"
        )

    normalized = []
    names = set()
    for index, record in enumerate(planes):
        if not isinstance(record, dict):
            raise StlGeometryError(f"cutting plane {index} must be an object")
        name = record.get("name")
        point = record.get("point")
        normal = record.get("normal")
        keep_positive = record.get("keep_positive")
        if not isinstance(name, str) or not name.strip() or name in names:
            raise StlGeometryError("cutting plane names must be non-empty and unique")
        if not isinstance(point, (list, tuple)) or len(point) != 3:
            raise StlGeometryError(f"{name} point requires three coordinates")
        if not all(math.isfinite(float(value)) for value in point):
            raise StlGeometryError(f"{name} point must contain finite coordinates")
        if not isinstance(normal, (list, tuple)) or len(normal) != 3:
            raise StlGeometryError(f"{name} normal requires three coordinates")
        if not isinstance(keep_positive, bool):
            raise StlGeometryError(f"{name} keep_positive must be boolean")
        origin = tuple(float(value) for value in point)
        unit_normal = _unit(tuple(float(value) for value in normal), f"{name} normal")
        normalized.append({
            "name": name, "point": origin, "normal": unit_normal,
            "keep_positive": keep_positive,
        })
        names.add(name)

    # Establish vertex and edge identity once. Every subsequent operation,
    # including cap reuse and boundary reconstruction, uses these same IDs.
    indexed_source = IndexedSurface.from_triangles(source, tolerance)
    _validate_indexed_shell(indexed_source, tolerance)
    source_vertex_ids = (
        set(range(len(indexed_source.registry)))
        if source_vertex_policy == "preserve" else set()
    )
    intersection_cache = EdgeIntersectionCache()

    clipped_ids: list[tuple[int, int, int]] = []
    for source_triangle_ids in indexed_source.triangles:
        polygon_ids = list(source_triangle_ids)
        for plane in normalized:
            polygon_ids = _clip_polygon_ids(
                polygon_ids,
                indexed_source,
                plane["point"],
                plane["normal"],
                plane["name"],
                plane["keep_positive"],
                tolerance,
                intersection_cache,
                source_vertex_ids,
            )
            if not polygon_ids:
                break
        for index in range(1, len(polygon_ids) - 1):
            candidate = (
                polygon_ids[0], polygon_ids[index], polygon_ids[index + 1]
            )
            a, b, c = (
                indexed_source.registry.point(vertex_id) for vertex_id in candidate
            )
            if _norm(_cross(_sub(b, a), _sub(c, a))) > tolerance * tolerance:
                clipped_ids.append(candidate)
    if not clipped_ids:
        raise StlGeometryError("cutting planes removed the complete STL surface")

    # Reuse complete coincident source caps by comparing their actual indexed
    # perimeter edges against the retained side surface.
    remaining_ids = list(clipped_ids)
    reused_caps_ids: dict[str, list[tuple[int, int, int]]] = {}
    for plane in normalized:
        normal = plane["normal"]
        outward = tuple(-value for value in normal) if plane["keep_positive"] else normal
        retained_surface_ids = [
            *remaining_ids,
            *(triangle for cap in reused_caps_ids.values() for triangle in cap),
        ]
        candidates = _find_existing_cap_ids(
            retained_surface_ids,
            indexed_source,
            plane["point"],
            normal,
            outward,
            tolerance,
            plane["name"],
        )
        remaining_candidates = {
            index for index in candidates if index < len(remaining_ids)
        }
        if force_regenerate_coincident_caps:
            reused_caps_ids[plane["name"]] = []
        else:
            reused_caps_ids[plane["name"]] = [
                triangle for index, triangle in enumerate(remaining_ids)
                if index in remaining_candidates
            ]
        remaining_ids = [
            triangle for index, triangle in enumerate(remaining_ids)
            if index not in remaining_candidates
        ]

    if not remaining_ids:
        raise StlGeometryError("cutting planes removed all side-wall triangles")

    side_ids: list[tuple[int, int, int]] = []
    removed_degenerate = 0
    for ids in remaining_ids:
        if len(set(ids)) != 3:
            removed_degenerate += 1
            continue
        a, b, c = (indexed_source.registry.point(vertex_id) for vertex_id in ids)
        if _norm(_cross(_sub(b, a), _sub(c, a))) <= tolerance * tolerance:
            removed_degenerate += 1
            continue
        side_ids.append(ids)
    if not side_ids:
        raise StlGeometryError("multi-plane cutting produced no non-degenerate side surface")

    edge_counts = Counter()
    for ids in side_ids:
        for index in range(3):
            edge_counts[tuple(sorted((ids[index], ids[(index + 1) % 3])))] += 1
    edges_by_plane = {plane["name"]: [] for plane in normalized}
    for edge, count in edge_counts.items():
        if count == 2:
            continue
        if count != 1:
            raise StlGeometryError("multi-plane cut contains a non-manifold edge")
        first, second = (indexed_source.registry.point(vertex_id) for vertex_id in edge)
        matches = [
            plane for plane in normalized
            if all(abs(_plane_distance(point, plane["point"], plane["normal"]))
                   <= 2.0 * tolerance for point in (first, second))
        ]
        if len(matches) != 1:
            raise StlGeometryError(
                "multi-plane cut has an open edge that is not on exactly one unique cutting plane"
            )
        edges_by_plane[matches[0]["name"]].append(edge)

    caps_ids: dict[str, list[tuple[int, int, int]]] = {}
    caps: dict[str, list[Triangle]] = {}
    boundary_loops: dict[str, list[Point]] = {}
    boundary_vertex_ids: dict[str, list[int]] = {}
    boundary_edge_ids: dict[str, list[int]] = {}
    boundary_vertex_provenance: dict[str, list[dict]] = {}
    plane_reports = {}
    for plane in normalized:
        name = plane["name"]
        loop_ids = (
            _extract_cap_loop_ids(reused_caps_ids[name], name)
            if reused_caps_ids[name]
            else _extract_loop_ids(edges_by_plane[name], name)
        )
        normal = plane["normal"]
        outward = tuple(-value for value in normal) if plane["keep_positive"] else normal
        cap_ids = reused_caps_ids[name] or (
            _triangulate_cap_ids(
                loop_ids, indexed_source, normal, outward, tolerance
            ) if generate_caps else []
        )
        caps_ids[name] = cap_ids
        caps[name] = [
            tuple(indexed_source.registry.point(vertex_id) for vertex_id in ids)
            for ids in cap_ids
        ]
        boundary_loops[name] = [
            indexed_source.registry.point(vertex_id) for vertex_id in loop_ids
        ]
        boundary_vertex_ids[name] = list(loop_ids)
        boundary_edge_ids[name] = [
            indexed_source.edge_id(loop_ids[index], loop_ids[(index + 1) % len(loop_ids)])
            for index in range(len(loop_ids))
        ]
        boundary_vertex_provenance[name] = [
            _trace_vertex_provenance(indexed_source, vertex_id)
            for vertex_id in loop_ids
        ]
        plane_reports[name] = {
            "point": list(plane["point"]),
            "normal": list(normal),
            "keep_positive": plane["keep_positive"],
            "loop_vertex_count": len(loop_ids),
            "cap_triangle_count": len(cap_ids),
            "cap_reused": bool(reused_caps_ids[name]),
            "cap_generated": bool(cap_ids and not reused_caps_ids[name]),
            "cap_omitted": not bool(cap_ids),
        }

    closed_ids = [*side_ids, *(triangle for cap in caps_ids.values() for triangle in cap)]
    is_closed = all(caps_ids.values())
    if is_closed:
        _validate_indexed_shell(indexed_source, tolerance, closed_ids)

    side_triangles = [
        tuple(indexed_source.registry.point(vertex_id) for vertex_id in ids)
        for ids in side_ids
    ]
    closed_triangles = [
        tuple(indexed_source.registry.point(vertex_id) for vertex_id in ids)
        for ids in closed_ids
    ]
    used_side_vertices = {vertex_id for ids in side_ids for vertex_id in ids}

    # Export only original indexed edges actually referenced by boundary
    # provenance. Generated edges remain distinguishable by source_edge_id=None.
    referenced_source_edge_ids: set[int] = set()
    def collect_source_edges(vertex_record: dict) -> None:
        for provenance in vertex_record.get("origins", []):
            if provenance.get("kind") == "edge_plane_intersection":
                source_edge_id = provenance.get("source_edge_id")
                if source_edge_id is not None:
                    referenced_source_edge_ids.add(source_edge_id)
            for parent in provenance.get("parents", []):
                collect_source_edges(parent)
    for records in boundary_vertex_provenance.values():
        for vertex_record in records:
            collect_source_edges(vertex_record)
    source_edge_records = [
        {"edge_id": edge_id, "vertex_ids": list(indexed_source.edge_vertices[edge_id])}
        for edge_id in sorted(referenced_source_edge_ids)
    ]
    return {
        "source_edge_count": indexed_source.source_edge_count,
        "source_edge_records": source_edge_records,
        "side_triangles": side_triangles,
        "cap_triangles": caps,
        "boundary_loops": boundary_loops,
        "boundary_vertex_ids": boundary_vertex_ids,
        "boundary_edge_ids": boundary_edge_ids,
        "boundary_vertex_provenance": boundary_vertex_provenance,
        "side_triangle_vertex_ids": side_ids,
        "cap_triangle_vertex_ids": caps_ids,
        "closed_triangles": closed_triangles,
        "closed_surface_is_closed": bool(is_closed),
        "open_boundary_edge_count": (
            0 if is_closed else sum(
                len(edges_by_plane[name]) for name, cap in caps_ids.items() if not cap
            )
        ),
        "source_triangle_count": len(source),
        "side_triangle_count": len(side_ids),
        "removed_degenerate_triangle_count": removed_degenerate,
        "welded_vertex_count": len(used_side_vertices),
        "source_vertex_policy": source_vertex_policy,
        "planes": plane_reports,
    }


def cut_closed_surface_by_plane(
    triangles: Iterable[Triangle],
    plane: dict,
    tolerance: float = 1.0e-8,
    generate_caps: bool = True,
    force_regenerate_coincident_caps: bool = False,
    source_vertex_policy: str = "preserve",
) -> dict:
    """Cut one closed shell with exactly one named plane and reconstruct its cap.

    This is the single-port diagnostic API. It shares the same clipping,
    coincident-cap handling, loop extraction and topology validation as the
    multi-plane API; only the number of supplied planes differs.
    """
    return _cut_closed_surface(
        triangles,
        [plane],
        tolerance=tolerance,
        generate_caps=generate_caps,
        force_regenerate_coincident_caps=force_regenerate_coincident_caps,
        minimum_plane_count=1,
        source_vertex_policy=source_vertex_policy,
    )


def cut_closed_surface_by_planes(
    triangles: Iterable[Triangle],
    planes: list[dict],
    tolerance: float = 1.0e-8,
    generate_caps: bool = True,
    force_regenerate_coincident_caps: bool = False,
    source_vertex_policy: str = "preserve",
) -> dict:
    """Clip one closed shell by two or more named planes and cap each port.

    The multi-plane contract is intentionally retained. Single-plane
    diagnostics should use :func:`cut_closed_surface_by_plane`.
    """
    return _cut_closed_surface(
        triangles,
        planes,
        tolerance=tolerance,
        generate_caps=generate_caps,
        force_regenerate_coincident_caps=force_regenerate_coincident_caps,
        minimum_plane_count=2,
        source_vertex_policy=source_vertex_policy,
    )
