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


def _clip_polygon(polygon: list[Point], origin: Point, normal: Point,
                  keep_positive: bool, tolerance: float) -> list[Point]:
    if not polygon:
        return []
    def signed(point):
        return _plane_distance(point, origin, normal)
    def inside(distance):
        return distance >= -tolerance if keep_positive else distance <= tolerance

    result = []
    previous = polygon[-1]
    previous_distance = signed(previous)
    previous_inside = inside(previous_distance)
    for current in polygon:
        current_distance = signed(current)
        current_inside = inside(current_distance)
        if current_inside != previous_inside:
            denominator = previous_distance - current_distance
            if abs(denominator) <= 1.0e-30:
                raise StlGeometryError("unstable triangle-plane intersection")
            fraction = previous_distance / denominator
            intersection = tuple(
                previous[axis] + fraction*(current[axis]-previous[axis])
                for axis in range(3)
            )
            result.append(_project(intersection, origin, normal))
        if current_inside:
            result.append(
                _project(current, origin, normal)
                if abs(current_distance) <= tolerance else current
            )
        previous, previous_distance, previous_inside = (
            current, current_distance, current_inside
        )
    return _clean(result, tolerance)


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
        raise StlGeometryError(
            f"{label} coplanar triangles do not form a complete reusable cap"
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


def _orient2(a, b, c):
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])


def _triangulate_cap(loop: list[Point], plane_normal: Point,
                     outward_normal: Point, tolerance: float) -> list[Triangle]:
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
    triangles = []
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
            triangles.append((loop[previous],loop[current],loop[following]))
            del remaining[position]
            found = True
            break
        if not found:
            raise StlGeometryError("cut boundary could not be triangulated as a simple planar polygon")
    triangles.append(tuple(loop[index] for index in remaining))
    oriented = []
    for a, b, c in triangles:
        if _dot(_cross(_sub(b,a),_sub(c,a)),outward_normal) < 0:
            b, c = c, b
        oriented.append((a,b,c))
    return oriented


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
) -> dict:
    """Clip a closed STL shell between two planes and generate its end caps.

    Retained half-spaces are explicit for each plane. Exactly one simple loop
    per plane is supported. No geometry manifest or analytic primitive is read.
    """
    source = list(triangles)
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise StlGeometryError("tolerance must be positive and finite")
    if any(not math.isfinite(value) for point in (inlet_point,outlet_point) for value in point):
        raise StlGeometryError("cut plane points must contain finite coordinates")
    inlet_normal = _unit(inlet_normal, "inlet normal")
    outlet_normal = _unit(outlet_normal, "outlet normal")
    _validate_shell(source, tolerance)

    clipped = []
    for triangle in source:
        polygon = _clip_polygon(
            list(triangle), inlet_point, inlet_normal, inlet_keep_positive, tolerance
        )
        polygon = _clip_polygon(
            polygon, outlet_point, outlet_normal, outlet_keep_positive, tolerance
        )
        polygon = _clean(polygon, tolerance)
        for index in range(1, len(polygon)-1):
            candidate = (polygon[0], polygon[index], polygon[index+1])
            if _norm(_cross(_sub(candidate[1],candidate[0]),
                            _sub(candidate[2],candidate[0]))) > tolerance*tolerance:
                clipped.append(candidate)
    if not clipped:
        raise StlGeometryError("cutting planes removed the complete STL surface")

    inlet_outward = (
        tuple(-value for value in inlet_normal)
        if inlet_keep_positive else inlet_normal
    )
    outlet_outward = (
        tuple(-value for value in outlet_normal)
        if outlet_keep_positive else outlet_normal
    )

    # Reuse a complete, correctly oriented source cap when a requested cut
    # plane coincides with it. This is a geometric reuse only: the source STL
    # remains untouched, and the resulting cap is classified by the configured
    # cut role (inflow/outflow), not by any inferred source-boundary identity.
    # The cut plane is never moved to a nearby port-definition coordinate.
    inlet_cap_indices = _find_existing_cap(
        clipped, inlet_point, inlet_normal, inlet_outward, tolerance, "inlet"
    )
    remaining_after_inlet = [
        triangle for index, triangle in enumerate(clipped)
        if index not in inlet_cap_indices
    ]
    outlet_cap_indices_local = _find_existing_cap(
        remaining_after_inlet, outlet_point, outlet_normal, outlet_outward,
        tolerance, "outlet"
    )
    inlet_existing = [
        triangle for index, triangle in enumerate(clipped)
        if index in inlet_cap_indices
    ]
    outlet_existing = [
        triangle for index, triangle in enumerate(remaining_after_inlet)
        if index in outlet_cap_indices_local
    ]
    clipped = [
        triangle for index, triangle in enumerate(remaining_after_inlet)
        if index not in outlet_cap_indices_local
    ]

    # Weld the retained wall and reused caps together so their shared perimeter
    # coordinates are canonical and cannot become tiny cracks in Gmsh.
    side_count = len(clipped)
    inlet_existing_count = len(inlet_existing)
    outlet_existing_count = len(outlet_existing)
    all_triangles = [*clipped, *inlet_existing, *outlet_existing]
    raw = [point for triangle in all_triangles for point in triangle]
    points, triangle_ids = _weld_vertices(raw, tolerance)
    canonical_groups = [[], [], []]
    canonical_ids = [[], [], []]
    removed_degenerate = 0
    for triangle_index, ids in enumerate(triangle_ids):
        group_index = (
            0 if triangle_index < side_count else
            1 if triangle_index < side_count + inlet_existing_count else 2
        )
        if len(set(ids)) != 3:
            if group_index == 0:
                removed_degenerate += 1
            continue
        triangle = tuple(points[index] for index in ids)
        if _norm(_cross(_sub(triangle[1], triangle[0]),
                        _sub(triangle[2], triangle[0]))) <= tolerance*tolerance:
            if group_index == 0:
                removed_degenerate += 1
            continue
        canonical_groups[group_index].append(triangle)
        canonical_ids[group_index].append(ids)
    canonical_triangles = canonical_groups[0]
    if not canonical_triangles:
        raise StlGeometryError("cutting produced no non-degenerate side surface triangles")
    clipped = canonical_triangles
    inlet_existing = canonical_groups[1]
    outlet_existing = canonical_groups[2]

    edge_counts = Counter()
    for ids in canonical_ids[0]:
        for index in range(3):
            edge_counts[tuple(sorted((ids[index],ids[(index+1)%3])))] += 1
    inlet_edges, outlet_edges = [], []
    for edge, count in edge_counts.items():
        if count == 2:
            continue
        if count != 1:
            raise StlGeometryError("clipped STL contains a non-manifold edge")
        a, b = (points[index] for index in edge)
        on_inlet = all(abs(_plane_distance(p,inlet_point,inlet_normal)) <= 2*tolerance for p in (a,b))
        on_outlet = all(abs(_plane_distance(p,outlet_point,outlet_normal)) <= 2*tolerance for p in (a,b))
        if on_inlet and not on_outlet:
            inlet_edges.append(edge)
        elif on_outlet and not on_inlet:
            outlet_edges.append(edge)
        else:
            raise StlGeometryError("clipped STL has an unexpected open edge away from a unique cutting plane")

    inlet_loop = _extract_loop(inlet_edges, points, "inlet")
    outlet_loop = _extract_loop(outlet_edges, points, "outlet")
    inlet_cap = inlet_existing or (
        _triangulate_cap(inlet_loop, inlet_normal, inlet_outward, tolerance)
        if generate_caps else []
    )
    outlet_cap = outlet_existing or (
        _triangulate_cap(outlet_loop, outlet_normal, outlet_outward, tolerance)
        if generate_caps else []
    )
    closed = [*clipped, *inlet_cap, *outlet_cap]
    is_closed = bool(inlet_cap and outlet_cap)
    if is_closed:
        _validate_shell(closed, tolerance)
    return {
        "side_triangles": clipped,
        "inlet_loop": inlet_loop,
        "outlet_loop": outlet_loop,
        "inlet_cap_triangles": inlet_cap,
        "outlet_cap_triangles": outlet_cap,
        "closed_triangles": closed,
        "closed_surface_is_closed": is_closed,
        "open_boundary_edge_count": (0 if is_closed else (0 if inlet_cap else len(inlet_edges)) + (0 if outlet_cap else len(outlet_edges))),
        "inlet_cap_generated": bool(inlet_cap and not inlet_existing),
        "outlet_cap_generated": bool(outlet_cap and not outlet_existing),
        "source_triangle_count": len(source),
        "side_triangle_count": len(clipped),
        "removed_degenerate_triangle_count": removed_degenerate,
        "welded_vertex_count": len(points),
        "inlet_loop_vertex_count": len(inlet_loop),
        "outlet_loop_vertex_count": len(outlet_loop),
        "inlet_cap_triangle_count": len(inlet_cap),
        "outlet_cap_triangle_count": len(outlet_cap),
        "inlet_cap_reused": bool(inlet_existing),
        "outlet_cap_reused": bool(outlet_existing),
    }


def cut_closed_surface_by_planes(
    triangles: Iterable[Triangle],
    planes: list[dict],
    tolerance: float = 1.0e-8,
    generate_caps: bool = True,
) -> dict:
    """Clip one closed shell by any number of named planes and cap each port.

    The operation is geometry-agnostic: each plane supplies only a stable name,
    point, normal and retained half-space. All cap loops are extracted from the
    clipped shell and validated independently before the complete shell is
    accepted. Plane intersections at shared cut edges are rejected explicitly.
    """
    source = list(triangles)
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise StlGeometryError("tolerance must be positive and finite")
    if not isinstance(planes, list) or len(planes) < 2:
        raise StlGeometryError("generic multi-plane cutting requires at least two planes")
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
    _validate_shell(source, tolerance)

    clipped = []
    for triangle in source:
        polygon = list(triangle)
        for plane in normalized:
            polygon = _clip_polygon(
                polygon, plane["point"], plane["normal"],
                plane["keep_positive"], tolerance,
            )
            if not polygon:
                break
        polygon = _clean(polygon, tolerance)
        for index in range(1, len(polygon) - 1):
            candidate = (polygon[0], polygon[index], polygon[index + 1])
            if _norm(_cross(_sub(candidate[1], candidate[0]),
                            _sub(candidate[2], candidate[0]))) > tolerance * tolerance:
                clipped.append(candidate)
    if not clipped:
        raise StlGeometryError("cutting planes removed the complete STL surface")

    # Preserve a complete source cap if a requested plane coincides with it.
    # Previously extracted caps are removed before checking the next plane.
    remaining = list(clipped)
    reused_caps = {}
    for plane in normalized:
        normal = plane["normal"]
        outward = tuple(-value for value in normal) if plane["keep_positive"] else normal
        # Previously accepted caps remain part of the retained shell boundary.
        # A later coplanar cap can share perimeter edges with those caps (for
        # example, a side face meeting both terminal end caps). Validate against
        # that complete retained surface, but remove candidates only from the
        # still-unassigned triangles.
        retained_surface = [
            *remaining,
            *(triangle for cap in reused_caps.values() for triangle in cap),
        ]
        candidates = _find_existing_cap(
            retained_surface, plane["point"], normal, outward, tolerance, plane["name"]
        )
        remaining_candidates = {
            index for index in candidates if index < len(remaining)
        }
        reused_caps[plane["name"]] = [
            triangle for index, triangle in enumerate(remaining)
            if index in remaining_candidates
        ]
        remaining = [
            triangle for index, triangle in enumerate(remaining)
            if index not in remaining_candidates
        ]

    if not remaining:
        raise StlGeometryError("cutting planes removed all side-wall triangles")
    raw = [point for triangle in remaining for point in triangle]
    points, triangle_ids = _weld_vertices(raw, tolerance)
    side_triangles = []
    side_ids = []
    removed_degenerate = 0
    for triangle, ids in zip(remaining, triangle_ids):
        if len(set(ids)) != 3:
            removed_degenerate += 1
            continue
        canonical = tuple(points[index] for index in ids)
        if _norm(_cross(_sub(canonical[1], canonical[0]),
                        _sub(canonical[2], canonical[0]))) <= tolerance * tolerance:
            removed_degenerate += 1
            continue
        side_triangles.append(canonical)
        side_ids.append(ids)
    if not side_triangles:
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
        a, b = (points[index] for index in edge)
        matches = [
            plane for plane in normalized
            if all(abs(_plane_distance(point, plane["point"], plane["normal"]))
                   <= 2.0 * tolerance for point in (a, b))
        ]
        if len(matches) != 1:
            raise StlGeometryError(
                "multi-plane cut has an open edge that is not on exactly one unique cutting plane"
            )
        edges_by_plane[matches[0]["name"]].append(edge)

    caps = {}
    plane_reports = {}
    for plane in normalized:
        name = plane["name"]
        loop = (
            _extract_cap_loop(reused_caps[name], tolerance, name)
            if reused_caps[name]
            else _extract_loop(edges_by_plane[name], points, name)
        )
        normal = plane["normal"]
        outward = tuple(-value for value in normal) if plane["keep_positive"] else normal
        cap = reused_caps[name] or (
            _triangulate_cap(loop, normal, outward, tolerance) if generate_caps else []
        )
        caps[name] = cap
        plane_reports[name] = {
            "point": list(plane["point"]),
            "normal": list(normal),
            "keep_positive": plane["keep_positive"],
            "loop_vertex_count": len(loop),
            "cap_triangle_count": len(cap),
            "cap_reused": bool(reused_caps[name]),
            "cap_generated": bool(cap and not reused_caps[name]),
            "cap_omitted": not bool(cap),
        }

    closed = [*side_triangles, *(triangle for cap in caps.values() for triangle in cap)]
    is_closed = all(caps.values())
    if is_closed:
        _validate_shell(closed, tolerance)
    return {
        "side_triangles": side_triangles,
        "cap_triangles": caps,
        "closed_triangles": closed,
        "closed_surface_is_closed": bool(is_closed),
        "open_boundary_edge_count": (
            0 if is_closed else sum(len(edges_by_plane[name]) for name, cap in caps.items() if not cap)
        ),
        "source_triangle_count": len(source),
        "side_triangle_count": len(side_triangles),
        "removed_degenerate_triangle_count": removed_degenerate,
        "welded_vertex_count": len(points),
        "planes": plane_reports,
    }
