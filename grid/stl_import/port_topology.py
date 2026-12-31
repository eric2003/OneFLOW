"""Tolerance-aware comparison of source and regenerated STL port boundaries.

The comparison is diagnostic only: coordinates and triangles are never modified.
A regenerated boundary may subdivide source edges, but it must preserve every
source feature vertex and remain on the original piecewise-linear perimeter.
"""
from __future__ import annotations

import math
from collections import Counter, defaultdict
from typing import Iterable

from grid.stl_import.reader import Point, Triangle


def _distance_to_segment(point: Point, start: Point, end: Point) -> tuple[float, float]:
    direction = tuple(end[i] - start[i] for i in range(3))
    length_squared = sum(value * value for value in direction)
    if length_squared == 0.0:
        return math.dist(point, start), 0.0
    parameter = sum((point[i] - start[i]) * direction[i] for i in range(3)) / length_squared
    clamped = min(1.0, max(0.0, parameter))
    projection = tuple(start[i] + clamped * direction[i] for i in range(3))
    return math.dist(point, projection), parameter


def _boundary_graph(
    triangles: list[Triangle], tolerance: float
) -> tuple[list[Point], set[tuple[int, int]]]:
    """Build a boundary graph while merging coordinate duplicates within tolerance."""
    raw_points: list[Point] = []
    raw_triangles: list[tuple[int, int, int]] = []
    point_index: dict[Point, int] = {}
    for triangle in triangles:
        ids = []
        for raw in triangle:
            point = tuple(float(value) for value in raw)
            if point not in point_index:
                point_index[point] = len(raw_points)
                raw_points.append(point)
            ids.append(point_index[point])
        if len(set(ids)) != 3:
            raise ValueError("port patch contains a degenerate triangle")
        raw_triangles.append(tuple(ids))

    # Spatial buckets keep tolerance welding local rather than quadratic over
    # the entire STL. This only canonicalizes the diagnostic graph; no mesh is
    # changed or written.
    parent = list(range(len(raw_points)))

    def find(value: int) -> int:
        while parent[value] != value:
            parent[value] = parent[parent[value]]
            value = parent[value]
        return value

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    buckets: dict[tuple[int, int, int], list[int]] = defaultdict(list)
    inv = 1.0 / tolerance
    for index, point in enumerate(raw_points):
        key = tuple(math.floor(value * inv) for value in point)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    neighbor = (key[0] + dx, key[1] + dy, key[2] + dz)
                    for other in buckets.get(neighbor, ()):
                        if math.dist(point, raw_points[other]) <= tolerance:
                            union(index, other)
        buckets[key].append(index)

    canonical_points: list[Point] = []
    root_to_id: dict[int, int] = {}
    for index, point in enumerate(raw_points):
        root = find(index)
        if root not in root_to_id:
            root_to_id[root] = len(canonical_points)
            canonical_points.append(point)
    raw_to_canonical = [root_to_id[find(index)] for index in range(len(raw_points))]

    edge_uses: Counter[tuple[int, int]] = Counter()
    for triangle in raw_triangles:
        ids = tuple(raw_to_canonical[index] for index in triangle)
        if len(set(ids)) != 3:
            raise ValueError("port patch contains a degenerate triangle after tolerance canonicalization")
        for index in range(3):
            edge = tuple(sorted((ids[index], ids[(index + 1) % 3])))
            edge_uses[edge] += 1
    if any(count > 2 for count in edge_uses.values()):
        raise ValueError("port patch contains a non-manifold edge")
    boundary = {edge for edge, count in edge_uses.items() if count == 1}
    if not boundary:
        raise ValueError("port patch has no boundary edges")
    degree = Counter(vertex for edge in boundary for vertex in edge)
    if any(value != 2 for value in degree.values()):
        raise ValueError("port boundary is open, branched, or self-touching")
    if len(degree) != len(boundary):
        raise ValueError("port boundary does not form one simple loop")
    return canonical_points, boundary



def validate_cut_boundary_provenance(
    boundary_vertices: list[dict], *, plane_name: str,
    plane_point: Point, plane_normal: Point, tolerance: float,
    source_edge_records: list[dict] | None = None,
    source_edge_count: int | None = None,
) -> dict:
    """Validate cut-plane lineage against the original indexed STL edge table."""
    errors: list[str] = []
    if not isinstance(boundary_vertices, list) or not boundary_vertices:
        return {
            "schema": "oneflow.cut-boundary-provenance-validation",
            "version": 2,
            "validation_mode": "source_edge_intersection_provenance",
            "passed": False,
            "boundary_vertex_count": 0,
            "errors": ["boundary vertex provenance is missing or empty"],
        }
    if len(plane_point) != 3 or len(plane_normal) != 3:
        raise ValueError("cut plane point and normal must each contain three coordinates")
    length = math.sqrt(sum(float(value) ** 2 for value in plane_normal))
    if not math.isfinite(length) or length <= 0 or not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("cut plane normal and tolerance must be finite and positive")
    normal = tuple(float(value) / length for value in plane_normal)
    origin = tuple(float(value) for value in plane_point)

    if not isinstance(source_edge_count, int) or source_edge_count < 0:
        errors.append("source edge count is missing or invalid")
        source_edge_count = 0
    edge_table: dict[int, tuple[int, int]] = {}
    if not isinstance(source_edge_records, list):
        errors.append("referenced source edge records are missing")
    else:
        for index, record in enumerate(source_edge_records):
            if not isinstance(record, dict):
                errors.append(f"source edge record {index} is malformed")
                continue
            edge_id = record.get("edge_id")
            endpoints = record.get("vertex_ids")
            if not isinstance(edge_id, int) or edge_id < 0 or edge_id >= source_edge_count:
                errors.append(f"source edge record {index} has an out-of-range edge ID")
                continue
            if (not isinstance(endpoints, list) or len(endpoints) != 2
                    or any(not isinstance(value, int) or value < 0 for value in endpoints)
                    or endpoints[0] == endpoints[1]):
                errors.append(f"source edge {edge_id} has invalid endpoint vertex IDs")
                continue
            if edge_id in edge_table:
                errors.append(f"duplicate source edge record {edge_id}")
                continue
            edge_table[edge_id] = tuple(sorted(endpoints))

    ids: set[int] = set()
    roots: Counter = Counter()
    kinds: Counter = Counter()

    def visit(node, label, represented_point=None):
        if not isinstance(node, dict):
            errors.append(f"{label}: malformed provenance node")
            return
        if "kind" not in node and isinstance(node.get("origins"), list):
            point = node.get("point")
            parent_point = None
            if (isinstance(point, list) and len(point) == 3
                    and all(isinstance(value, (int, float)) and math.isfinite(float(value)) for value in point)):
                parent_point = tuple(float(value) for value in point)
            else:
                errors.append(f"{label}: parent vertex has no valid three-dimensional coordinate")
            for provenance_origin in node["origins"]:
                visit(provenance_origin, label, parent_point)
            return

        kind = node.get("kind")
        if kind not in {"source_vertex", "edge_plane_intersection", "plane_projection"}:
            errors.append(f"{label}: unsupported provenance kind {kind!r}")
            return
        kinds[kind] += 1
        if kind == "source_vertex":
            occurrence = node.get("source_occurrence")
            if not isinstance(occurrence, list) or len(occurrence) != 2 or any(
                not isinstance(value, int) or value < 0 for value in occurrence
            ):
                errors.append(f"{label}: source vertex has no valid source occurrence")
            return
        if node.get("plane_name") != plane_name:
            errors.append(f"{label}: {kind} belongs to plane {node.get('plane_name')!r}, not {plane_name!r}")

        parents = node.get("parents", [])
        if kind == "edge_plane_intersection":
            edge_id = node.get("intersected_edge_id")
            source_edge_id = node.get("source_edge_id")
            if not isinstance(edge_id, int) or edge_id < 0:
                errors.append(f"{label}: edge intersection has no valid indexed edge ID")
            if not isinstance(parents, list) or len(parents) != 2:
                errors.append(f"{label}: edge intersection must have two endpoint parents")
                return

            parent_points = []
            parent_ids = []
            for parent in parents:
                if not isinstance(parent, dict):
                    errors.append(f"{label}: edge intersection parent is malformed")
                    continue
                parent_id = parent.get("vertex_id")
                if not isinstance(parent_id, int) or parent_id < 0:
                    errors.append(f"{label}: edge intersection parent has no valid vertex ID")
                else:
                    parent_ids.append(parent_id)
                point = parent.get("point")
                if (not isinstance(point, list) or len(point) != 3
                        or any(not isinstance(value, (int, float)) or not math.isfinite(float(value)) for value in point)):
                    errors.append(f"{label}: edge intersection parent has no valid three-dimensional coordinate")
                    continue
                parent_points.append(tuple(float(value) for value in point))

            if source_edge_id is not None:
                if not isinstance(source_edge_id, int) or source_edge_id < 0 or source_edge_id != edge_id:
                    errors.append(f"{label}: source edge ID does not match its indexed edge")
                elif source_edge_id >= source_edge_count:
                    errors.append(f"{label}: source edge ID is outside the original source edge table")
                else:
                    recorded = edge_table.get(source_edge_id)
                    if recorded is None:
                        errors.append(f"{label}: source edge record {source_edge_id} is missing")
                    elif len(parent_ids) == 2 and tuple(sorted(parent_ids)) != recorded:
                        errors.append(f"{label}: parent vertex IDs do not match source edge {source_edge_id}")
            elif isinstance(edge_id, int) and edge_id < source_edge_count:
                errors.append(f"{label}: original source edge {edge_id} is incorrectly marked as generated")

            if len(parent_points) == 2:
                first, second = parent_points
                edge_length = math.dist(first, second)
                if edge_length <= tolerance:
                    errors.append(f"{label}: edge intersection parents do not define a nonzero edge")
                elif represented_point is not None:
                    direction = tuple(second[axis] - first[axis] for axis in range(3))
                    length2 = sum(value * value for value in direction)
                    parameter = sum((represented_point[axis] - first[axis]) * direction[axis] for axis in range(3)) / length2
                    projection = tuple(first[axis] + parameter * direction[axis] for axis in range(3))
                    if (parameter < -tolerance / edge_length or parameter > 1.0 + tolerance / edge_length
                            or math.dist(represented_point, projection) > 2 * tolerance):
                        errors.append(f"{label}: intersection point is not on its recorded parent edge")
                    plane_distance = abs(sum((represented_point[axis] - origin[axis]) * normal[axis] for axis in range(3)))
                    if plane_distance > 2 * tolerance:
                        errors.append(f"{label}: intersection point is not on its recorded cut plane")
            for parent in parents:
                visit(parent, label)
            return

        if parents and not isinstance(parents, list):
            errors.append(f"{label}: {kind} parents are malformed")
            return
        for parent in parents:
            visit(parent, label)

    for index, vertex in enumerate(boundary_vertices):
        label = f"boundary vertex {index}"
        if not isinstance(vertex, dict):
            errors.append(f"{label}: malformed vertex record")
            continue
        vertex_id = vertex.get("vertex_id")
        point = vertex.get("point")
        origins = vertex.get("origins")
        if not isinstance(vertex_id, int) or vertex_id < 0:
            errors.append(f"{label}: missing indexed vertex ID")
        elif vertex_id in ids:
            errors.append(f"{label}: duplicate indexed vertex ID {vertex_id}")
        else:
            ids.add(vertex_id)
        valid_point = (
            isinstance(point, list) and len(point) == 3
            and all(isinstance(value, (int, float)) and math.isfinite(float(value)) for value in point)
        )
        if not valid_point:
            errors.append(f"{label}: missing valid three-dimensional coordinate")
        else:
            distance = abs(sum((float(point[axis]) - origin[axis]) * normal[axis] for axis in range(3)))
            if distance > 2 * tolerance:
                errors.append(f"{label}: distance to {plane_name} is {distance:.12g}, above {2*tolerance:.12g}")
        if not isinstance(origins, list) or not origins:
            errors.append(f"{label}: no geometric provenance was recorded")
            continue
        for node in origins:
            if isinstance(node, dict):
                roots[str(node.get("kind"))] += 1
            visit(node, label, tuple(float(value) for value in point) if valid_point else None)

    return {
        "schema": "oneflow.cut-boundary-provenance-validation",
        "version": 2,
        "validation_mode": "source_edge_intersection_provenance",
        "plane_name": plane_name,
        "boundary_vertex_count": len(boundary_vertices),
        "unique_boundary_vertex_count": len(ids),
        "source_edge_count": source_edge_count,
        "referenced_source_edge_count": len(edge_table),
        "root_provenance_kind_counts": dict(sorted(roots.items())),
        "recursive_provenance_kind_counts": dict(sorted(kinds.items())),
        "passed": not errors and len(ids) == len(boundary_vertices),
        "errors": errors,
        "tolerance": tolerance,
    }


def compare_port_boundary_topology(
    source_triangles: Iterable[Triangle],
    cut_triangles: Iterable[Triangle],
    *,
    expected_vertex_count: int = 16,
    relative_tolerance: float = 2.0e-5,
    absolute_tolerance: float = 1.0e-9,
) -> dict:
    """Require the regenerated boundary to retain exactly the source vertices and edges."""
    source = list(source_triangles)
    cut = list(cut_triangles)
    if not source or not cut:
        raise ValueError("source and cut port patches must both contain triangles")

    # Derive a characteristic length from the combined geometry. The
    # tolerance is capped relative to the shortest source perimeter edge so
    # distinct source vertices cannot be silently welded together.
    raw = [tuple(float(v) for v in point) for tri in (*source, *cut) for point in tri]
    lower = tuple(min(point[i] for point in raw) for i in range(3))
    upper = tuple(max(point[i] for point in raw) for i in range(3))
    scale = math.dist(lower, upper)
    provisional_tolerance = max(absolute_tolerance, scale * relative_tolerance)

    source_points, source_edges = _boundary_graph(source, provisional_tolerance)
    source_boundary_ids = sorted({v for edge in source_edges for v in edge})
    source_lengths = [
        math.dist(source_points[a], source_points[b]) for a, b in source_edges
    ]
    minimum_source_edge = min(source_lengths)
    tolerance = min(provisional_tolerance, minimum_source_edge * 0.1)
    if tolerance < provisional_tolerance:
        # Rebuild at the capped tolerance; never use a tolerance large enough
        # to merge two distinct endpoints of a source perimeter edge.
        source_points, source_edges = _boundary_graph(source, tolerance)
        source_boundary_ids = sorted({v for edge in source_edges for v in edge})

    cut_points, cut_edges = _boundary_graph(cut, tolerance)
    cut_boundary_ids = sorted({v for edge in cut_edges for v in edge})

    # Each source boundary edge is a reference geometric segment. This model
    # deliberately treats each source boundary vertex as a feature vertex;
    # it does not simplify or infer corners from a tessellated curve.
    source_segments = [
        (edge[0], edge[1], source_points[edge[0]], source_points[edge[1]])
        for edge in sorted(source_edges)
    ]

    point_segment_matches: dict[int, list[int]] = {}
    unmatched_points = []
    for cut_id in cut_boundary_ids:
        point = cut_points[cut_id]
        matches = []
        best_distance = math.inf
        for segment_index, (_, _, start, end) in enumerate(source_segments):
            distance, parameter = _distance_to_segment(point, start, end)
            best_distance = min(best_distance, distance)
            if distance <= tolerance and -tolerance <= parameter * math.dist(start, end) <= math.dist(start, end) + tolerance:
                matches.append(segment_index)
        point_segment_matches[cut_id] = matches
        if not matches:
            unmatched_points.append({
                "cut_vertex_id": cut_id,
                "xyz": list(point),
                "nearest_source_segment_distance": best_distance,
            })

    # Match each source boundary vertex to a distinct cut boundary vertex.
    # Any remaining cut vertex is an addition and is rejected, even when it
    # lies exactly on an original segment (that is an edge subdivision, not
    # preservation of the original 16-vertex boundary mesh).
    preserved_features = []
    missing_features = []
    matched_cut_ids: set[int] = set()
    for source_id in source_boundary_ids:
        source_point = source_points[source_id]
        candidates = sorted(
            (math.dist(source_point, cut_points[cut_id]), cut_id)
            for cut_id in cut_boundary_ids
            if cut_id not in matched_cut_ids
        )
        if candidates:
            distance, nearest_id = candidates[0]
        else:
            distance, nearest_id = math.inf, None
        record = {
            "source_vertex_id": source_id,
            "xyz": list(source_point),
            "nearest_cut_vertex_id": nearest_id,
            "distance": distance,
        }
        if distance <= tolerance:
            preserved_features.append(record)
            matched_cut_ids.add(nearest_id)
        else:
            missing_features.append(record)

    additional_boundary_vertices = []
    edge_subdivision_vertices = []
    off_perimeter_vertices = []
    for cut_id in cut_boundary_ids:
        if cut_id in matched_cut_ids:
            continue
        point = cut_points[cut_id]
        nearest_segment_index = min(
            range(len(source_segments)),
            key=lambda index: _distance_to_segment(
                point, source_segments[index][2], source_segments[index][3]
            )[0],
        )
        _, _, start, end = source_segments[nearest_segment_index]
        distance, parameter = _distance_to_segment(point, start, end)
        segment_length = math.dist(start, end)
        record = {
            "cut_vertex_id": cut_id,
            "xyz": list(point),
            "nearest_source_edge": [list(start), list(end)],
            "distance_to_source_edge": distance,
            "projected_position": parameter,
        }
        additional_boundary_vertices.append(record)
        if distance <= tolerance and tolerance / segment_length < parameter < 1.0 - tolerance / segment_length:
            edge_subdivision_vertices.append(record)
        else:
            off_perimeter_vertices.append(record)

    unexplained_edges = []
    split_counts = Counter()
    for a, b in cut_edges:
        common_segments = set(point_segment_matches[a]) & set(point_segment_matches[b])
        valid_segments = []
        for segment_index in common_segments:
            _, _, start, end = source_segments[segment_index]
            da, ta = _distance_to_segment(cut_points[a], start, end)
            db, tb = _distance_to_segment(cut_points[b], start, end)
            if da <= tolerance and db <= tolerance and abs(ta - tb) > 1.0e-12:
                valid_segments.append(segment_index)
        if not valid_segments:
            unexplained_edges.append({
                "vertices": [list(cut_points[a]), list(cut_points[b])],
                "reason": "edge is not contained in one original source boundary segment",
            })
        else:
            # Count output sub-edges against their originating source segment.
            split_counts[valid_segments[0]] += 1

    split_source_segments = []
    for segment_index, (a, b, start, end) in enumerate(source_segments):
        pieces = split_counts.get(segment_index, 0)
        if pieces > 1:
            split_source_segments.append({
                "source_edge": [list(start), list(end)],
                "output_subedge_count": pieces,
            })

    source_vertex_count = len(source_boundary_ids)
    cut_vertex_count = len(cut_boundary_ids)
    passed = (
        source_vertex_count == expected_vertex_count
        and cut_vertex_count == source_vertex_count
        and len(preserved_features) == expected_vertex_count
        and not missing_features
        and not additional_boundary_vertices
        and not unmatched_points
        and not unexplained_edges
    )
    return {
        "schema": "oneflow.port-boundary-topology-comparison",
        "version": 2,
        "passed": passed,
        "expected_feature_vertex_count": expected_vertex_count,
        "source_feature_vertex_count": source_vertex_count,
        "cut_preserved_feature_vertex_count": len(preserved_features),
        "source_boundary_vertex_count": source_vertex_count,
        "cut_boundary_vertex_count": cut_vertex_count,
        "source_boundary_edge_count": len(source_edges),
        "cut_boundary_edge_count": len(cut_edges),
        "additional_boundary_vertex_count": len(additional_boundary_vertices),
        "edge_subdivision_vertex_count": len(edge_subdivision_vertices),
        "off_perimeter_vertex_count": len(off_perimeter_vertices),
        "preserved_feature_vertices": preserved_features,
        "additional_boundary_vertices": additional_boundary_vertices,
        "edge_subdivision_vertices": edge_subdivision_vertices,
        "off_perimeter_vertices": off_perimeter_vertices,
        "missing_feature_vertices": missing_features,
        "unmatched_cut_boundary_vertices": unmatched_points,
        "split_source_boundary_segments": split_source_segments,
        "unexplained_cut_boundary_edges": unexplained_edges,
        "tolerance": tolerance,
        "provisional_tolerance": provisional_tolerance,
        "bbox_diagonal": scale,
        "minimum_source_boundary_edge_length": minimum_source_edge,
    }
