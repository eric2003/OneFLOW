"""Port-boundary topology comparison for STL cut diagnostics.

The comparison is non-mutating. It checks the actual boundary graph of a
triangulated port patch, not its interior triangulation, so legal cap-diagonal
changes are not mistaken for newly-created perimeter edges.
"""
from __future__ import annotations

import math
from collections import Counter
from typing import Iterable

from grid.stl_import.reader import Point, Triangle


def _boundary_graph(triangles: list[Triangle]) -> tuple[list[Point], set[tuple[int, int]]]:
    point_ids: dict[Point, int] = {}
    points: list[Point] = []
    edge_uses: Counter[tuple[int, int]] = Counter()
    for triangle in triangles:
        ids = []
        for raw in triangle:
            point = tuple(float(value) for value in raw)
            if point not in point_ids:
                point_ids[point] = len(points)
                points.append(point)
            ids.append(point_ids[point])
        if len(set(ids)) != 3:
            raise ValueError("port patch contains a degenerate triangle")
        for index in range(3):
            edge_uses[tuple(sorted((ids[index], ids[(index + 1) % 3])))] += 1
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
    return points, boundary


def compare_port_boundary_topology(
    source_triangles: Iterable[Triangle],
    cut_triangles: Iterable[Triangle],
    *,
    expected_vertex_count: int = 16,
    relative_tolerance: float = 2.0e-5,
    absolute_tolerance: float = 1.0e-9,
) -> dict:
    """Compare source and cut port perimeters by a tolerance-bounded bijection."""
    source = list(source_triangles)
    cut = list(cut_triangles)
    source_points, source_edges = _boundary_graph(source)
    cut_points, cut_edges = _boundary_graph(cut)
    all_points = [*source_points, *cut_points]
    lower = [min(point[i] for point in all_points) for i in range(3)]
    upper = [max(point[i] for point in all_points) for i in range(3)]
    scale = math.dist(lower, upper)
    tolerance = max(absolute_tolerance, scale * relative_tolerance)

    source_boundary_ids = sorted({v for edge in source_edges for v in edge})
    cut_boundary_ids = sorted({v for edge in cut_edges for v in edge})
    candidates = []
    for cut_id in cut_boundary_ids:
        distances = sorted(
            (math.dist(cut_points[cut_id], source_points[source_id]), source_id)
            for source_id in source_boundary_ids
        )
        candidates.append((cut_id, distances))

    # Require a one-to-one vertex correspondence; nearest-neighbour reuse is
    # forbidden because it can hide two distinct output nodes collapsing onto
    # one source node.
    mapping: dict[int, int] = {}
    used_source: set[int] = set()
    unmatched = []
    for cut_id, distances in sorted(candidates, key=lambda item: item[1][0][0]):
        match = next(
            ((distance, source_id) for distance, source_id in distances
             if distance <= tolerance and source_id not in used_source),
            None,
        )
        if match is None:
            unmatched.append({
                "cut_vertex_id": cut_id,
                "xyz": list(cut_points[cut_id]),
                "nearest_source_distance": distances[0][0],
            })
            continue
        _, source_id = match
        mapping[cut_id] = source_id
        used_source.add(source_id)

    mapped_cut_edges = {
        tuple(sorted((mapping[a], mapping[b])))
        for a, b in cut_edges if a in mapping and b in mapping
    }
    missing_source_edges = sorted(source_edges - mapped_cut_edges)
    new_cut_edges = sorted(mapped_cut_edges - source_edges)
    source_vertex_count = len(source_boundary_ids)
    cut_vertex_count = len(cut_boundary_ids)
    passed = (
        not unmatched
        and not missing_source_edges
        and not new_cut_edges
        and cut_vertex_count == expected_vertex_count
        and source_vertex_count == expected_vertex_count
        and len(mapping) == len(cut_boundary_ids)
    )
    return {
        "schema": "oneflow.port-boundary-topology-comparison",
        "version": 1,
        "passed": passed,
        "expected_vertex_count": expected_vertex_count,
        "source_boundary_vertex_count": source_vertex_count,
        "cut_boundary_vertex_count": cut_vertex_count,
        "source_boundary_edge_count": len(source_edges),
        "cut_boundary_edge_count": len(cut_edges),
        "matched_vertex_count": len(mapping),
        "unmatched_cut_vertices": unmatched,
        "missing_source_boundary_edges": [
            [list(source_points[a]), list(source_points[b])]
            for a, b in missing_source_edges
        ],
        "new_cut_boundary_edges": [
            [list(source_points[a]), list(source_points[b])]
            for a, b in new_cut_edges
        ],
        "tolerance": tolerance,
        "bbox_diagonal": scale,
    }
