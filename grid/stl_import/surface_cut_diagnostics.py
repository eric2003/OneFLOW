"""Scale-aware STL surface diagnostics with reproducible node and triangle provenance.

The diagnostics deliberately do not weld or modify geometry. Node IDs identify
exact coordinate tuples in first-seen order; near-coincident coordinates remain
distinct so the report can expose them.
"""
from __future__ import annotations

import json
import math
from collections import defaultdict
from pathlib import Path
from typing import Iterable

from grid.stl_import.reader import Point, Triangle


def _unique_nodes(triangles: list[Triangle]):
    ids: dict[Point, int] = {}
    points: list[Point] = []
    incident: dict[int, set[int]] = defaultdict(set)
    occurrences: dict[int, list[dict]] = defaultdict(list)
    for triangle_id, triangle in enumerate(triangles):
        for local_id, raw_point in enumerate(triangle):
            point = tuple(float(value) for value in raw_point)
            node_id = ids.get(point)
            if node_id is None:
                node_id = len(points)
                ids[point] = node_id
                points.append(point)
            incident[node_id].add(triangle_id)
            occurrences[node_id].append({
                "triangle_id": triangle_id,
                "local_vertex_id": local_id,
            })
    return points, incident, occurrences


def _bbox_scale(points: list[Point]) -> tuple[list[float], list[float], float]:
    if not points:
        return [0.0] * 3, [0.0] * 3, 0.0
    lower = [min(point[axis] for point in points) for axis in range(3)]
    upper = [max(point[axis] for point in points) for axis in range(3)]
    return lower, upper, math.dist(lower, upper)


def _near_pairs(points: list[Point], threshold: float) -> list[dict]:
    if threshold <= 0.0 or len(points) < 2:
        return []
    buckets: dict[tuple[int, int, int], list[int]] = defaultdict(list)
    pairs = []
    inverse = 1.0 / threshold
    for node_id, point in enumerate(points):
        cell = tuple(math.floor(value * inverse) for value in point)
        candidates = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    candidates.extend(buckets.get(
                        (cell[0] + dx, cell[1] + dy, cell[2] + dz), ()
                    ))
        for other_id in candidates:
            distance = math.dist(point, points[other_id])
            if 0.0 < distance <= threshold:
                pairs.append({
                    "node_ids": [other_id, node_id],
                    "coordinates": [list(points[other_id]), list(point)],
                    "distance": distance,
                })
        buckets[cell].append(node_id)
    pairs.sort(key=lambda item: (item["distance"], item["node_ids"]))
    return pairs


def build_surface_quality_report(
    triangles: Iterable[Triangle],
    *,
    relative_near_tolerance: float = 1.0e-6,
    absolute_near_tolerance: float = 0.0,
) -> dict:
    """Measure a surface without changing, welding, or reindexing its vertices."""
    source = list(triangles)
    if relative_near_tolerance < 0.0 or absolute_near_tolerance < 0.0:
        raise ValueError("diagnostic tolerances must be non-negative")
    points, incident, occurrences = _unique_nodes(source)
    lower, upper, scale = _bbox_scale(points)
    threshold = max(scale * relative_near_tolerance, absolute_near_tolerance)
    edges = []
    degenerate = []
    duplicate_facets: dict[tuple, list[int]] = defaultdict(list)
    for triangle_id, triangle in enumerate(source):
        lengths = [
            math.dist(triangle[index], triangle[(index + 1) % 3])
            for index in range(3)
        ]
        edges.extend(lengths)
        area2 = math.dist(
            (0.0, 0.0, 0.0),
            (
                (triangle[1][1] - triangle[0][1]) * (triangle[2][2] - triangle[0][2])
                - (triangle[1][2] - triangle[0][2]) * (triangle[2][1] - triangle[0][1]),
                (triangle[1][2] - triangle[0][2]) * (triangle[2][0] - triangle[0][0])
                - (triangle[1][0] - triangle[0][0]) * (triangle[2][2] - triangle[0][2]),
                (triangle[1][0] - triangle[0][0]) * (triangle[2][1] - triangle[0][1])
                - (triangle[1][1] - triangle[0][1]) * (triangle[2][0] - triangle[0][0]),
            ),
        )
        if area2 == 0.0:
            degenerate.append(triangle_id)
        duplicate_facets[tuple(sorted(tuple(point) for point in triangle))].append(triangle_id)
    sorted_edges = sorted(edges)
    near_pairs = _near_pairs(points, threshold)

    def describe_node(node_id: int) -> dict:
        return {
            "node_id": node_id,
            "xyz": list(points[node_id]),
            "adjacent_triangle_ids": sorted(incident[node_id]),
            "occurrences": occurrences[node_id],
        }

    return {
        "triangle_count": len(source),
        "unique_exact_node_count": len(points),
        "bbox": {"min": lower, "max": upper, "diagonal": scale},
        "near_coincident_threshold": threshold,
        "near_coincident_threshold_relative_to_bbox": relative_near_tolerance,
        "edge_length": {
            "minimum": sorted_edges[0] if sorted_edges else 0.0,
            "median": sorted_edges[len(sorted_edges) // 2] if sorted_edges else 0.0,
            "p95": sorted_edges[min(len(sorted_edges) - 1, math.ceil(0.95 * len(sorted_edges)) - 1)] if sorted_edges else 0.0,
        },
        "degenerate_triangle_ids": degenerate,
        "duplicate_triangle_groups": [
            {"triangle_ids": ids}
            for ids in duplicate_facets.values() if len(ids) > 1
        ],
        "near_coincident_node_pairs": [
            {
                **pair,
                "nodes": [describe_node(node_id) for node_id in pair["node_ids"]],
            }
            for pair in near_pairs
        ],
        "near_coincident_node_count": len({
            node_id for pair in near_pairs for node_id in pair["node_ids"]
        }),
        "edge_topology": _edge_inventory(source),
    }


def _edge_inventory(triangles: list[Triangle]) -> dict:
    """Return unique undirected edges with their incident facet neighbourhood."""
    nodes, _, _ = _unique_nodes(triangles)
    node_ids = {point: index for index, point in enumerate(nodes)}
    uses: dict[tuple[int, int], list[int]] = defaultdict(list)
    for triangle_id, triangle in enumerate(triangles):
        ids = [node_ids[tuple(float(v) for v in raw)] for raw in triangle]
        for index in range(3):
            uses[tuple(sorted((ids[index], ids[(index + 1) % 3])))].append(triangle_id)
    records = []
    for edge_id, (first, second) in enumerate(sorted(uses)):
        adjacent = sorted(set(uses[(first, second)]))
        records.append({
            "edge_id": edge_id,
            "node_ids": [first, second],
            "endpoints_xyz": [list(nodes[first]), list(nodes[second])],
            "length": math.dist(nodes[first], nodes[second]),
            "adjacent_triangle_ids": adjacent,
            "adjacent_triangle_count": len(adjacent),
            "use_count": len(uses[(first, second)]),
            "adjacent_triangles": [
                {"triangle_id": triangle_id,
                 "vertices_xyz": [list(tuple(float(v) for v in p))
                                  for p in triangles[triangle_id]]}
                for triangle_id in adjacent
            ],
        })
    return {"unique_edge_count": len(records), "edges": records}


def _source_edge_intersections(
    source: list[Triangle], planes: list[dict], target: Point, match_tolerance: float
) -> list[dict]:
    edges: dict[tuple[Point, Point], set[int]] = defaultdict(set)
    for triangle_id, triangle in enumerate(source):
        for index in range(3):
            edge = tuple(sorted((triangle[index], triangle[(index + 1) % 3])))
            edges[edge].add(triangle_id)
    matches = []
    for plane in planes:
        origin = tuple(float(value) for value in plane["point"])
        normal_raw = tuple(float(value) for value in plane["normal"])
        normal_length = math.sqrt(sum(value * value for value in normal_raw))
        normal = tuple(value / normal_length for value in normal_raw)
        for (a, b), triangle_ids in edges.items():
            da = sum((a[i] - origin[i]) * normal[i] for i in range(3))
            db = sum((b[i] - origin[i]) * normal[i] for i in range(3))
            if da * db >= 0.0 or abs(da - db) <= 1.0e-30:
                continue
            fraction = da / (da - db)
            intersection = tuple(a[i] + fraction * (b[i] - a[i]) for i in range(3))
            distance = math.dist(intersection, target)
            if distance <= match_tolerance:
                matches.append({
                    "plane_name": plane["name"],
                    "source_edge_coordinates": [list(a), list(b)],
                    "source_triangle_ids": sorted(triangle_ids),
                    "intersection_xyz": list(intersection),
                    "distance_to_output_node": distance,
                })
    matches.sort(key=lambda item: item["distance_to_output_node"])
    return matches[:8]


def build_cut_surface_diagnostics(
    source_triangles: Iterable[Triangle],
    cut_triangles: Iterable[Triangle],
    planes: list[dict],
    *,
    relative_near_tolerance: float = 1.0e-6,
    absolute_near_tolerance: float = 0.0,
    intersection_tolerance: float = 1.0e-8,
) -> dict:
    """Compare source and cut surfaces and trace suspicious output nodes."""
    source = list(source_triangles)
    cut = list(cut_triangles)
    source_report = build_surface_quality_report(
        source,
        relative_near_tolerance=relative_near_tolerance,
        absolute_near_tolerance=absolute_near_tolerance,
    )
    cut_report = build_surface_quality_report(
        cut,
        relative_near_tolerance=relative_near_tolerance,
        absolute_near_tolerance=absolute_near_tolerance,
    )
    source_points, source_incident, _ = _unique_nodes(source)
    cut_points, cut_incident, cut_occurrences = _unique_nodes(cut)
    source_index = {point: index for index, point in enumerate(source_points)}
    scale = max(source_report["bbox"]["diagonal"], cut_report["bbox"]["diagonal"])
    source_match_tolerance = max(scale * 1.0e-12, 1.0e-14)
    source_vertex_match_tolerance = max(
        intersection_tolerance, source_match_tolerance
    )
    source_buckets: dict[tuple[int, int, int], list[int]] = defaultdict(list)
    for source_id, source_point in enumerate(source_points):
        cell = tuple(
            math.floor(value / source_vertex_match_tolerance)
            for value in source_point
        )
        source_buckets[cell].append(source_id)
    pair_threshold = cut_report["near_coincident_threshold"]
    suspicious = {
        node_id for pair in cut_report["near_coincident_node_pairs"]
        for node_id in pair["node_ids"]
    }
    traced_nodes = []
    for node_id in sorted(suspicious):
        point = cut_points[node_id]
        exact_match = source_index.get(point)
        cell = tuple(
            math.floor(value / source_vertex_match_tolerance) for value in point
        )
        candidate_source_ids = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    candidate_source_ids.extend(source_buckets.get(
                        (cell[0] + dx, cell[1] + dy, cell[2] + dz), ()
                    ))
        nearest_source = sorted(
            ((math.dist(point, source_points[source_id]), source_id)
             for source_id in candidate_source_ids),
            key=lambda item: item[0],
        )[:4]
        vertex_matches = [
            {"source_node_id": source_id, "distance": distance,
             "xyz": list(source_points[source_id]),
             "adjacent_triangle_ids": sorted(source_incident[source_id])}
            for distance, source_id in nearest_source
            if distance <= source_match_tolerance
        ]
        provenance = {
            "kind": "source_vertex" if exact_match is not None else "generated_or_modified",
            "exact_source_node_id": exact_match,
            "source_vertex_matches": vertex_matches,
            "near_source_vertex_candidates": [
                {"source_node_id": source_id, "distance": distance,
                 "xyz": list(source_points[source_id]),
                 "adjacent_triangle_ids": sorted(source_incident[source_id])}
                for distance, source_id in nearest_source
                if distance <= max(intersection_tolerance, source_match_tolerance)
            ],
            "candidate_plane_intersections": _source_edge_intersections(
                source, planes, point,
                max(intersection_tolerance, pair_threshold, source_match_tolerance),
            ),
        }
        traced_nodes.append({
            "node_id": node_id,
            "xyz": list(point),
            "adjacent_cut_triangle_ids": sorted(cut_incident[node_id]),
            "cut_triangle_vertex_occurrences": cut_occurrences[node_id],
            "provenance": provenance,
        })
    traced_by_id = {item["node_id"]: item for item in traced_nodes}

    def matched_source_reference(node_id: int):
        provenance = traced_by_id[node_id]["provenance"]
        exact = provenance["exact_source_node_id"]
        if exact is not None:
            return exact, source_points[exact]

        vertex_candidates = provenance["near_source_vertex_candidates"]
        nearest_vertex = (
            vertex_candidates[0]
            if vertex_candidates
            and vertex_candidates[0]["distance"] <= intersection_tolerance
            else None
        )
        # A plane/edge intersection is useful provenance, but it is not an
        # original source vertex. It must not by itself prove that a near pair
        # already existed in the source mesh. Only source-vertex matches are
        # used to classify a pair as pre-existing.
        if nearest_vertex is not None:
            source_id = nearest_vertex["source_node_id"]
            return source_id, source_points[source_id]
        return None, None

    introduced_pairs = []
    for pair in cut_report["near_coincident_node_pairs"]:
        first_id, second_id = pair["node_ids"]
        first_source_id, first_reference = matched_source_reference(first_id)
        second_source_id, second_reference = matched_source_reference(second_id)
        source_node_ids = (
            [first_source_id, second_source_id]
            if first_reference is not None and second_reference is not None
            and first_source_id is not None and second_source_id is not None
            else None
        )
        source_reference_points = (
            [list(first_reference), list(second_reference)]
            if first_reference is not None and second_reference is not None
            else None
        )
        source_pair_distance = (
            math.dist(first_reference, second_reference)
            if first_reference is not None and second_reference is not None
            else None
        )
        if source_pair_distance is None or source_pair_distance > pair_threshold:
            classification = "introduced_or_changed_by_cut"
        elif abs(source_pair_distance - pair["distance"]) <= source_match_tolerance * 2.0:
            classification = "pre_existing_source_pair"
        else:
            classification = "pre_existing_but_changed_by_cut"
        introduced_pairs.append({
            **pair,
            "classification": classification,
            "source_node_ids": source_node_ids,
            "source_reference_points_xyz": source_reference_points,
            "source_pair_distance": source_pair_distance,
        })
    source_edge_keys = set()
    source_edge_segments = set()
    for triangle in source:
        for index in range(3):
            first = tuple(float(v) for v in triangle[index])
            second = tuple(float(v) for v in triangle[(index + 1) % 3])
            source_edge_keys.add(tuple(sorted((first, second))))
            source_edge_segments.add((first, second))
    cut_edge_inventory = _edge_inventory(cut)["edges"]
    cut_plane_tolerance = max(intersection_tolerance, source_match_tolerance)
    new_cut_edges = []
    new_non_cut_edges = []
    source_edge_segment_count = 0

    def lies_on_source_edge(point: Point, first: Point, second: Point) -> bool:
        direction = tuple(second[axis] - first[axis] for axis in range(3))
        length_squared = sum(value * value for value in direction)
        if length_squared <= 0.0:
            return False
        offset = tuple(point[axis] - first[axis] for axis in range(3))
        fraction = sum(offset[axis] * direction[axis] for axis in range(3)) / length_squared
        projected = tuple(first[axis] + fraction * direction[axis] for axis in range(3))
        parameter_tolerance = cut_plane_tolerance / math.sqrt(length_squared)
        return (
            -parameter_tolerance <= fraction <= 1.0 + parameter_tolerance
            and math.dist(point, projected) <= cut_plane_tolerance
        )
    for edge in cut_edge_inventory:
        first, second = (tuple(point) for point in edge["endpoints_xyz"])
        edge_key = tuple(sorted((first, second)))
        on_planes = []
        for plane in planes:
            origin = tuple(float(value) for value in plane["point"])
            raw_normal = tuple(float(value) for value in plane["normal"])
            normal_length = math.sqrt(sum(value * value for value in raw_normal))
            if normal_length <= 0.0:
                continue
            normal = tuple(value / normal_length for value in raw_normal)
            distances = [
                abs(sum((point[axis] - origin[axis]) * normal[axis]
                        for axis in range(3)))
                for point in (first, second)
            ]
            if max(distances) <= cut_plane_tolerance:
                on_planes.append(plane["name"])
        edge["on_cut_planes"] = on_planes
        if edge_key in source_edge_keys:
            edge["classification"] = "source_edge"
        elif any(
            lies_on_source_edge(first, source_first, source_second)
            and lies_on_source_edge(second, source_first, source_second)
            for source_first, source_second in source_edge_segments
        ):
            edge["classification"] = "source_edge_segment"
            source_edge_segment_count += 1
        elif on_planes:
            edge["classification"] = "new_cut_plane_edge"
            new_cut_edges.append(edge)
        else:
            edge["classification"] = "new_surface_edge"
            new_non_cut_edges.append(edge)

    return {
        "schema": "oneflow.stl-cut-surface-diagnostics",
        "version": 2,
        "cut_edge_summary": {
            "source_edge_count_in_output": sum(
                edge["classification"] in ("source_edge", "source_edge_segment")
                for edge in cut_edge_inventory
            ),
            "source_edge_segment_count": source_edge_segment_count,
            "new_cut_plane_edge_count": len(new_cut_edges),
            "new_non_cut_edge_count": len(new_non_cut_edges),
            "new_edge_count": len(new_cut_edges) + len(new_non_cut_edges),
            "new_cut_plane_edges": new_cut_edges,
        },
        "cut_edge_topology": {
            "unique_edge_count": len(cut_edge_inventory),
            "edges": cut_edge_inventory,
        },
        "relative_near_tolerance": relative_near_tolerance,
        "absolute_near_tolerance": absolute_near_tolerance,
        "source_surface_quality": source_report,
        "cut_surface_quality": cut_report,
        "near_coincident_pair_classification": introduced_pairs,
        "suspicious_cut_nodes_with_provenance": traced_nodes,
    }


def write_cut_surface_diagnostics(path: Path, report: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
