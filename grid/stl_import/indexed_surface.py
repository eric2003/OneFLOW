"""Indexed triangle-surface primitives for identity-preserving STL operations.

STL stores independent facet coordinates rather than shared vertex indices.
This module reconstructs a deterministic indexed surface once, then provides
one registry for source vertices and all subsequently generated vertices.
"""
from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass
from typing import Iterable

from grid.stl_import.reader import Point, Triangle
from grid.stl_import.surface import StlGeometryError


@dataclass(frozen=True, slots=True)
class VertexProvenance:
    """One auditable origin for a registered vertex."""

    kind: str
    source_occurrence: tuple[int, int] | None = None
    source_edge_id: int | None = None
    intersected_edge_id: int | None = None
    plane_name: str | None = None
    parent_vertex_ids: tuple[int, ...] = ()


class VertexRegistry:
    """Tolerance-aware point registry with bounded-diameter weld clusters.

    The spatial hash only finds candidates. Euclidean distance decides a
    match. Every member of a welded cluster must remain within tolerance of
    every other member; ambiguous tolerance chains are rejected rather than
    allowing transitive welding to create a cluster wider than tolerance.
    """

    def __init__(self, tolerance: float) -> None:
        if not math.isfinite(tolerance) or tolerance <= 0.0:
            raise StlGeometryError("vertex registry tolerance must be positive and finite")
        self.tolerance = float(tolerance)
        self._origin: Point | None = None
        self._buckets: dict[tuple[int, int, int], set[int]] = defaultdict(set)
        self._points: list[Point] = []
        self._members: list[list[Point]] = []
        self._provenance: list[list[VertexProvenance]] = []

    @property
    def points(self) -> tuple[Point, ...]:
        return tuple(self._points)

    def __len__(self) -> int:
        return len(self._points)

    def point(self, vertex_id: int) -> Point:
        return self._points[vertex_id]

    def provenance(self, vertex_id: int) -> tuple[VertexProvenance, ...]:
        return tuple(self._provenance[vertex_id])

    def _key(self, point: Point) -> tuple[int, int, int]:
        assert self._origin is not None
        relative = tuple(
            (point[axis] - self._origin[axis]) / self.tolerance
            for axis in range(3)
        )
        if not all(math.isfinite(value) for value in relative):
            raise StlGeometryError(
                "coordinate range is too large for the vertex registry tolerance"
            )
        return tuple(math.floor(value) for value in relative)

    def _nearby_ids(self, key: tuple[int, int, int]) -> set[int]:
        found: set[int] = set()
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    found.update(self._buckets.get(
                        (key[0] + dx, key[1] + dy, key[2] + dz), ()
                    ))
        return found

    def add(
        self, point: Point, provenance: VertexProvenance | None = None
    ) -> int:
        """Return a canonical ID, adding a point only when no valid match exists."""
        point = tuple(float(value) for value in point)
        if len(point) != 3 or not all(math.isfinite(value) for value in point):
            raise StlGeometryError("registered vertex must contain three finite coordinates")
        if self._origin is None:
            self._origin = point
        key = self._key(point)
        nearby = self._nearby_ids(key)
        matches: list[tuple[float, int]] = []
        tolerance = self.tolerance

        for vertex_id in nearby:
            members = self._members[vertex_id]
            distances = [math.dist(point, member) for member in members]
            near_indices = [
                index for index, distance in enumerate(distances)
                if distance <= tolerance
            ]
            if not near_indices:
                continue
            if len(near_indices) != len(members):
                raise StlGeometryError(
                    "ambiguous tolerance chain: a point is within tolerance of "
                    "only part of an existing welded vertex cluster"
                )
            matches.append((math.dist(point, self._points[vertex_id]), vertex_id))

        if len(matches) > 1:
            raise StlGeometryError(
                "ambiguous tolerance match: a point bridges distinct vertex clusters"
            )

        if matches:
            vertex_id = matches[0][1]
            self._members[vertex_id].append(point)
            self._buckets[key].add(vertex_id)
            if provenance is not None and provenance not in self._provenance[vertex_id]:
                self._provenance[vertex_id].append(provenance)
            return vertex_id

        vertex_id = len(self._points)
        self._points.append(point)
        self._members.append([point])
        self._provenance.append([] if provenance is None else [provenance])
        self._buckets[key].add(vertex_id)
        return vertex_id

    def project(
        self,
        vertex_id: int,
        point: Point,
        provenance: VertexProvenance | None = None,
    ) -> int:
        """Move one canonical vertex while preserving its identity.

        Projection is used by the explicit ``snap`` policy and for generated
        vertices entering a later plane's tolerance band. A projection that
        would collide with a different canonical cluster is rejected.
        """
        if vertex_id < 0 or vertex_id >= len(self._points):
            raise StlGeometryError(f"unknown vertex ID {vertex_id}")
        point = tuple(float(value) for value in point)
        if len(point) != 3 or not all(math.isfinite(value) for value in point):
            raise StlGeometryError("projected vertex must contain three finite coordinates")
        key = self._key(point)
        for other_id in self._nearby_ids(key) - {vertex_id}:
            distances = [math.dist(point, member) for member in self._members[other_id]]
            near = [distance for distance in distances if distance <= self.tolerance]
            if near and len(near) != len(distances):
                raise StlGeometryError("ambiguous tolerance chain while projecting an indexed vertex")
            if near:
                raise StlGeometryError("projected vertex would collide with a different indexed vertex")
        self._points[vertex_id] = point
        self._members[vertex_id] = [point]
        # Stale buckets are harmless: candidate checks use the updated member point.
        self._buckets[key].add(vertex_id)
        if provenance is not None and provenance not in self._provenance[vertex_id]:
            self._provenance[vertex_id].append(provenance)
        return vertex_id


@dataclass(slots=True)
class IndexedSurface:
    """Triangle shell whose facets reference a shared vertex registry."""

    registry: VertexRegistry
    triangles: tuple[tuple[int, int, int], ...]
    edge_vertices: list[tuple[int, int]]
    _edge_ids: dict[tuple[int, int], int]
    source_edge_count: int

    @classmethod
    def from_triangles(
        cls, triangles: Iterable[Triangle], tolerance: float
    ) -> "IndexedSurface":
        source = list(triangles)
        if not source:
            raise StlGeometryError("cannot index an empty STL surface")

        registry = VertexRegistry(tolerance)
        occurrences = [
            (point, triangle_index, corner_index)
            for triangle_index, triangle in enumerate(source)
            for corner_index, point in enumerate(triangle)
        ]
        # Sorting makes the representative choice independent of facet order.
        occurrences.sort(key=lambda item: (item[0], item[1], item[2]))
        occurrence_ids: dict[tuple[int, int], int] = {}
        for point, triangle_index, corner_index in occurrences:
            occurrence_ids[(triangle_index, corner_index)] = registry.add(
                point,
                VertexProvenance(
                    kind="source_vertex",
                    source_occurrence=(triangle_index, corner_index),
                ),
            )

        indexed_triangles = tuple(
            tuple(occurrence_ids[(triangle_index, corner_index)]
                  for corner_index in range(3))
            for triangle_index in range(len(source))
        )
        unique_edges = sorted({
            tuple(sorted((triangle[index], triangle[(index + 1) % 3])))
            for triangle in indexed_triangles
            for index in range(3)
        })
        edge_ids = {edge: edge_id for edge_id, edge in enumerate(unique_edges)}
        return cls(registry, indexed_triangles, list(unique_edges), edge_ids, len(unique_edges))

    def edge_id(self, first_vertex_id: int, second_vertex_id: int) -> int:
        """Return a stable ID for a source or generated edge."""
        if (first_vertex_id < 0 or second_vertex_id < 0
                or first_vertex_id >= len(self.registry)
                or second_vertex_id >= len(self.registry)):
            raise StlGeometryError("indexed edge endpoints must reference registered vertices")
        if first_vertex_id == second_vertex_id:
            raise StlGeometryError("indexed edge requires two distinct vertices")
        edge = tuple(sorted((first_vertex_id, second_vertex_id)))
        edge_id = self._edge_ids.get(edge)
        if edge_id is None:
            edge_id = len(self.edge_vertices)
            self.edge_vertices.append(edge)
            self._edge_ids[edge] = edge_id
        return edge_id


class EdgeIntersectionCache:
    """Share one generated vertex for each indexed-edge / plane pair."""

    def __init__(self) -> None:
        self._vertices: dict[tuple[int, str], int] = {}

    def get_or_add(
        self,
        surface: IndexedSurface,
        edge_id: int,
        plane_name: str,
        point: Point,
    ) -> int:
        if not plane_name:
            raise StlGeometryError("intersection plane name must be non-empty")
        key = (edge_id, plane_name)
        existing = self._vertices.get(key)
        if existing is not None:
            if math.dist(point, surface.registry.point(existing)) > surface.registry.tolerance:
                raise StlGeometryError(
                    "one edge-plane intersection produced inconsistent coordinates"
                )
            return existing
        if edge_id < 0 or edge_id >= len(surface.edge_vertices):
            raise StlGeometryError(f"unknown indexed surface edge ID {edge_id}")
        endpoints = surface.edge_vertices[edge_id]
        source_edge_id = edge_id if edge_id < surface.source_edge_count else None
        vertex_id = surface.registry.add(
            point,
            VertexProvenance(
                kind="edge_plane_intersection",
                source_edge_id=source_edge_id,
                intersected_edge_id=edge_id,
                plane_name=plane_name,
                parent_vertex_ids=endpoints,
            ),
        )
        self._vertices[key] = vertex_id
        return vertex_id
