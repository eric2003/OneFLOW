"""Indexed triangle-surface representation for deterministic STL topology.

STL stores independent facet coordinates rather than vertex indices.  This
module reconstructs vertex identity from exact coordinates and shared-edge
connectivity; it never uses a geometric tolerance to merge nearby points.
"""
from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass
from typing import Iterable

from grid.stl_import.reader import Point, Triangle

Face = tuple[int, int, int]


def _validated_point(point: Point) -> Point:
    if len(point) != 3 or not all(math.isfinite(value) for value in point):
        raise ValueError("surface vertices must contain three finite coordinates")
    # Canonicalize signed zero so -0.0 and +0.0 have one exact key.
    return tuple(0.0 if value == 0.0 else float(value) for value in point)


@dataclass
class IndexedSurface:
    """Triangle surface whose faces reference one canonical vertex registry.

    Exact coordinate equality identifies geometric candidates, but two
    disconnected face fans that only touch at a point receive separate IDs.
    Nearby coordinates remain distinct regardless of mesh scale or a later
    clipping tolerance.  Coincident overlapping edges remain an inherently
    ambiguous polygon-soup input and are reported by downstream topology
    validation rather than silently repaired here.
    """

    vertices: list[Point]
    faces: list[Face]

    @classmethod
    def from_triangles(cls, triangles: Iterable[Triangle]) -> "IndexedSurface":
        raw_faces: list[tuple[Point, Point, Point]] = []
        point_order: dict[Point, None] = {}
        incident_faces: dict[Point, set[int]] = defaultdict(set)
        edge_faces: dict[tuple[Point, Point], set[int]] = defaultdict(set)

        for face_id, triangle in enumerate(triangles):
            if len(triangle) != 3:
                raise ValueError(
                    f"triangle {face_id} must contain exactly three vertices"
                )
            face = tuple(_validated_point(point) for point in triangle)
            raw_faces.append(face)
            for point in face:
                point_order.setdefault(point, None)
                incident_faces[point].add(face_id)
            for index in range(3):
                a, b = face[index], face[(index + 1) % 3]
                edge_faces[tuple(sorted((a, b)))].add(face_id)

        if not raw_faces:
            raise ValueError("surface contains no triangles")

        # Build face adjacency independently around each geometric point.
        # This separates bow-tie vertices / components that merely touch at
        # one coordinate while retaining vertices shared along real edges.
        fan_adjacency: dict[Point, dict[int, set[int]]] = {
            point: {face_id: set() for face_id in face_ids}
            for point, face_ids in incident_faces.items()
        }
        for edge, face_ids in edge_faces.items():
            if len(face_ids) < 2:
                continue
            for point in edge:
                for face_id in face_ids:
                    fan_adjacency[point][face_id].update(face_ids - {face_id})

        vertices: list[Point] = []
        face_vertex_ids: dict[tuple[Point, int], int] = {}
        for point in point_order:
            pending = set(incident_faces[point])
            while pending:
                start = min(pending)
                pending.remove(start)
                component, stack = [], [start]
                while stack:
                    face_id = stack.pop()
                    component.append(face_id)
                    connected = fan_adjacency[point][face_id] & pending
                    pending.difference_update(connected)
                    stack.extend(sorted(connected, reverse=True))
                vertex_id = len(vertices)
                vertices.append(point)
                for face_id in component:
                    face_vertex_ids[(point, face_id)] = vertex_id

        faces = [
            tuple(face_vertex_ids[(point, face_id)] for point in face)
            for face_id, face in enumerate(raw_faces)
        ]
        return cls(vertices=vertices, faces=faces)

    def set_vertex(self, vertex_id: int, point: Point) -> None:
        """Update a vertex coordinate without changing its identity or faces."""
        if not 0 <= vertex_id < len(self.vertices):
            raise IndexError(f"vertex ID {vertex_id} is outside the surface")
        self.vertices[vertex_id] = _validated_point(point)

    def to_triangles(self) -> list[Triangle]:
        """Return coordinate triangles using the current registry coordinates."""
        return [
            (
                self.vertices[face[0]],
                self.vertices[face[1]],
                self.vertices[face[2]],
            )
            for face in self.faces
        ]
