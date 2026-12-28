"""Indexed triangle-surface representation for deterministic STL topology.

STL stores independent facet coordinates rather than vertex indices.  This
module reconstructs shared vertex identities using exact coordinate equality;
it deliberately does not use a geometric tolerance to merge nearby points.
"""
from __future__ import annotations

import math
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

    Exact coordinate equality is the only implicit identity rule.  In
    particular, near-coincident points remain distinct regardless of mesh
    scale or a later clipping tolerance.  Coincident but topologically
    separate sheets still require an explicit topology-splitting step.
    """

    vertices: list[Point]
    faces: list[Face]

    @classmethod
    def from_triangles(cls, triangles: Iterable[Triangle]) -> "IndexedSurface":
        vertices: list[Point] = []
        faces: list[Face] = []
        vertex_ids: dict[Point, int] = {}

        for triangle_index, triangle in enumerate(triangles):
            if len(triangle) != 3:
                raise ValueError(
                    f"triangle {triangle_index} must contain exactly three vertices"
                )
            ids: list[int] = []
            for raw_point in triangle:
                point = _validated_point(raw_point)
                vertex_id = vertex_ids.get(point)
                if vertex_id is None:
                    vertex_id = len(vertices)
                    vertices.append(point)
                    vertex_ids[point] = vertex_id
                ids.append(vertex_id)
            faces.append((ids[0], ids[1], ids[2]))

        if not faces:
            raise ValueError("surface contains no triangles")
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
