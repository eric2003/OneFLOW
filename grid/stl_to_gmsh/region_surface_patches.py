"""Geometry-independent helpers for splitting region STL files into planar patches."""
from __future__ import annotations

import math
from collections import defaultdict
from collections.abc import Sequence

Point = tuple[float, float, float]
Triangle = tuple[Point, Point, Point]


def group_coplanar_connected_triangles(
    triangles: Sequence[Triangle], tolerance: float = 1.0e-8,
) -> list[list[int]]:
    """Return triangle-index groups, each a connected component on one plane.

    The grouping is based on geometric planes and shared edges, not STL ordering,
    region names, or a fixed number of faces. It is useful before reconstructing
    CAD surfaces from a triangulated shell: each imported patch can then be
    reparameterized without bridging a sharp edge into an artificial bevel.
    """
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("Planar patch tolerance must be positive and finite.")

    plane_groups: dict[tuple[int, int, int, int], list[int]] = defaultdict(list)
    for index, triangle in enumerate(triangles):
        if len(triangle) != 3:
            raise ValueError(f"Triangle {index} does not contain exactly three points.")
        a, b, c = triangle
        u = tuple(b[axis] - a[axis] for axis in range(3))
        v = tuple(c[axis] - a[axis] for axis in range(3))
        normal = (
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        )
        magnitude = math.sqrt(sum(value * value for value in normal))
        if magnitude <= tolerance * tolerance:
            raise ValueError(f"Triangle {index} is degenerate.")
        unit = tuple(value / magnitude for value in normal)
        first_nonzero = next((value for value in unit if abs(value) > tolerance), 1.0)
        if first_nonzero < 0.0:
            unit = tuple(-value for value in unit)
        offset = sum(unit[axis] * a[axis] for axis in range(3))
        key = tuple(round(value / tolerance) for value in (*unit, offset))
        plane_groups[key].append(index)

    def point_key(point: Point) -> tuple[int, int, int]:
        return tuple(round(value / tolerance) for value in point)

    components: list[list[int]] = []
    for indices in plane_groups.values():
        edge_owners: dict[tuple, list[int]] = defaultdict(list)
        for index in indices:
            a, b, c = triangles[index]
            for start, end in ((a, b), (b, c), (c, a)):
                edge = tuple(sorted((point_key(start), point_key(end))))
                edge_owners[edge].append(index)
        adjacency: dict[int, set[int]] = {index: set() for index in indices}
        for owners in edge_owners.values():
            for index in owners:
                adjacency[index].update(other for other in owners if other != index)

        remaining = set(indices)
        while remaining:
            root = min(remaining)
            remaining.remove(root)
            pending = [root]
            component = []
            while pending:
                current = pending.pop()
                component.append(current)
                for neighbor in sorted(adjacency[current] & remaining):
                    remaining.remove(neighbor)
                    pending.append(neighbor)
            components.append(sorted(component))

    return sorted(components, key=lambda component: component[0])
