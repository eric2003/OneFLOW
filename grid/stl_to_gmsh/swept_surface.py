""""Reusable frame-aware surface sweep for variable-section duct geometry.

The public circular API remains backward compatible.  The polygon-section
entry point supports simple concave as well as convex profiles. Cap triangles
are derived from the boundary, so the section reference point need not be its
centroid and need not lie inside the section.

Stations for the circular API are (center, tangent, normal, radius) tuples.
Stations for the polygon API are (center, tangent, normal, section_points)
tuples; section_points are ordered (normal_offset, binormal_offset) pairs in
the station's local frame.  Callers own centerline construction and frame
transport, while this module owns section sampling and shell topology.
"""
from __future__ import annotations

import math
import struct
from collections import Counter
from pathlib import Path
from typing import Iterable, Sequence

Vector = tuple[float, float, float]
Station = tuple[Vector, Vector, Vector, float]
SectionPoint = tuple[float, float]
SectionStation = tuple[Vector, Vector, Vector, Sequence[SectionPoint]]


def _dot(a: Vector, b: Vector) -> float:
    return sum(a[i] * b[i] for i in range(3))


def _cross(a: Vector, b: Vector) -> Vector:
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def _sub(a: Vector, b: Vector) -> Vector:
    return tuple(a[i]-b[i] for i in range(3))


def _norm(a: Vector) -> float:
    return math.sqrt(_dot(a, a))


def _unit(value: Vector, label: str) -> Vector:
    length = _norm(value)
    if not math.isfinite(length) or length <= 1.0e-14:
        raise ValueError(f"{label} must be finite and non-zero")
    return tuple(component/length for component in value)


def _validated_frames(stations, minimum: int = 2):
    if len(stations) < minimum:
        raise ValueError(f"At least {minimum} sweep stations are required")

    frames = []
    for index, (center, tangent, normal, _section) in enumerate(stations):
        if len(center) != 3 or len(tangent) != 3 or len(normal) != 3:
            raise ValueError(f"Station {index} frame vectors must have three components")
        if not all(math.isfinite(v) for v in (*center, *tangent, *normal)):
            raise ValueError(f"Station {index} contains a non-finite frame value")
        t = _unit(tangent, f"Station {index} tangent")
        n = _unit(normal, f"Station {index} normal")
        if abs(_dot(t, n)) > 1.0e-6:
            raise ValueError(f"Station {index} tangent and normal must be orthogonal")
        b = _unit(_cross(t, n), f"Station {index} binormal")
        frames.append((tuple(center), t, n, b))
    return frames



def _orient2d(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def _polygon_twice_area(points):
    return sum(
        points[i][0] * points[(i + 1) % len(points)][1]
        - points[(i + 1) % len(points)][0] * points[i][1]
        for i in range(len(points))
    )


def _on_segment(a, b, p, tolerance=1.0e-14):
    return (
        min(a[0], b[0]) - tolerance <= p[0] <= max(a[0], b[0]) + tolerance
        and min(a[1], b[1]) - tolerance <= p[1] <= max(a[1], b[1]) + tolerance
        and abs(_orient2d(a, b, p)) <= tolerance
    )


def _segments_intersect(a, b, c, d):
    o1, o2 = _orient2d(a, b, c), _orient2d(a, b, d)
    o3, o4 = _orient2d(c, d, a), _orient2d(c, d, b)
    tol = 1.0e-14
    if ((o1 > tol and o2 < -tol) or (o1 < -tol and o2 > tol)) and (
        (o3 > tol and o4 < -tol) or (o3 < -tol and o4 > tol)
    ):
        return True
    return (
        (abs(o1) <= tol and _on_segment(a, b, c))
        or (abs(o2) <= tol and _on_segment(a, b, d))
        or (abs(o3) <= tol and _on_segment(c, d, a))
        or (abs(o4) <= tol and _on_segment(c, d, b))
    )


def _validate_simple_polygon(points, station_index=None):
    count = len(points)
    label = f"Station {station_index} " if station_index is not None else ""
    for i in range(count):
        a, b = points[i], points[(i + 1) % count]
        if math.hypot(b[0] - a[0], b[1] - a[1]) <= 1.0e-14:
            raise ValueError(f"{label}section perimeter contains a zero-length edge")
    for i in range(count):
        a, b = points[i], points[(i + 1) % count]
        for j in range(i + 1, count):
            if j == i or j == (i + 1) % count or i == (j + 1) % count:
                continue
            c, d = points[j], points[(j + 1) % count]
            if _segments_intersect(a, b, c, d):
                raise ValueError(f"{label}section perimeter must be a simple non-self-intersecting polygon")


def _point_in_triangle(point, a, b, c, orientation):
    values = (
        _orient2d(a, b, point) * orientation,
        _orient2d(b, c, point) * orientation,
        _orient2d(c, a, point) * orientation,
    )
    return min(values) >= -1.0e-14


def _triangulate_simple_polygon(points):
    """Ear-clip a simple polygon; output triangles preserve perimeter winding."""
    orientation = 1 if _polygon_twice_area(points) > 0 else -1
    remaining = list(range(len(points)))
    triangles = []
    while len(remaining) > 3:
        ear_found = False
        for position, current in enumerate(remaining):
            previous = remaining[position - 1]
            following = remaining[(position + 1) % len(remaining)]
            a, b, c = points[previous], points[current], points[following]
            if _orient2d(a, b, c) * orientation <= 1.0e-14:
                continue
            if any(
                _point_in_triangle(points[index], a, b, c, orientation)
                for index in remaining
                if index not in (previous, current, following)
            ):
                continue
            triangles.append((previous, current, following))
            del remaining[position]
            ear_found = True
            break
        if not ear_found:
            raise ValueError("Section polygon could not be triangulated; check for degeneracy")
    triangles.append(tuple(remaining))
    return triangles

def _build_indexed_shell(frames, local_sections):
    """Stitch equal-vertex-count local sections into a closed triangular shell."""
    section_size = len(local_sections[0])
    if section_size < 3:
        raise ValueError("A swept section needs at least three perimeter points")
    if any(len(section) != section_size for section in local_sections):
        raise ValueError("All sweep stations must use the same section vertex count")

    vertices = []
    for (center, _tangent, normal, binormal), section in zip(frames, local_sections):
        for point_index, point in enumerate(section):
            if len(point) != 2 or not all(math.isfinite(value) for value in point):
                raise ValueError(
                    f"Section point {point_index} must contain two finite local coordinates"
                )
            u, v = point
            vertices.append(tuple(
                center[k] + u * normal[k] + v * binormal[k] for k in range(3)
            ))

    # Validate each section as a simple polygon. Concavity is supported;
    # the sweep reference point is the station frame origin and is deliberately
    # independent of polygon centroid or any point inside the section.
    winding = None
    for station_index, section in enumerate(local_sections):
        twice_area = _polygon_twice_area(section)
        if abs(twice_area) <= 1.0e-14:
            raise ValueError(
                f"Station {station_index} section perimeter must enclose a non-zero area"
            )
        current_winding = 1 if twice_area > 0 else -1
        if winding is None:
            winding = current_winding
        elif current_winding != winding:
            raise ValueError("All sweep sections must use consistent perimeter winding")
        _validate_simple_polygon(section, station_index)

    faces, labels = [], []
    for station_index in range(len(frames) - 1):
        for point_index in range(section_size):
            a = station_index * section_size + point_index
            b = station_index * section_size + (point_index + 1) % section_size
            c = (station_index + 1) * section_size + (point_index + 1) % section_size
            d = (station_index + 1) * section_size + point_index
            faces.extend(((a, b, c), (a, c, d)))
            labels.extend(("wall", "wall"))

    # Triangulate caps from their actual boundary vertices. No centroid,
    # polygon kernel point, or assumed interior "center" is required.
    last = (len(frames) - 1) * section_size
    inlet_triangles = _triangulate_simple_polygon(local_sections[0])
    outlet_triangles = _triangulate_simple_polygon(local_sections[-1])
    for a, b, c in inlet_triangles:
        faces.append((b, a, c))
        labels.append("inflow")
    for a, b, c in outlet_triangles:
        faces.append((last + a, last + b, last + c))
        labels.append("outflow")

    volume = sum(
        _dot(vertices[a], _cross(vertices[b], vertices[c])) / 6.0
        for a, b, c in faces
    )
    if abs(volume) <= 1.0e-14:
        raise ValueError("Sweep produced a zero-volume shell")
    if volume < 0:
        faces = [(a, c, b) for a, b, c in faces]
    return vertices, faces, labels


def build_swept_section_surface(stations: Sequence[SectionStation]):
    """Build a closed shell from local polygon sections along framed stations.

    Each section is an ordered, simple perimeter in local (normal, binormal)
    coordinates. The station frame origin is a reference point, not an inferred
    centroid or required interior point. Concave polygons are supported; holes and multiple rings are not yet represented.  All stations must have the same number of perimeter points.
    The function intentionally does not generate or transport centerline
    frames; those remain the geometry adapter's responsibility.
    """
    frames = _validated_frames(stations)
    sections = [tuple(tuple(point) for point in station[3]) for station in stations]
    return _build_indexed_shell(frames, sections)


def build_swept_surface(stations: Sequence[Station], circumferential_divisions: int = 48):
    """Build a closed circular-section shell (legacy API, kept compatible)."""
    if isinstance(circumferential_divisions, bool) or not isinstance(
        circumferential_divisions, int
    ) or circumferential_divisions < 8:
        raise ValueError("At least 8 circumferential divisions are required")

    frames = _validated_frames(stations)
    sections = []
    for index, station in enumerate(stations):
        radius = station[3]
        if not math.isfinite(radius) or radius <= 0:
            raise ValueError(f"Station {index} radius must be positive")
        sections.append(tuple(
            (
                radius * math.cos(2.0 * math.pi * j / circumferential_divisions),
                radius * math.sin(2.0 * math.pi * j / circumferential_divisions),
            )
            for j in range(circumferential_divisions)
        ))
    return _build_indexed_shell(frames, sections)


def inspect_swept_surface(vertices, faces):
    """Return topology and orientation metrics for a triangular shell."""
    parent = list(range(len(vertices)))
    uses, directed = Counter(), Counter()
    degenerate, volume = 0, 0.0

    def find(value):
        while parent[value] != value:
            parent[value] = parent[parent[value]]
            value = parent[value]
        return value

    for a,b,c in faces:
        if min(a,b,c) < 0 or max(a,b,c) >= len(vertices):
            raise ValueError("Face references a vertex outside the vertex array")
        for x,y in ((a,b),(b,c),(c,a)):
            rx,ry = find(x),find(y)
            if rx != ry:
                parent[ry] = rx
            uses[(min(x,y),max(x,y))] += 1
            directed[(x,y)] += 1
        pa,pb,pc = vertices[a],vertices[b],vertices[c]
        cross = _cross(_sub(pb,pa),_sub(pc,pa))
        degenerate += _norm(cross) <= 1.0e-14
        volume += _dot(pa,_cross(pb,pc))/6.0

    components = len({find(i) for i in range(len(vertices))})
    bad_edges = sum(count != 2 for count in uses.values())
    inconsistent = sum(directed[(a,b)] != 1 or directed[(b,a)] != 1 for a,b in uses)
    return {
        "vertex_count":len(vertices), "triangle_count":len(faces),
        "connected_component_count":components,
        "boundary_or_nonmanifold_edge_count":bad_edges,
        "inconsistently_oriented_edge_count":inconsistent,
        "degenerate_triangle_count":degenerate, "signed_volume":volume,
        "watertight":components == 1 and bad_edges == 0 and inconsistent == 0
                     and degenerate == 0 and volume > 0,
    }


def write_binary_stl(path: str | Path, vertices, faces: Iterable[tuple[int,int,int]],
                     header: str = "OneFLOW swept surface"):
    """Write a binary STL from indexed triangles."""
    triangles = list(faces)
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("wb") as stream:
        stream.write(header.encode("ascii",errors="replace")[:80].ljust(80,b"\0"))
        stream.write(struct.pack("<I",len(triangles)))
        for a,b,c in triangles:
            pa,pb,pc = vertices[a],vertices[b],vertices[c]
            normal = _cross(_sub(pb,pa),_sub(pc,pa))
            length = _norm(normal)
            if length:
                normal = tuple(value/length for value in normal)
            stream.write(struct.pack("<12fH",*normal,*pa,*pb,*pc,0))
