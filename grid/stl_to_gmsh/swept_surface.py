"""Reusable frame-aware surface sweep for variable-section duct geometry.

Stations are (center, tangent, normal, radius) tuples. The local binormal is
computed as tangent x normal; callers own centerline construction and frame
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


def build_swept_surface(stations: Sequence[Station], circumferential_divisions: int = 48):
    """Build a closed triangular shell from centerline frames and section radii."""
    if len(stations) < 2:
        raise ValueError("At least two sweep stations are required")
    if isinstance(circumferential_divisions, bool) or circumferential_divisions < 8:
        raise ValueError("At least 8 circumferential divisions are required")

    frames = []
    for index, (center, tangent, normal, radius) in enumerate(stations):
        if not all(math.isfinite(v) for v in (*center, *tangent, *normal, radius)):
            raise ValueError(f"Station {index} contains a non-finite value")
        if radius <= 0:
            raise ValueError(f"Station {index} radius must be positive")
        t, n = _unit(tangent, f"Station {index} tangent"), _unit(normal, f"Station {index} normal")
        if abs(_dot(t, n)) > 1.0e-6:
            raise ValueError(f"Station {index} tangent and normal must be orthogonal")
        b = _unit(_cross(t, n), f"Station {index} binormal")
        frames.append((center, t, n, b, radius))

    ntheta = circumferential_divisions
    vertices = []
    for center, _tangent, normal, binormal, radius in frames:
        for j in range(ntheta):
            angle = 2.0 * math.pi * j / ntheta
            c, s = math.cos(angle), math.sin(angle)
            vertices.append(tuple(center[k] + radius*(c*normal[k] + s*binormal[k]) for k in range(3)))

    faces, labels = [], []
    for i in range(len(frames)-1):
        for j in range(ntheta):
            a, b = i*ntheta+j, i*ntheta+(j+1)%ntheta
            c, d = (i+1)*ntheta+(j+1)%ntheta, (i+1)*ntheta+j
            faces.extend(((a,b,c),(a,c,d)))
            labels.extend(("wall","wall"))

    inlet_center = len(vertices)
    vertices.append(frames[0][0])
    outlet_center = len(vertices)
    vertices.append(frames[-1][0])
    last = (len(frames)-1)*ntheta
    for j in range(ntheta):
        nxt = (j+1)%ntheta
        faces.extend(((inlet_center,nxt,j),(outlet_center,last+j,last+nxt)))
        labels.extend(("inflow","outflow"))

    volume = sum(_dot(vertices[a], _cross(vertices[b],vertices[c]))/6.0 for a,b,c in faces)
    if abs(volume) <= 1.0e-14:
        raise ValueError("Sweep produced a zero-volume shell")
    if volume < 0:
        faces = [(a,c,b) for a,b,c in faces]
    return vertices, faces, labels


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
