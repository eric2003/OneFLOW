"""Geometry-independent STL region export for three-port T-junction surfaces.

Geometry providers own construction, triangulation and analytic validation.
This module owns only the common port-role mapping and STL region artifacts.
"""
from __future__ import annotations

import hashlib
import json
import math
import struct
from pathlib import Path
from typing import Mapping, Sequence

Point = tuple[float, float, float]
Triangle = tuple[Point, Point, Point]

PORT_IDENTITIES = ("main_left", "main_right", "branch")
OPERATING_MODES = {
    "main_left_branch_inlets": {
        "main_left": ("inflow", "main_left_inflow"),
        "main_right": ("outflow", "main_right_outflow"),
        "branch": ("inflow", "branch_inflow"),
    },
    "main_inlets": {
        "main_left": ("inflow", "main_left_inflow"),
        "main_right": ("inflow", "main_right_inflow"),
        "branch": ("outflow", "branch_outflow"),
    },
    "branch_inlet": {
        "main_left": ("outflow", "main_left_outflow"),
        "main_right": ("outflow", "main_right_outflow"),
        "branch": ("inflow", "branch_inflow"),
    },
}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _validated_triangles(name: str, triangles: Sequence[Triangle]) -> list[Triangle]:
    result: list[Triangle] = []
    for index, triangle in enumerate(triangles):
        if len(triangle) != 3:
            raise ValueError(f"{name} triangle {index} must contain exactly three points")
        points = []
        for point in triangle:
            if len(point) != 3 or not all(math.isfinite(float(value)) for value in point):
                raise ValueError(f"{name} triangle {index} contains an invalid point")
            points.append(tuple(float(value) for value in point))
        a, b, c = points
        ab = tuple(b[axis] - a[axis] for axis in range(3))
        ac = tuple(c[axis] - a[axis] for axis in range(3))
        cross = (
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        )
        if sum(value * value for value in cross) <= 0.0:
            raise ValueError(f"{name} triangle {index} is degenerate")
        result.append((points[0], points[1], points[2]))
    if not result:
        raise ValueError(f"{name} must contain at least one triangle")
    return result


def write_binary_stl(path: Path, triangles: Sequence[Triangle], label: str) -> None:
    """Write a validated triangle collection as binary STL."""
    faces = _validated_triangles(label, triangles)
    path.parent.mkdir(parents=True, exist_ok=True)
    header = f"OneFLOW T-junction {label}".encode("ascii", errors="replace")[:80]
    with path.open("wb") as stream:
        stream.write(header.ljust(80, b"\0"))
        stream.write(struct.pack("<I", len(faces)))
        for a, b, c in faces:
            ab = tuple(b[axis] - a[axis] for axis in range(3))
            ac = tuple(c[axis] - a[axis] for axis in range(3))
            normal = (
                ab[1] * ac[2] - ab[2] * ac[1],
                ab[2] * ac[0] - ab[0] * ac[2],
                ab[0] * ac[1] - ab[1] * ac[0],
            )
            length = math.sqrt(sum(value * value for value in normal))
            normal = tuple(value / length for value in normal)
            stream.write(struct.pack("<12fH", *normal, *a, *b, *c, 0))


def map_port_regions(
    wall_faces: Sequence[Triangle],
    port_faces: Mapping[str, Sequence[Triangle]],
    operating_mode: str,
) -> tuple[dict[str, list[Triangle]], dict[str, tuple[str, list[Triangle]]]]:
    """Map stable geometric port identities to operating-mode boundary roles."""
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    missing = set(PORT_IDENTITIES) - set(port_faces)
    extra = set(port_faces) - set(PORT_IDENTITIES)
    if missing or extra:
        raise ValueError(
            f"Port identities must be exactly {PORT_IDENTITIES}; "
            f"missing={sorted(missing)}, extra={sorted(extra)}"
        )

    wall = _validated_triangles("wall", wall_faces)
    ports = {
        name: _validated_triangles(name, port_faces[name])
        for name in PORT_IDENTITIES
    }
    regions: dict[str, list[Triangle]] = {
        "wall": wall, "inflow": [], "outflow": [],
    }
    subregions: dict[str, tuple[str, list[Triangle]]] = {}
    for port_name, (region_name, subregion_name) in OPERATING_MODES[operating_mode].items():
        faces = ports[port_name]
        regions[region_name].extend(faces)
        subregions[subregion_name] = (region_name, faces)
    return regions, subregions


def export_pipe_tee_surface_regions(
    output: Path,
    wall_faces: Sequence[Triangle],
    port_faces: Mapping[str, Sequence[Triangle]],
    operating_mode: str,
    *,
    additional_subregions: Mapping[str, Sequence[Triangle]] | None = None,
) -> dict:
    """Write closed STL, aggregate regions, named ports and a checksum manifest.

    Additional subregions are optional geometry-provider annotations (for
    example, Square Duct's coplanar wall patches). They never alter the
    aggregate wall/inflow/outflow partition.
    """
    output = output.expanduser().resolve()
    if output.suffix.lower() != ".stl":
        raise ValueError("T-junction output must use the .stl extension")
    regions, port_subregions = map_port_regions(wall_faces, port_faces, operating_mode)
    subregions = dict(port_subregions)
    for name, faces in (additional_subregions or {}).items():
        if not name or name in subregions or name in regions:
            raise ValueError(f"Duplicate or empty subregion name: {name!r}")
        if not name.startswith("wall_"):
            raise ValueError(f"Additional geometry subregions must use the wall_ prefix: {name}")
        subregions[name] = ("wall", _validated_triangles(name, faces))

    all_faces = regions["wall"] + regions["inflow"] + regions["outflow"]
    write_binary_stl(output, all_faces, "closed-fluid-domain")
    region_records = {}
    for name, faces in regions.items():
        patch = output.parent / f"{output.stem}.{name}.stl"
        write_binary_stl(patch, faces, name)
        region_records[name] = {
            "file": patch.name,
            "sha256": sha256_file(patch),
            "triangle_count": len(faces),
        }

    subregion_records = {}
    for name, (parent_region, faces) in subregions.items():
        patch = output.parent / f"{output.stem}.{name}.stl"
        write_binary_stl(patch, faces, name)
        subregion_records[name] = {
            "file": patch.name,
            "sha256": sha256_file(patch),
            "triangle_count": len(faces),
            "parent_region": parent_region,
        }

    manifest_path = output.parent / "region_manifest.json"
    manifest = {
        "schema": "oneflow.stl-surface-regions",
        "version": 1,
        "closed_surface_sha256": sha256_file(output),
        "regions": region_records,
        "subregions": subregion_records,
    }
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return {
        "stl": output,
        "region_manifest": manifest_path,
        "regions": regions,
        "subregions": subregions,
        "surface": {
            "triangle_count": len(all_faces),
            "region_triangle_counts": {
                name: len(faces) for name, faces in regions.items()
            },
            "port_subregion_triangle_counts": {
                name: len(faces) for name, (_parent, faces) in port_subregions.items()
            },
        },
    }
