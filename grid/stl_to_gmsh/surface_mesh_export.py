"""Shared Gmsh MSH surface-region parsing and deterministic binary-STL export.

Geometry-specific runners own their geometry manifests and route semantics.
This module owns the geometry-independent conversion of named TRI_3 physical
surfaces from ASCII MSH 4.1 (preferred) or legacy MSH 2.x into STL artifacts.
"""
from __future__ import annotations

import hashlib
import json
import math
import struct
from pathlib import Path
from typing import Iterable

from grid.stl_to_gmsh.gmsh_msh import GmshMshError, read_surface_triangles


def sha256_file(path: Path) -> str:
    """Return the SHA-256 digest of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_msh_surface_regions(
    path: Path, region_names: Iterable[str]
) -> tuple[dict[int, tuple[float, float, float]], dict[str, list[tuple[int, int, int]]]]:
    """Read named TRI_3 physical regions from an ASCII MSH 4.1 or legacy MSH 2.x file."""
    requested = tuple(region_names)
    if not requested or len(set(requested)) != len(requested):
        raise ValueError("region_names must contain unique, non-empty names")
    if any(not isinstance(name, str) or not name.strip() for name in requested):
        raise ValueError("region_names must contain unique, non-empty names")

    try:
        nodes, parsed_groups, version = read_surface_triangles(Path(path), required_groups=requested)
    except (GmshMshError, OSError, UnicodeError) as error:
        raise ValueError(f"Cannot read Gmsh surface mesh {path}: {error}") from error

    grouped: dict[str, list[tuple[int, int, int]]] = {
        name: list(parsed_groups.get(name, ())) for name in requested
    }
    for name, faces in grouped.items():
        for face in faces:
            if len(face) != 3:
                raise ValueError(
                    f"Physical surface {name!r} in MSH {version} contains a non-TRI_3 element"
                )
            missing = [node_id for node_id in face if node_id not in nodes]
            if missing:
                raise ValueError(
                    f"Physical surface {name!r} references missing nodes: {missing}"
                )

    empty = [name for name, faces in grouped.items() if not faces]
    if empty:
        counts = {name: len(faces) for name, faces in grouped.items()}
        raise ValueError(
            f"Gmsh MSH {version} is missing named regions {empty}: {counts}"
        )
    return nodes, grouped


def write_binary_stl(
    path: Path,
    nodes: dict[int, tuple[float, float, float]],
    faces: Iterable[tuple[int, int, int]],
    label: str,
    *,
    header_prefix: str = "OneFLOW surface",
) -> None:
    """Write TRI_3 faces as a deterministic binary STL."""
    triangles = list(faces)
    if not triangles:
        raise ValueError("Cannot write an empty binary STL surface")
    path.parent.mkdir(parents=True, exist_ok=True)
    header = f"{header_prefix}: {label}".encode("ascii", errors="replace")[:80]
    with path.open("wb") as stream:
        stream.write(header.ljust(80, b"\0"))
        stream.write(struct.pack("<I", len(triangles)))
        for face in triangles:
            if len(face) != 3:
                raise ValueError("Binary STL faces must contain exactly three node ids")
            try:
                a, b, c = (nodes[node_id] for node_id in face)
            except KeyError as error:
                raise ValueError(f"Binary STL face references missing node {error.args[0]}") from error
            ab = tuple(b[axis] - a[axis] for axis in range(3))
            ac = tuple(c[axis] - a[axis] for axis in range(3))
            normal = (
                ab[1] * ac[2] - ab[2] * ac[1],
                ab[2] * ac[0] - ab[0] * ac[2],
                ab[0] * ac[1] - ab[1] * ac[0],
            )
            length = math.sqrt(sum(value * value for value in normal))
            if length:
                normal = tuple(value / length for value in normal)
            stream.write(struct.pack("<12fH", *normal, *a, *b, *c, 0))


def export_msh_surface_regions(
    surface_mesh: Path,
    output_stl: Path,
    region_names: Iterable[str],
    *,
    header_prefix: str,
) -> dict:
    """Export a closed STL, one STL per named region, and a hashed manifest."""
    names = tuple(region_names)
    nodes, grouped = read_msh_surface_regions(surface_mesh, names)
    all_faces = [face for name in names for face in grouped[name]]
    write_binary_stl(output_stl, nodes, all_faces, "closed-fluid-domain", header_prefix=header_prefix)

    records = {}
    for name in names:
        faces = grouped[name]
        patch = output_stl.parent / f"{output_stl.stem}.{name}.stl"
        write_binary_stl(patch, nodes, faces, name, header_prefix=header_prefix)
        records[name] = {
            "file": patch.name,
            "sha256": sha256_file(patch),
            "triangle_count": len(faces),
        }
    manifest = {
        "schema": "oneflow.stl-surface-regions",
        "version": 1,
        "closed_surface_sha256": sha256_file(output_stl),
        "regions": records,
    }
    manifest_path = output_stl.parent / "region_manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    return {
        "grouped_faces": grouped,
        "region_manifest_path": manifest_path,
        "region_triangle_counts": {name: len(grouped[name]) for name in names},
        "closed_surface_sha256": manifest["closed_surface_sha256"],
    }


# Compatibility aliases: existing geometry runners can migrate independently
# without keeping a second MSH2-specific parser implementation.
read_msh2_surface_regions = read_msh_surface_regions
export_msh2_surface_regions = export_msh_surface_regions
