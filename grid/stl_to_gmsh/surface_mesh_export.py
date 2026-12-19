"""Shared Gmsh MSH2 surface-region parsing and binary STL export.

Geometry-specific runners own their geometry manifests and route semantics.
This module owns the repeated, geometry-independent conversion of named
MSH2 TRI_3 physical surfaces into a closed STL and per-region STL artifacts.
"""
from __future__ import annotations

import hashlib
import json
import math
import struct
from pathlib import Path
from typing import Iterable


def sha256_file(path: Path) -> str:
    """Return the SHA-256 digest of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_msh2_surface_regions(
    path: Path, region_names: Iterable[str]
) -> tuple[dict[int, tuple[float, float, float]], dict[str, list[tuple[int, int, int]]]]:
    """Read named physical TRI_3 regions from an ASCII Gmsh MSH2 surface mesh."""
    requested = tuple(region_names)
    if not requested or len(set(requested)) != len(requested):
        raise ValueError("region_names must contain unique, non-empty names")
    if any(not isinstance(name, str) or not name.strip() for name in requested):
        raise ValueError("region_names must contain unique, non-empty names")

    lines = path.read_text(encoding="utf-8", errors="strict").splitlines()
    physical_names: dict[tuple[int, int], str] = {}
    nodes: dict[int, tuple[float, float, float]] = {}
    grouped = {name: [] for name in requested}
    index = 0
    while index < len(lines):
        marker = lines[index].strip()
        if marker == "$PhysicalNames":
            count = int(lines[index + 1])
            end = index + 2 + count
            if end >= len(lines) or lines[end].strip() != "$EndPhysicalNames":
                raise ValueError("Malformed MSH2 PhysicalNames section")
            for line in lines[index + 2:end]:
                dimension, tag, name = line.split(maxsplit=2)
                physical_names[(int(dimension), int(tag))] = name.strip().strip('"')
            index = end + 1
        elif marker == "$Nodes":
            count = int(lines[index + 1])
            end = index + 2 + count
            if end >= len(lines) or lines[end].strip() != "$EndNodes":
                raise ValueError("Malformed MSH2 Nodes section")
            for line in lines[index + 2:end]:
                fields = line.split()
                if len(fields) != 4:
                    raise ValueError("Malformed MSH2 node record")
                node_id = int(fields[0])
                if node_id in nodes:
                    raise ValueError(f"Duplicate MSH2 node id: {node_id}")
                nodes[node_id] = tuple(map(float, fields[1:4]))
            index = end + 1
        elif marker == "$Elements":
            count = int(lines[index + 1])
            end = index + 2 + count
            if end >= len(lines) or lines[end].strip() != "$EndElements":
                raise ValueError("Malformed MSH2 Elements section")
            for line in lines[index + 2:end]:
                fields = list(map(int, line.split()))
                if len(fields) < 3:
                    raise ValueError("Malformed MSH2 element record")
                element_type, tag_count = fields[1], fields[2]
                if tag_count < 1 or len(fields) < 3 + tag_count:
                    raise ValueError("Malformed MSH2 element tags")
                if element_type != 2:
                    continue
                physical_tag = fields[3]
                name = physical_names.get((2, physical_tag))
                if name not in grouped:
                    continue
                node_ids = tuple(fields[3 + tag_count:])
                if len(node_ids) != 3:
                    raise ValueError(
                        f"Physical surface {name!r} contains a non-TRI_3 element"
                    )
                missing_nodes = [node_id for node_id in node_ids if node_id not in nodes]
                if missing_nodes:
                    raise ValueError(
                        f"Physical surface {name!r} references missing nodes: {missing_nodes}"
                    )
                grouped[name].append(node_ids)
            index = end + 1
        else:
            index += 1

    if not nodes:
        raise ValueError("OCC surface MSH2 contains no nodes")
    empty = [name for name, faces in grouped.items() if not faces]
    if empty:
        counts = {name: len(faces) for name, faces in grouped.items()}
        raise ValueError(f"OCC surface MSH2 is missing named regions {empty}: {counts}")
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


def export_msh2_surface_regions(
    surface_mesh: Path,
    output_stl: Path,
    region_names: Iterable[str],
    *,
    header_prefix: str,
) -> dict:
    """Export a closed STL, one STL per named region, and a hashed manifest."""
    names = tuple(region_names)
    nodes, grouped = read_msh2_surface_regions(surface_mesh, names)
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
        json.dumps(manifest, indent=2, sort_keys=True) + "\\n",
        encoding="utf-8",
        newline="\\n",
    )
    return {
        "grouped_faces": grouped,
        "region_manifest_path": manifest_path,
        "region_triangle_counts": {name: len(grouped[name]) for name in names},
        "closed_surface_sha256": manifest["closed_surface_sha256"],
    }
