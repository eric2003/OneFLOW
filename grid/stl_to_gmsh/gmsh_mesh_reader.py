"""Shared ASCII Gmsh MSH 2.2 reader for T-junction geometry providers.

MSH 4.1 will be added behind this API later; provider validation and the
returned node/physical-surface-group representation will remain unchanged.
"""
from __future__ import annotations

from pathlib import Path
from typing import Iterable

Point = tuple[float, float, float]
Triangle = tuple[int, int, int]
Nodes = dict[int, Point]
SurfaceGroups = dict[str, list[Triangle]]
_SURFACE_ELEMENT_TYPES = {2, 3, 9, 10, 16, 20, 21, 22, 23, 24, 25}


def read_msh2_surface(
    path: Path, required_groups: Iterable[str],
) -> tuple[Nodes, SurfaceGroups]:
    """Read MSH 2.2 ASCII nodes and TRI_3 physical surface groups."""
    path = Path(path)
    lines = path.read_text(encoding="utf-8", errors="strict").splitlines()
    required = tuple(required_groups)
    if not required or len(set(required)) != len(required):
        raise ValueError("required_groups must contain unique physical group names")

    sections: dict[str, tuple[int, int]] = {}
    index = 0
    while index < len(lines):
        marker = lines[index].strip()
        if marker.startswith("$") and not marker.startswith("$End"):
            end_marker = "$End" + marker[1:]
            try:
                end = lines.index(end_marker, index + 1)
            except ValueError as error:
                raise ValueError(f"MSH2 section {marker} has no {end_marker}") from error
            sections[marker] = (index + 1, end)
            index = end + 1
        else:
            index += 1

    if "$MeshFormat" not in sections:
        raise ValueError("MSH file is missing the $MeshFormat section")
    start, end = sections["$MeshFormat"]
    fmt = lines[start].split() if start < end else []
    if len(fmt) != 3 or fmt[0] != "2.2" or fmt[1] != "0":
        version = fmt[0] if fmt else "unknown"
        raise ValueError(
            f"Only ASCII Gmsh MSH 2.2 is supported by this reader; found {version}"
        )
    if fmt[2] != "8":
        raise ValueError(f"Unsupported MSH2 floating-point data size: {fmt[2]}")

    physical_names: dict[tuple[int, int], str] = {}
    if "$PhysicalNames" in sections:
        start, end = sections["$PhysicalNames"]
        count = int(lines[start].strip())
        if start + count + 1 != end:
            raise ValueError("MSH2 PhysicalNames count does not match its section")
        for line in lines[start + 1:end]:
            dim, tag, name = line.split(maxsplit=2)
            physical_names[(int(dim), int(tag))] = name.strip().strip('"')

    if "$Nodes" not in sections:
        raise ValueError(f"No nodes were found in Gmsh surface mesh: {path}")
    start, end = sections["$Nodes"]
    count = int(lines[start].strip())
    if start + count + 1 != end:
        raise ValueError("MSH2 Nodes count does not match its section")
    nodes: Nodes = {}
    for line in lines[start + 1:end]:
        fields = line.split()
        if len(fields) != 4:
            raise ValueError(f"Invalid MSH2 node record: {line!r}")
        node_id = int(fields[0])
        if node_id in nodes:
            raise ValueError(f"Duplicate MSH2 node tag: {node_id}")
        nodes[node_id] = (float(fields[1]), float(fields[2]), float(fields[3]))
    if not nodes:
        raise ValueError(f"No nodes were found in Gmsh surface mesh: {path}")

    if "$Elements" not in sections:
        raise ValueError("MSH file is missing the $Elements section")
    start, end = sections["$Elements"]
    count = int(lines[start].strip())
    if start + count + 1 != end:
        raise ValueError("MSH2 Elements count does not match its section")
    groups: SurfaceGroups = {name: [] for name in required}
    for line in lines[start + 1:end]:
        fields = list(map(int, line.split()))
        if len(fields) < 3:
            raise ValueError(f"Invalid MSH2 element record: {line!r}")
        element_type, tag_count = fields[1], fields[2]
        if tag_count < 0 or len(fields) < 3 + tag_count:
            raise ValueError(f"Invalid MSH2 element tags: {line!r}")
        physical_tag = fields[3] if tag_count else None
        group_name = (
            physical_names.get((2, physical_tag))
            if physical_tag is not None else None
        )
        if group_name not in groups:
            continue
        if element_type not in _SURFACE_ELEMENT_TYPES:
            continue
        if element_type != 2:
            raise ValueError(
                f"Physical surface group {group_name!r} contains an unsupported "
                f"MSH2 surface element type {element_type}; expected TRI_3"
            )
        node_ids = fields[3 + tag_count:]
        if len(node_ids) != 3:
            raise ValueError(
                f"Physical surface group {group_name!r} contains a non-TRI_3 element"
            )
        missing = [node_id for node_id in node_ids if node_id not in nodes]
        if missing:
            raise ValueError(
                f"Physical surface group {group_name!r} references missing nodes: {missing}"
            )
        groups[group_name].append(tuple(node_ids))

    empty = {name: len(faces) for name, faces in groups.items() if not faces}
    if empty:
        raise ValueError(f"One or more required MSH2 Physical Surface groups are empty: {empty}")
    return nodes, groups
