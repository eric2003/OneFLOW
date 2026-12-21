"""Shared ASCII Gmsh MSH 2.2/4.1 surface readers.

MSH 4.1 is the default generation format; both ASCII MSH 4.1 and MSH 2.2 remain supported by the readers.
Both readers return the same node-tag and physical-surface-group contract.
"""
from __future__ import annotations

from pathlib import Path
from typing import Iterable

Point = tuple[float, float, float]
Triangle = tuple[int, int, int]
Nodes = dict[int, Point]
SurfaceGroups = dict[str, list[Triangle]]
_SURFACE_ELEMENT_TYPES = {2, 3, 9, 10, 16, 20, 21, 22, 23, 24, 25}


def _sections(lines: list[str]) -> dict[str, list[str]]:
    result: dict[str, list[str]] = {}
    index = 0
    while index < len(lines):
        marker = lines[index].strip()
        if marker.startswith("$") and not marker.startswith("$End"):
            end_marker = "$End" + marker[1:]
            try:
                end = lines.index(end_marker, index + 1)
            except ValueError as error:
                raise ValueError(f"MSH section {marker} has no {end_marker}") from error
            result[marker] = lines[index + 1:end]
            index = end + 1
        else:
            index += 1
    return result


def _required_groups(required_groups: Iterable[str]) -> tuple[str, ...]:
    required = tuple(required_groups)
    if not required or len(set(required)) != len(required):
        raise ValueError("required_groups must contain unique physical group names")
    return required


def read_msh2_surface(path: Path, required_groups: Iterable[str]) -> tuple[Nodes, SurfaceGroups]:
    """Read MSH 2.2 ASCII nodes and TRI_3 physical surface groups."""
    path = Path(path)
    sections = _sections(path.read_text(encoding="utf-8", errors="strict").splitlines())
    required = _required_groups(required_groups)
    fmt = sections.get("$MeshFormat", [""])[0].split()
    if len(fmt) != 3 or fmt[0] != "2.2" or fmt[1:] != ["0", "8"]:
        version = fmt[0] if fmt else "unknown"
        raise ValueError(f"Only ASCII Gmsh MSH 2.2 is supported by this reader; found {version}")

    physical_names: dict[tuple[int, int], str] = {}
    names = sections.get("$PhysicalNames")
    if names:
        count = int(names[0])
        if len(names) != count + 1:
            raise ValueError("MSH2 PhysicalNames count does not match its section")
        for line in names[1:]:
            dim, tag, name = line.split(maxsplit=2)
            physical_names[(int(dim), int(tag))] = name.strip().strip('"')

    nodes_section = sections.get("$Nodes")
    if nodes_section is None:
        raise ValueError(f"No nodes were found in Gmsh surface mesh: {path}")
    count = int(nodes_section[0])
    if len(nodes_section) != count + 1:
        raise ValueError("MSH2 Nodes count does not match its section")
    nodes: Nodes = {}
    for line in nodes_section[1:]:
        fields = line.split()
        if len(fields) != 4:
            raise ValueError(f"Invalid MSH2 node record: {line!r}")
        node_id = int(fields[0])
        if node_id in nodes:
            raise ValueError(f"Duplicate MSH2 node tag: {node_id}")
        nodes[node_id] = (float(fields[1]), float(fields[2]), float(fields[3]))
    if not nodes:
        raise ValueError(f"No nodes were found in Gmsh surface mesh: {path}")

    elements = sections.get("$Elements")
    if elements is None:
        raise ValueError("MSH file is missing the $Elements section")
    count = int(elements[0])
    if len(elements) != count + 1:
        raise ValueError("MSH2 Elements count does not match its section")
    groups: SurfaceGroups = {name: [] for name in required}
    for line in elements[1:]:
        fields = list(map(int, line.split()))
        if len(fields) < 3:
            raise ValueError(f"Invalid MSH2 element record: {line!r}")
        element_type, tag_count = fields[1], fields[2]
        if tag_count < 0 or len(fields) < 3 + tag_count:
            raise ValueError(f"Invalid MSH2 element tags: {line!r}")
        physical_tag = fields[3] if tag_count else None
        group_name = physical_names.get((2, physical_tag)) if physical_tag is not None else None
        if group_name not in groups or element_type not in _SURFACE_ELEMENT_TYPES:
            continue
        if element_type != 2:
            raise ValueError(
                f"Physical surface group {group_name!r} contains an unsupported "
                f"MSH2 surface element type {element_type}; expected TRI_3"
            )
        node_ids = fields[3 + tag_count:]
        if len(node_ids) != 3:
            raise ValueError(f"Physical surface group {group_name!r} contains a non-TRI_3 element")
        missing = [node_id for node_id in node_ids if node_id not in nodes]
        if missing:
            raise ValueError(f"Physical surface group {group_name!r} references missing nodes: {missing}")
        groups[group_name].append(tuple(node_ids))
    _validate_groups(groups, "MSH2")
    return nodes, groups


def read_msh41_surface(path: Path, required_groups: Iterable[str]) -> tuple[Nodes, SurfaceGroups]:
    """Read MSH 4.1 ASCII nodes and TRI_3 entities mapped to Physical Surfaces."""
    path = Path(path)
    sections = _sections(path.read_text(encoding="utf-8", errors="strict").splitlines())
    required = _required_groups(required_groups)
    fmt = sections.get("$MeshFormat", [""])[0].split()
    if len(fmt) != 3 or fmt[0] != "4.1" or fmt[1] != "0" or fmt[2] not in {"4", "8"}:
        version = fmt[0] if fmt else "unknown"
        raise ValueError(f"Only ASCII Gmsh MSH 4.1 is supported by this reader; found {version}")

    physical_names: dict[tuple[int, int], str] = {}
    names = sections.get("$PhysicalNames")
    if names:
        count = int(names[0])
        if len(names) != count + 1:
            raise ValueError("MSH 4.1 PhysicalNames count does not match its section")
        for line in names[1:]:
            fields = line.split(maxsplit=2)
            if len(fields) != 3:
                raise ValueError(f"Invalid MSH 4.1 PhysicalName record: {line!r}")
            dim, tag = int(fields[0]), int(fields[1])
            name = fields[2].strip().strip('"')
            physical_names[(dim, tag)] = name

    entities = sections.get("$Entities")
    if entities is None:
        raise ValueError("MSH 4.1 file is missing the $Entities section")
    tokens = iter(" ".join(entities).split())
    entity_physical_tags: dict[tuple[int, int], list[int]] = {}
    # MSH 4.1 stores all four dimension counts on the first line. Read them
    # together before consuming any entity records; otherwise the volume
    # count is mistaken for the first surface entity tag.
    entity_counts = [int(next(tokens)) for _ in range(4)]
    for dim, count in enumerate(entity_counts):
        for _ in range(count):
            tag = int(next(tokens))
            for _axis in range(3 if dim == 0 else 6):
                next(tokens)
            physical_count = int(next(tokens))
            tags = [int(next(tokens)) for _ in range(physical_count)]
            if dim > 0:
                boundary_count = int(next(tokens))
                for _ in range(boundary_count):
                    next(tokens)
            entity_physical_tags[(dim, tag)] = tags

    node_section = sections.get("$Nodes")
    if node_section is None:
        raise ValueError("MSH 4.1 file is missing the $Nodes section")
    tokens = iter(" ".join(node_section).split())
    block_count, node_count = int(next(tokens)), int(next(tokens))
    minimum_tag, maximum_tag = int(next(tokens)), int(next(tokens))
    nodes: Nodes = {}
    for _ in range(block_count):
        dim, entity_tag, parametric, block_size = (int(next(tokens)) for _ in range(4))
        tags = [int(next(tokens)) for _ in range(block_size)]
        for node_tag in tags:
            xyz = tuple(float(next(tokens)) for _axis in range(3))
            for _axis in range(dim if parametric else 0):
                next(tokens)
            if node_tag in nodes:
                raise ValueError(f"Duplicate MSH 4.1 node tag: {node_tag}")
            nodes[node_tag] = xyz
    if len(nodes) != node_count or not nodes or min(nodes) != minimum_tag or max(nodes) != maximum_tag:
        raise ValueError("MSH 4.1 Nodes totals or tag range do not match the section header")

    element_section = sections.get("$Elements")
    if element_section is None:
        raise ValueError("MSH 4.1 file is missing the $Elements section")
    tokens = iter(" ".join(element_section).split())
    block_count, element_count = int(next(tokens)), int(next(tokens))
    minimum_tag, maximum_tag = int(next(tokens)), int(next(tokens))
    groups: SurfaceGroups = {name: [] for name in required}
    seen_elements: set[int] = set()
    for _ in range(block_count):
        dim, entity_tag, element_type, block_size = (int(next(tokens)) for _ in range(4))
        arity = {2: 3}.get(element_type)
        physical_tags = entity_physical_tags.get((dim, entity_tag), [])
        group_names = {physical_names.get((dim, tag)) for tag in physical_tags}
        selected = dim == 2 and bool(group_names.intersection(groups))
        if selected and element_type != 2:
            raise ValueError("Requested MSH 4.1 Physical Surface contains a non-TRI_3 element")
        for _ in range(block_size):
            element_tag = int(next(tokens))
            if element_tag in seen_elements:
                raise ValueError(f"Duplicate MSH 4.1 element tag: {element_tag}")
            seen_elements.add(element_tag)
            node_ids = [int(next(tokens)) for _node in range(arity or _element_arity(element_type))]
            if selected:
                missing = [node_id for node_id in node_ids if node_id not in nodes]
                if missing:
                    raise ValueError(f"MSH 4.1 surface element references missing nodes: {missing}")
                for name in group_names.intersection(groups):
                    groups[name].append(tuple(node_ids))
    if len(seen_elements) != element_count or not seen_elements or min(seen_elements) != minimum_tag or max(seen_elements) != maximum_tag:
        raise ValueError("MSH 4.1 Elements totals or tag range do not match the section header")
    _validate_groups(groups, "MSH4.1")
    return nodes, groups


def _element_arity(element_type: int) -> int:
    arities = {1: 2, 3: 4, 4: 4, 5: 8, 6: 6, 7: 5, 8: 3, 9: 6, 10: 9,
               11: 10, 12: 27, 13: 18, 14: 14, 15: 1, 16: 8, 17: 20,
               18: 15, 19: 13, 20: 9, 21: 10, 22: 12, 23: 15, 24: 15,
               25: 21, 26: 4, 27: 5, 28: 6, 29: 20, 30: 35, 31: 56}
    try:
        return arities[element_type]
    except KeyError as error:
        raise ValueError(f"Unsupported Gmsh element type {element_type}") from error


def _validate_groups(groups: SurfaceGroups, version: str) -> None:
    empty = {name: len(faces) for name, faces in groups.items() if not faces}
    if empty:
        raise ValueError(f"One or more required {version} Physical Surface groups are empty: {empty}")


def read_msh_surface(path: Path, required_groups: Iterable[str]) -> tuple[Nodes, SurfaceGroups]:
    """Read supported ASCII MSH 2.2 or 4.1 automatically from its MeshFormat header."""
    first = Path(path).read_text(encoding="utf-8", errors="strict").splitlines()
    if len(first) < 2:
        raise ValueError("MSH file is truncated before its MeshFormat version")
    version = first[1].split()[0]
    if version == "2.2":
        return read_msh2_surface(path, required_groups)
    if version == "4.1":
        return read_msh41_surface(path, required_groups)
    raise ValueError(f"Unsupported ASCII Gmsh MSH version: {version}")
