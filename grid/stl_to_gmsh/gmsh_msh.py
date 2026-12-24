"""Read ASCII Gmsh MSH files for named surface export.

MSH 4.1 is preferred; MSH 2.x ASCII is supported for legacy interoperability.
Only first-order TRI_3 elements are exported, while other common element
families are parsed and skipped.
"""
from __future__ import annotations
import math
import shlex
from pathlib import Path


class GmshMshError(ValueError):
    """Raised when an ASCII Gmsh mesh cannot be read safely."""


_ELEMENT_NODE_COUNTS = {
    1: 2, 2: 3, 3: 4, 4: 4, 5: 8, 6: 6, 7: 5, 8: 3, 9: 6,
    10: 9, 11: 10, 12: 27, 13: 18, 14: 14, 15: 1, 16: 8,
    17: 20, 18: 15, 19: 13, 20: 9, 21: 10, 22: 12, 23: 15,
    24: 15, 25: 21, 26: 4, 27: 5, 28: 6, 29: 20, 30: 35, 31: 56,
}


def _integer(tokens: list[str], pos: int, field: str) -> tuple[int, int]:
    if pos >= len(tokens):
        raise GmshMshError(f"truncated MSH {field}")
    try:
        return int(tokens[pos]), pos + 1
    except ValueError as exc:
        raise GmshMshError(f"invalid MSH {field}: {tokens[pos]!r}") from exc


def _section(tokens: list[str], name: str) -> int:
    try:
        return tokens.index("$" + name) + 1
    except ValueError as exc:
        raise GmshMshError(f"MSH file is missing section {name}") from exc


def _end(tokens: list[str], pos: int, name: str) -> None:
    if pos >= len(tokens) or tokens[pos] != "$End" + name:
        raise GmshMshError(f"malformed MSH {name} section terminator")


def _physical_names(tokens: list[str]) -> dict[tuple[int, int], str]:
    result = {}
    if "$PhysicalNames" not in tokens:
        return result
    pos = _section(tokens, "PhysicalNames")
    count, pos = _integer(tokens, pos, "physical-name count")
    if count < 0:
        raise GmshMshError("negative physical-name count")
    for _ in range(count):
        dim, pos = _integer(tokens, pos, "physical-name dimension")
        tag, pos = _integer(tokens, pos, "physical-name tag")
        if pos >= len(tokens):
            raise GmshMshError("truncated physical-name record")
        name = tokens[pos]
        pos += 1
        if dim not in (0, 1, 2, 3) or tag <= 0 or not name:
            raise GmshMshError("invalid physical-name record")
        if (dim, tag) in result:
            raise GmshMshError(f"duplicate physical-name record {(dim, tag)}")
        result[(dim, tag)] = name
    _end(tokens, pos, "PhysicalNames")
    return result


def _msh4_entities(tokens: list[str]) -> dict[tuple[int, int], list[int]]:
    pos = _section(tokens, "Entities")
    counts = []
    for _ in range(4):
        count, pos = _integer(tokens, pos, "entity count")
        if count < 0:
            raise GmshMshError("negative entity count")
        counts.append(count)
    result = {}
    for dim, count in enumerate(counts):
        for _ in range(count):
            tag, pos = _integer(tokens, pos, "entity tag")
            if tag <= 0:
                raise GmshMshError("invalid entity tag")
            for _ in range(3 if dim == 0 else 6):
                if pos >= len(tokens):
                    raise GmshMshError("truncated entity bounding box")
                pos += 1
            physical_count, pos = _integer(tokens, pos, "entity physical-tag count")
            if physical_count < 0:
                raise GmshMshError("negative entity physical-tag count")
            tags = []
            for _ in range(physical_count):
                value, pos = _integer(tokens, pos, "entity physical tag")
                if value <= 0:
                    raise GmshMshError("invalid entity physical tag")
                tags.append(value)
            if dim > 0:
                boundary_count, pos = _integer(tokens, pos, "entity boundary count")
                if boundary_count < 0:
                    raise GmshMshError("negative entity boundary count")
                pos += boundary_count
                if pos > len(tokens):
                    raise GmshMshError("truncated entity boundary list")
            result[(dim, tag)] = tags
    _end(tokens, pos, "Entities")
    return result


def _read_msh4(tokens: list[str], required_groups: set[str] | None = None):
    names = _physical_names(tokens)
    entities = _msh4_entities(tokens) if "$Entities" in tokens else {}
    pos = _section(tokens, "Nodes")
    blocks, pos = _integer(tokens, pos, "node block count")
    total, pos = _integer(tokens, pos, "node count")
    minimum, pos = _integer(tokens, pos, "minimum node tag")
    maximum, pos = _integer(tokens, pos, "maximum node tag")
    if blocks < 0 or total < 1 or minimum < 1 or maximum < minimum:
        raise GmshMshError("invalid MSH 4.1 node header")
    nodes = {}
    for _ in range(blocks):
        dim, pos = _integer(tokens, pos, "node entity dimension")
        entity, pos = _integer(tokens, pos, "node entity tag")
        parametric, pos = _integer(tokens, pos, "node parametric flag")
        count, pos = _integer(tokens, pos, "node block size")
        if dim not in (0, 1, 2, 3) or entity <= 0 or parametric not in (0, 1) or count < 0:
            raise GmshMshError("invalid MSH 4.1 node block")
        tags = []
        for _ in range(count):
            tag, pos = _integer(tokens, pos, "node tag")
            if tag <= 0 or tag in nodes or tag in tags:
                raise GmshMshError(f"duplicate or invalid node tag {tag}")
            tags.append(tag)
        for tag in tags:
            if pos + 3 > len(tokens):
                raise GmshMshError("truncated node coordinates")
            try:
                xyz = tuple(float(tokens[pos + axis]) for axis in range(3))
            except ValueError as exc:
                raise GmshMshError("invalid node coordinate") from exc
            pos += 3
            if not all(math.isfinite(value) for value in xyz):
                raise GmshMshError("non-finite node coordinate")
            nodes[tag] = xyz
            if parametric:
                pos += dim
                if pos > len(tokens):
                    raise GmshMshError("truncated parametric node coordinates")
    if len(nodes) != total or min(nodes) != minimum or max(nodes) != maximum:
        raise GmshMshError("node totals or tag range do not match MSH header")
    _end(tokens, pos, "Nodes")

    pos = _section(tokens, "Elements")
    blocks, pos = _integer(tokens, pos, "element block count")
    total, pos = _integer(tokens, pos, "element count")
    minimum, pos = _integer(tokens, pos, "minimum element tag")
    maximum, pos = _integer(tokens, pos, "maximum element tag")
    if blocks < 0 or total < 1 or minimum < 1 or maximum < minimum:
        raise GmshMshError("invalid MSH 4.1 element header")
    groups = {}
    seen = set()
    observed_min = observed_max = None
    observed = 0
    for _ in range(blocks):
        dim, pos = _integer(tokens, pos, "element entity dimension")
        entity, pos = _integer(tokens, pos, "element entity tag")
        element_type, pos = _integer(tokens, pos, "element type")
        count, pos = _integer(tokens, pos, "element block size")
        if dim not in (0, 1, 2, 3) or entity <= 0 or count < 0:
            raise GmshMshError("invalid MSH 4.1 element block")
        arity = _ELEMENT_NODE_COUNTS.get(element_type)
        if arity is None:
            raise GmshMshError(f"unsupported Gmsh element type {element_type}")
        group_names = [
            names[(dim, tag)] for tag in entities.get((dim, entity), [])
            if (dim, tag) in names
        ]
        selected_group_names = [
            name for name in group_names
            if required_groups is None or name in required_groups
        ]
        if dim == 2 and selected_group_names and element_type != 2:
            raise GmshMshError(
                f"unsupported MSH4 surface element type {element_type} in required Physical Surface"
            )
        for _ in range(count):
            element_tag, pos = _integer(tokens, pos, "element tag")
            if element_tag <= 0 or element_tag in seen:
                raise GmshMshError(f"duplicate or invalid element tag {element_tag}")
            seen.add(element_tag)
            observed_min = element_tag if observed_min is None else min(observed_min, element_tag)
            observed_max = element_tag if observed_max is None else max(observed_max, element_tag)
            node_tags = []
            for _ in range(arity):
                node_tag, pos = _integer(tokens, pos, "element node tag")
                if node_tag not in nodes:
                    raise GmshMshError(f"element references unknown node tag {node_tag}")
                node_tags.append(node_tag)
            if dim == 2 and element_type == 2:
                for name in group_names:
                    groups.setdefault(name, []).append(tuple(node_tags))
            observed += 1
    if observed != total or observed_min != minimum or observed_max != maximum:
        raise GmshMshError("element totals or tag range do not match MSH header")
    _end(tokens, pos, "Elements")
    return nodes, groups


def _read_msh2(tokens: list[str], required_groups: set[str] | None = None):
    names = _physical_names(tokens)
    pos = _section(tokens, "Nodes")
    count, pos = _integer(tokens, pos, "node count")
    if count < 0:
        raise GmshMshError("negative MSH Nodes count")
    nodes = {}
    for _ in range(count):
        if pos < len(tokens) and tokens[pos] == "$EndNodes":
            raise GmshMshError("MSH Nodes count does not match declared count")
        tag, pos = _integer(tokens, pos, "node tag")
        if pos + 3 > len(tokens):
            raise GmshMshError("truncated node record")
        try:
            xyz = tuple(float(tokens[pos + axis]) for axis in range(3))
        except ValueError as exc:
            raise GmshMshError("invalid node coordinate") from exc
        pos += 3
        if tag <= 0 or tag in nodes:
            raise GmshMshError(f"duplicate or invalid node tag {tag}")
        nodes[tag] = xyz
    _end(tokens, pos, "Nodes")

    pos = _section(tokens, "Elements")
    count, pos = _integer(tokens, pos, "element count")
    if count < 0:
        raise GmshMshError("negative MSH Elements count")
    groups = {}
    for _ in range(count):
        if pos < len(tokens) and tokens[pos] == "$EndElements":
            raise GmshMshError("MSH Elements count does not match declared count")
        _tag, pos = _integer(tokens, pos, "element tag")
        element_type, pos = _integer(tokens, pos, "element type")
        tag_count, pos = _integer(tokens, pos, "element tag count")
        if tag_count < 0 or pos + tag_count > len(tokens):
            raise GmshMshError("invalid element tag list")
        element_tags = []
        for _ in range(tag_count):
            value, pos = _integer(tokens, pos, "element tag value")
            element_tags.append(value)
        arity = _ELEMENT_NODE_COUNTS.get(element_type)
        if arity is None:
            raise GmshMshError(f"unsupported Gmsh element type {element_type}")
        name = names.get((2, element_tags[0])) if element_tags else None
        if (
            required_groups is not None
            and name in required_groups
            and element_type in {2, 3, 9, 10, 16, 20, 21, 22, 23, 24, 25}
            and element_type != 2
        ):
            raise GmshMshError(f"unsupported MSH2 surface element type {element_type}")
        node_tags = []
        for _ in range(arity):
            node_tag, pos = _integer(tokens, pos, "element node tag")
            if node_tag not in nodes:
                raise GmshMshError(f"element references unknown node tag {node_tag}")
            node_tags.append(node_tag)
        if element_type == 2 and name:
            groups.setdefault(name, []).append(tuple(node_tags))
    _end(tokens, pos, "Elements")
    return nodes, groups


def read_surface_triangles(path: Path, required_groups=None):
    """Return (node coordinates, named TRI_3 patches, MSH version)."""
    try:
        tokens = shlex.split(Path(path).read_text(encoding="utf-8"), comments=False, posix=True)
    except (OSError, UnicodeError, ValueError) as exc:
        raise GmshMshError(f"cannot read ASCII Gmsh mesh {path}: {exc}") from exc
    pos = _section(tokens, "MeshFormat")
    if pos + 3 > len(tokens):
        raise GmshMshError("truncated MeshFormat header")
    try:
        version, binary, data_size = float(tokens[pos]), int(tokens[pos + 1]), int(tokens[pos + 2])
    except ValueError as exc:
        raise GmshMshError("invalid MeshFormat header") from exc
    _end(tokens, pos + 3, "MeshFormat")
    if binary != 0 or data_size not in (4, 8):
        raise GmshMshError("only ASCII Gmsh MSH files are supported")
    if 4.1 <= version < 4.2:
        nodes, groups = _read_msh4(tokens, set(required_groups) if required_groups is not None else None)
        version_text = "4.1"
    elif 2.0 <= version < 3.0:
        nodes, groups = _read_msh2(tokens, set(required_groups) if required_groups is not None else None)
        version_text = f"{version:g}"
    else:
        raise GmshMshError(f"unsupported Gmsh MSH version {version:g}")
    if not nodes:
        raise GmshMshError("MSH surface mesh contains no nodes")
    return nodes, groups, version_text
