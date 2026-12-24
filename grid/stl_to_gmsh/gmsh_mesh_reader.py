"""Strict required-Physical-Surface views over the shared Gmsh MSH parser."""
from __future__ import annotations

from pathlib import Path
from typing import Iterable

from grid.stl_to_gmsh.gmsh_msh import GmshMshError, read_surface_triangles

Point = tuple[float, float, float]
Triangle = tuple[int, int, int]
Nodes = dict[int, Point]
SurfaceGroups = dict[str, list[Triangle]]


def _required_groups(required_groups: Iterable[str]) -> tuple[str, ...]:
    required = tuple(required_groups)
    if not required or len(set(required)) != len(required):
        raise ValueError("required_groups must contain unique physical group names")
    if any(not isinstance(name, str) or not name.strip() for name in required):
        raise ValueError("required_groups must contain unique physical group names")
    return required


def _mesh_version(path: Path) -> str:
    lines = Path(path).read_text(encoding="utf-8", errors="strict").splitlines()
    if len(lines) < 2 or lines[0].strip() != "$MeshFormat":
        raise ValueError("MSH file is missing its MeshFormat header")
    fields = lines[1].split()
    return fields[0] if fields else "unknown"


def read_msh_surface(
    path: Path, required_groups: Iterable[str]
) -> tuple[Nodes, SurfaceGroups]:
    """Read required TRI_3 physical surfaces from ASCII MSH 4.1 or legacy MSH 2.2."""
    required = _required_groups(required_groups)
    try:
        nodes, parsed_groups, version = read_surface_triangles(
            Path(path), required_groups=required
        )
    except GmshMshError as error:
        if "only ASCII Gmsh MSH files are supported" in str(error):
            version = _mesh_version(path)
            if version == "2.2":
                raise ValueError(
                    "Only ASCII Gmsh MSH 2.2 is supported by this reader; found 2.2"
                ) from error
        raise ValueError(str(error)) from error

    groups: SurfaceGroups = {
        name: list(parsed_groups.get(name, ())) for name in required
    }
    empty = {name: len(faces) for name, faces in groups.items() if not faces}
    if empty:
        label = "MSH2" if version == "2.2" else f"MSH{version}"
        raise ValueError(
            f"One or more required {label} Physical Surface groups are empty: {empty}"
        )
    return nodes, groups


def read_msh2_surface(path: Path, required_groups: Iterable[str]) -> tuple[Nodes, SurfaceGroups]:
    """Compatibility entry point restricted to ASCII MSH 2.2."""
    nodes, groups = read_msh_surface(path, required_groups)
    version = _mesh_version(path)
    if version != "2.2":
        raise ValueError(
            f"Only ASCII Gmsh MSH 2.2 is supported by this reader; found {version}"
        )
    return nodes, groups


def read_msh41_surface(path: Path, required_groups: Iterable[str]) -> tuple[Nodes, SurfaceGroups]:
    """Compatibility entry point restricted to ASCII MSH 4.1."""
    nodes, groups = read_msh_surface(path, required_groups)
    version = _mesh_version(path)
    if version != "4.1":
        raise ValueError(
            f"Only ASCII Gmsh MSH 4.1 is supported by this reader; found {version}"
        )
    return nodes, groups
