"""Shared validation for Gmsh MSH4 volume meshes used by STL-to-Gmsh cases."""
from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

from grid.stl_to_gmsh.converter import inspect_msh4

PhysicalGroup = tuple[int, str]


def validate_mesh_summary(
    summary: dict,
    expected_groups: Iterable[PhysicalGroup],
    *,
    require_tetrahedra: bool = True,
    require_boundary_triangles: bool = True,
) -> dict:
    """Validate Physical Groups and required volume/boundary element families."""
    expected = set(expected_groups)
    actual = {
        (item["dimension"], item["name"])
        for item in summary.get("physical_groups", [])
    }
    if actual != expected:
        raise RuntimeError(
            f"Physical Groups {sorted(actual)} do not match {sorted(expected)}"
        )

    counts = {
        (item["dimension"], item["name"]): item.get("element_count", 0)
        for item in summary.get("physical_groups", [])
    }
    empty = sorted(
        f"{dimension}:{name}"
        for dimension, name in expected
        if counts.get((dimension, name), 0) <= 0
    )
    if empty:
        raise RuntimeError(f"Required Physical Groups contain no elements: {empty}")

    if require_tetrahedra and summary.get("tetrahedron_elements", 0) <= 0:
        raise RuntimeError("Volume mesh contains no TETRA_4 elements")
    if require_boundary_triangles and summary.get("triangle_elements", 0) <= 0:
        raise RuntimeError("Volume mesh contains no boundary TRI_3 elements")
    return summary


def validate_msh4_mesh(
    path: Path | str,
    expected_groups: Iterable[PhysicalGroup],
    *,
    require_tetrahedra: bool = True,
    require_boundary_triangles: bool = True,
) -> dict:
    """Read an MSH4 file and apply the shared volume-mesh contract."""
    return validate_mesh_summary(
        inspect_msh4(Path(path)),
        expected_groups,
        require_tetrahedra=require_tetrahedra,
        require_boundary_triangles=require_boundary_triangles,
    )
