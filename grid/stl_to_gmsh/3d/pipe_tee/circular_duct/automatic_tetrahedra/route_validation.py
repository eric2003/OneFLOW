"""Narrow MSH4 acceptance checks for Circular T-junction route adapters.

This module intentionally imports no route-generation or remeshing algorithms.
It is safe for the native C++ OCC workflow to use as verification-only glue.
"""
from __future__ import annotations

from pathlib import Path

from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.pipe_tee_surface_regions import OPERATING_MODES

EXPECTED_STL_GROUPS = {
    (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain"),
}


def expected_native_groups(mode: str) -> set[tuple[int, str]]:
    """Return the exact MSH4 Physical Groups for a native OCC route."""
    if mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {mode}")
    groups = {(2, "wall"), (3, "fluid_domain")}
    groups.update(
        (2, subregion)
        for _region, subregion in OPERATING_MODES[mode].values()
    )
    return groups


def validate_mesh(mesh: Path, route: str, mode: str) -> dict:
    """Validate route-specific Physical Groups and TRI_3/TETRA_4 elements."""
    if route not in {"occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"}:
        raise ValueError(f"Unsupported Circular T-junction route: {route}")
    if mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {mode}")
    if not mesh.is_file() or mesh.stat().st_size == 0:
        raise RuntimeError(f"{route} did not produce a non-empty mesh: {mesh}")

    summary = inspect_msh4(mesh)
    actual = {
        (item["dimension"], item["name"])
        for item in summary["physical_groups"]
    }
    expected = expected_native_groups(mode) if route == "occ_native" else EXPECTED_STL_GROUPS
    if actual != expected:
        raise RuntimeError(
            f"{route} Physical Groups {sorted(actual)} do not match {sorted(expected)}"
        )
    counts = {
        (item["dimension"], item["name"]): item.get("element_count", 0)
        for item in summary["physical_groups"]
    }
    empty = sorted(
        f"{dimension}:{name}" for dimension, name in expected
        if counts.get((dimension, name), 0) <= 0
    )
    if empty:
        raise RuntimeError(f"{route} has empty Physical Groups: {empty}")
    if summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
        raise RuntimeError(
            f"{route} must contain TETRA_4 volume and TRI_3 boundary elements"
        )
    return summary
