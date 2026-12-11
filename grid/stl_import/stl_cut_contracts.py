"""Typed contracts for generic STL surface cutting.

JSON and legacy dictionaries belong at CLI/configuration boundaries. The
geometry workflow uses these typed records internally so geometry and
boundary-region semantics remain separate.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Mapping, Protocol, Sequence

from grid.stl_import.reader import Point, Triangle


@dataclass(frozen=True)
class StlCutPlane:
    """One geometric cutting plane; it has no CFD boundary-role semantics."""

    name: str
    point: Point
    normal: Point
    keep_positive: bool = True


@dataclass(frozen=True)
class StlCutRequest:
    """Deterministic ordered plane set and policies for a closed-shell cut."""

    planes: tuple[StlCutPlane, ...]
    tolerance: float = 1.0e-8
    generate_caps: bool = True

    def __post_init__(self) -> None:
        if len(self.planes) < 2:
            raise ValueError("generic plane-set cutting requires at least two planes")
        names = [plane.name for plane in self.planes]
        if any(not name.strip() for name in names) or len(set(names)) != len(names):
            raise ValueError("cutting-plane names must be non-empty and unique")
        if not math.isfinite(self.tolerance) or self.tolerance <= 0.0:
            raise ValueError("cut tolerance must be positive and finite")


@dataclass(frozen=True)
class StlRegionAssignment:
    """Map a geometric cut patch to an application-defined region identity."""

    plane_name: str
    subregion_name: str
    parent_region: str


@dataclass(frozen=True)
class StlCutPlaneReport:
    point: Point
    normal: Point
    keep_positive: bool
    loop_vertex_count: int
    cap_triangle_count: int
    cap_reused: bool
    cap_generated: bool
    cap_omitted: bool


@dataclass(frozen=True)
class StlCutResult:
    """Geometric result independent of region naming and file serialization."""

    side_triangles: tuple[Triangle, ...]
    cap_triangles: Mapping[str, tuple[Triangle, ...]]
    closed_triangles: tuple[Triangle, ...]
    closed_surface_is_closed: bool
    open_boundary_edge_count: int
    source_triangle_count: int
    removed_degenerate_triangle_count: int
    welded_vertex_count: int
    plane_reports: Mapping[str, StlCutPlaneReport]


class StlSurfaceCutter(Protocol):
    """Replaceable geometry-cutting strategy used by the STL workflow."""

    def execute(
        self, source: Sequence[Triangle], request: StlCutRequest
    ) -> StlCutResult: ...
