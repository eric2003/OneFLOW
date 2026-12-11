"""Concrete plane-set cutter strategy backed by the shared STL cut kernel."""
from __future__ import annotations

from typing import Sequence

from grid.stl_import.reader import Triangle
from grid.stl_import.stl_cut_contracts import (
    StlCutPlaneReport,
    StlCutRequest,
    StlCutResult,
)
from grid.stl_import.surface_cut import cut_closed_surface_by_planes


class PlaneSetStlCutter:
    """Execute a typed request using the generic multi-plane clipping kernel."""

    def execute(
        self, source: Sequence[Triangle], request: StlCutRequest
    ) -> StlCutResult:
        records = [
            {
                "name": plane.name,
                "point": plane.point,
                "normal": plane.normal,
                "keep_positive": plane.keep_positive,
            }
            for plane in request.planes
        ]
        raw = cut_closed_surface_by_planes(
            source,
            records,
            tolerance=request.tolerance,
            generate_caps=request.generate_caps,
        )
        reports = {
            name: StlCutPlaneReport(
                point=tuple(report["point"]),
                normal=tuple(report["normal"]),
                keep_positive=report["keep_positive"],
                loop_vertex_count=report["loop_vertex_count"],
                cap_triangle_count=report["cap_triangle_count"],
                cap_reused=report["cap_reused"],
                cap_generated=report["cap_generated"],
                cap_omitted=report["cap_omitted"],
            )
            for name, report in raw["planes"].items()
        }
        return StlCutResult(
            side_triangles=tuple(raw["side_triangles"]),
            cap_triangles={
                name: tuple(triangles)
                for name, triangles in raw["cap_triangles"].items()
            },
            closed_triangles=tuple(raw["closed_triangles"]),
            closed_surface_is_closed=raw["closed_surface_is_closed"],
            open_boundary_edge_count=raw["open_boundary_edge_count"],
            source_triangle_count=raw["source_triangle_count"],
            removed_degenerate_triangle_count=raw["removed_degenerate_triangle_count"],
            welded_vertex_count=raw["welded_vertex_count"],
            plane_reports=reports,
        )
