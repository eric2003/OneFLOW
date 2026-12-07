#!/usr/bin/env python3
"""Generate an isolated horizontal-cylinder wall STL for remeshing diagnostics.

This deliberately excludes the intersecting branch cylinder. It provides a
controlled source surface so STL generation can be checked independently of
Gmsh topology classification and reparametrization.
"""
from __future__ import annotations

import argparse
import json
import math
import struct
import sys
from pathlib import Path

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def generate_horizontal_cylinder_wall(
    output_directory: Path,
    radius: float = 70.0,
    half_length: float = 1220.0,
    maximum_edge_length: float = 30.0,
) -> dict:
    """Write a closed-at-both-ends-in-parameter-space, open-ended cylinder wall.

    The STL contains only the lateral cylindrical surface. Its two circular
    end boundaries are intentionally open, yielding exactly two boundary
    loops. Axis is X; the cylinder is horizontal in the tee-study convention.
    """
    values = (radius, half_length, maximum_edge_length)
    if not all(math.isfinite(value) and value > 0.0 for value in values):
        raise ValueError("Radius, half-length and maximum edge length must be positive and finite.")

    output_directory = output_directory.expanduser().resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    # Keep both axial and circumferential legs below h/sqrt(2), so the
    # diagonal introduced by splitting each quad also remains <= h.
    leg_target = maximum_edge_length / math.sqrt(2.0)
    axial_segments = max(1, math.ceil((2.0 * half_length) / leg_target))
    circumferential_segments = max(
        12, math.ceil((2.0 * math.pi * radius) / leg_target)
    )
    axial_step = 2.0 * half_length / axial_segments
    angle_step = 2.0 * math.pi / circumferential_segments

    def point(i: int, j: int) -> tuple[float, float, float]:
        x = -half_length + i * axial_step
        angle = j * angle_step
        return (x, radius * math.cos(angle), radius * math.sin(angle))

    triangles = []
    for i in range(axial_segments):
        for j in range(circumferential_segments):
            p00 = point(i, j)
            p10 = point(i + 1, j)
            p11 = point(i + 1, j + 1)
            p01 = point(i, j + 1)
            # Outward orientation for the X-axis cylinder.
            triangles.extend(((p00, p01, p11), (p00, p11, p10)))

    stl_path = output_directory / "horizontal_cylinder_wall.stl"
    with stl_path.open("wb") as stream:
        header = b"OneFLOW isolated horizontal cylinder wall diagnostic"
        stream.write(header[:80].ljust(80, b" "))
        stream.write(struct.pack("<I", len(triangles)))
        for a, b, c in triangles:
            ab = tuple(b[k] - a[k] for k in range(3))
            ac = tuple(c[k] - a[k] for k in range(3))
            normal = (
                ab[1] * ac[2] - ab[2] * ac[1],
                ab[2] * ac[0] - ab[0] * ac[2],
                ab[0] * ac[1] - ab[1] * ac[0],
            )
            norm = math.sqrt(sum(value * value for value in normal))
            if norm:
                normal = tuple(value / norm for value in normal)
            stream.write(struct.pack(
                "<12fH", *normal, *a, *b, *c, 0
            ))

    from grid.stl_to_gmsh.remesh_sparse_surface import (
        audit_stl_surface_topology,
        read_stl_surface_statistics,
    )
    topology = audit_stl_surface_topology(stl_path)
    statistics = read_stl_surface_statistics(stl_path, maximum_edge_length)
    report = {
        "schema": "oneflow.horizontal-cylinder-isolation",
        "version": 1,
        "geometry": {
            "axis": "X",
            "radius": radius,
            "half_length": half_length,
            "length": 2.0 * half_length,
            "units": "mm",
        },
        "discretization": {
            "requested_maximum_edge_length": maximum_edge_length,
            "axial_segments": axial_segments,
            "circumferential_segments": circumferential_segments,
            "axial_step": axial_step,
            "circumferential_chord": 2.0 * radius * math.sin(angle_step / 2.0),
            "maximum_circumferential_sagitta": radius * (1.0 - math.cos(angle_step / 2.0)),
            "triangle_count": len(triangles),
        },
        "topology": topology,
        "surface_statistics": statistics,
        "stl": str(stl_path),
        "checks": {
            "one_connected_surface": topology["face_component_count"] == 1,
            "exactly_two_open_end_loops": (
                topology["boundary_component_count"] == 2
                and topology["boundary_is_closed_loops"]
            ),
            "no_nonmanifold_edges": topology["nonmanifold_edge_count"] == 0,
            "no_duplicate_triangles": topology["duplicate_triangle_count"] == 0,
            "maximum_edge_length_respected": (
                statistics["edge_length"]["max"] <= maximum_edge_length * (1.0 + 1.0e-6)
            ),
        },
    }
    report["status"] = "PASS" if all(report["checks"].values()) else "FAIL"
    report_path = output_directory / "horizontal_cylinder_wall.report.json"
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-directory",
        type=Path,
        default=Path.home() / ".oneflow" / "mesh-generation"
        / "surface-remeshing" / "horizontal-cylinder-isolation",
    )
    parser.add_argument("--radius", type=float, default=70.0)
    parser.add_argument("--half-length", type=float, default=1220.0)
    parser.add_argument("--maximum-edge-length", type=float, default=30.0)
    args = parser.parse_args()
    report = generate_horizontal_cylinder_wall(
        args.output_directory, args.radius, args.half_length,
        args.maximum_edge_length,
    )
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
