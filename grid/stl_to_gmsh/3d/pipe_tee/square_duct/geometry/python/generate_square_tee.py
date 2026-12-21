#!/usr/bin/env python3
"""Generate an exact, manually triangulated square-duct T-junction STL."""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from grid.stl_to_gmsh.pipe_tee_surface_regions import (
    export_pipe_tee_surface_regions,
    sha256_file,
)
from grid.stl_to_gmsh.region_surface_patches import group_coplanar_connected_triangles


def cross(a, b, c):
    u = tuple(b[i] - a[i] for i in range(3))
    v = tuple(c[i] - a[i] for i in range(3))
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def signed_volume(faces):
    return sum(
        sum(face[0][axis] * cross(*face)[axis] for axis in range(3)) / 6.0
        for face in faces
    )


def generate(output: Path, operating_mode: str = "main_left_branch_inlets"):
    output = output.expanduser().resolve()
    if output == ROOT or ROOT in output.parents:
        raise ValueError("Generated STL assets must stay outside the OneFLOW source tree.")

    width = 1.0
    half_width = width / 2.0
    x0, x1 = -2.0, 2.0
    branch_top = half_width + 2.0
    y0, y1 = -half_width, half_width

    # T-shaped cross-section: 4x1 main duct plus a 2x1 perpendicular branch.
    polygon = [
        (x0, -half_width), (-half_width, -half_width),
        (half_width, -half_width), (x1, -half_width),
        (x1, half_width), (half_width, half_width),
        (half_width, branch_top), (-half_width, branch_top),
        (-half_width, half_width), (x0, half_width),
    ]
    groups = {
        "wall": [],
        "main_left": [],
        "main_right": [],
        "branch": [],
    }

    def point(x, z, y):
        return (float(x), float(y), float(z))

    def add_quad(target, a, b, c, d):
        target.extend(((a, b, c), (a, c, d)))

    for index, start in enumerate(polygon):
        end = polygon[(index + 1) % len(polygon)]
        if start[0] == x0 and end[0] == x0:
            target = groups["main_left"]
        elif start[0] == x1 and end[0] == x1:
            target = groups["main_right"]
        elif start[1] == branch_top and end[1] == branch_top:
            target = groups["branch"]
        else:
            target = groups["wall"]
        add_quad(
            target,
            point(*start, y0),
            point(*start, y1),
            point(*end, y1),
            point(*end, y0),
        )

    # Two adjoining rectangles tile the broad y-normal walls exactly.
    for y in (y0, y1):
        for xa, za, xb, zb in (
            (x0, -half_width, -half_width, half_width),
            (-half_width, -half_width, half_width, half_width),
            (half_width, -half_width, x1, half_width),
            (-half_width, half_width, half_width, branch_top),
        ):
            a = point(xa, za, y)
            b = point(xb, za, y)
            c = point(xb, zb, y)
            d = point(xa, zb, y)
            if y == y0:
                add_quad(groups["wall"], a, b, c, d)
            else:
                add_quad(groups["wall"], a, d, c, b)

    if signed_volume(sum(groups.values(), [])) < 0.0:
        for name in groups:
            groups[name] = [
                (a, c, b) for a, b, c in groups[name]
            ]

    port_faces = {
        "main_left": groups["main_left"],
        "main_right": groups["main_right"],
        "branch": groups["branch"],
    }
    faces = (
        groups["wall"]
        + port_faces["main_left"]
        + port_faces["main_right"]
        + port_faces["branch"]
    )

    edge_uses = {}
    for face in faces:
        for start, end in (
            (face[0], face[1]),
            (face[1], face[2]),
            (face[2], face[0]),
        ):
            edge = tuple(sorted((start, end)))
            edge_uses[edge] = edge_uses.get(edge, 0) + 1
    invalid_edge_count = sum(count != 2 for count in edge_uses.values())
    volume = signed_volume(faces)
    if invalid_edge_count:
        raise ValueError(
            f"Square T-junction shell has {invalid_edge_count} non-manifold/open edges."
        )
    if volume <= 0.0:
        raise ValueError(
            f"Square T-junction shell has non-positive signed volume: {volume}"
        )

    # Coplanar wall patches remain a Square-specific annotation. They do not
    # participate in the common wall/inflow/outflow partition.
    wall_patches = group_coplanar_connected_triangles(groups["wall"])
    additional_subregions = {
        f"wall_planar_{patch_index:03d}": [
            groups["wall"][index] for index in triangle_indices
        ]
        for patch_index, triangle_indices in enumerate(wall_patches)
    }
    exported = export_pipe_tee_surface_regions(
        output,
        groups["wall"],
        port_faces,
        operating_mode,
        additional_subregions=additional_subregions,
    )

    surface = {
        **exported["surface"],
        "invalid_edge_count": invalid_edge_count,
        "signed_volume_m3": volume,
    }
    geometry = {
        "schema": "oneflow.generated-geometry",
        "version": 1,
        "geometry": "square_duct_pipe_tee",
        "operating_mode": operating_mode,
        "units": "m",
        "parameters": {
            "main_length": 4.0,
            "branch_length": 2.0,
            "cross_section": [width, width],
            "main_axis": "+X",
            "branch_axis": "+Z",
            "junction": "sharp exact planar intersection",
        },
        "surface": surface,
        "region_manifest": exported["region_manifest"].name,
        "stl_file": output.name,
        "stl_sha256": sha256_file(output),
        "generator": {
            "kind": "python",
            "method": "explicit_planar_facets_no_boolean_intersection",
        },
    }
    sidecar = output.with_suffix(".geometry.json")
    sidecar.write_text(
        json.dumps(geometry, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return {
        "stl": output,
        "geometry_manifest": sidecar,
        "region_manifest": exported["region_manifest"],
        "surface": surface,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--operating-mode",
        choices=("main_left_branch_inlets", "main_inlets", "branch_inlet"),
        default="main_left_branch_inlets",
    )
    args = parser.parse_args()
    result = generate(args.output, args.operating_mode)
    print(json.dumps(
        {key: str(value) if isinstance(value, Path) else value
         for key, value in result.items()},
        indent=2,
    ))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
