"""Stable JSON boundary for the T-junction surface-region exporter.

Geometry providers own construction and geometric validation. This module owns
request validation, the language-neutral wire contract, and delegation to the
single Python region exporter used during the transition to native C++.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any, Mapping

from grid.stl_to_gmsh.pipe_tee_surface_regions import (
    PORT_IDENTITIES,
    export_pipe_tee_surface_regions,
)

REQUEST_SCHEMA = "oneflow.tjunction-surface-export-request"
RESULT_SCHEMA = "oneflow.tjunction-surface-export-result"
CONTRACT_VERSION = 1


def _triangles(value: Any, name: str) -> list[tuple[tuple[float, float, float], ...]]:
    if not isinstance(value, list) or not value:
        raise ValueError(f"{name} must be a non-empty array of triangles")
    result = []
    for face_index, face in enumerate(value):
        if not isinstance(face, list) or len(face) != 3:
            raise ValueError(f"{name}[{face_index}] must contain exactly three points")
        points = []
        for point_index, point in enumerate(face):
            if not isinstance(point, list) or len(point) != 3:
                raise ValueError(
                    f"{name}[{face_index}][{point_index}] must contain three coordinates"
                )
            coordinates = tuple(float(component) for component in point)
            if not all(math.isfinite(component) for component in coordinates):
                raise ValueError(f"{name}[{face_index}] contains a non-finite coordinate")
            points.append(coordinates)
        result.append(tuple(points))
    return result


def export_request(request: Mapping[str, Any]) -> dict[str, Any]:
    """Validate a versioned request and return its versioned result payload."""
    if request.get("schema") != REQUEST_SCHEMA:
        raise ValueError(f"request schema must be {REQUEST_SCHEMA!r}")
    if request.get("version") != CONTRACT_VERSION:
        raise ValueError(f"unsupported request contract version: {request.get('version')!r}")

    output_value = request.get("output")
    if not isinstance(output_value, str) or not output_value.strip():
        raise ValueError("request output must be a non-empty path")
    mode = request.get("operating_mode")
    if not isinstance(mode, str) or not mode:
        raise ValueError("request operating_mode must be a non-empty string")

    wall_faces = _triangles(request.get("wall_faces"), "wall_faces")
    raw_ports = request.get("port_faces")
    if not isinstance(raw_ports, dict) or set(raw_ports) != set(PORT_IDENTITIES):
        raise ValueError(f"port_faces keys must be exactly {PORT_IDENTITIES}")
    port_faces = {
        name: _triangles(raw_ports[name], f"port_faces.{name}")
        for name in PORT_IDENTITIES
    }

    raw_additional = request.get("additional_subregions", {})
    if not isinstance(raw_additional, dict):
        raise ValueError("additional_subregions must be an object")
    additional = {
        name: _triangles(faces, f"additional_subregions.{name}")
        for name, faces in raw_additional.items()
    }

    exported = export_pipe_tee_surface_regions(
        Path(output_value),
        wall_faces,
        port_faces,
        mode,
        additional_subregions=additional,
    )
    manifest = json.loads(exported["region_manifest"].read_text(encoding="utf-8"))
    return {
        "schema": RESULT_SCHEMA,
        "version": CONTRACT_VERSION,
        "status": "success",
        "stl": str(exported["stl"]),
        "region_manifest": str(exported["region_manifest"]),
        "closed_surface_sha256": manifest["closed_surface_sha256"],
        "regions": manifest["regions"],
        "subregions": manifest["subregions"],
        "surface": exported["surface"],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--request", type=Path, required=True)
    parser.add_argument("--result", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        request = json.loads(args.request.read_text(encoding="utf-8"))
        if not isinstance(request, dict):
            raise ValueError("request document must contain a JSON object")
        result = export_request(request)
        args.result.parent.mkdir(parents=True, exist_ok=True)
        args.result.write_text(
            json.dumps(result, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        print(
            f"PASS: T-junction surface export wrote {result['stl']} "
            f"({result['surface']['triangle_count']} triangles)"
        )
        return 0
    except Exception as error:
        print(f"T-junction surface export failed: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
