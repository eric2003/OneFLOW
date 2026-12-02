"""Serialization of cut STL surfaces and their named-region manifest."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Mapping, Sequence

from grid.stl_import.reader import Triangle


def write_ascii_stl(path: Path, triangles: Sequence[Triangle], solid_name: str) -> None:
    """Write triangles as ASCII STL without changing their coordinates."""
    with path.open("w", encoding="ascii", newline="\n") as stream:
        stream.write(f"solid {solid_name}\n")
        for a, b, c in triangles:
            ab = (b[0]-a[0], b[1]-a[1], b[2]-a[2])
            ac = (c[0]-a[0], c[1]-a[1], c[2]-a[2])
            normal = (
                ab[1]*ac[2]-ab[2]*ac[1],
                ab[2]*ac[0]-ab[0]*ac[2],
                ab[0]*ac[1]-ab[1]*ac[0],
            )
            length = math.sqrt(sum(value*value for value in normal))
            if length:
                normal = tuple(value/length for value in normal)
            stream.write("  facet normal {:.17g} {:.17g} {:.17g}\n".format(*normal))
            stream.write("    outer loop\n")
            for point in (a, b, c):
                stream.write("      vertex {:.17g} {:.17g} {:.17g}\n".format(*point))
            stream.write("    endloop\n  endfacet\n")
        stream.write(f"endsolid {solid_name}\n")


def write_cut_artifacts(output_directory: Path, artifacts: Mapping[str, Sequence[Triangle]]) -> dict[str, str]:
    """Write cut STL artifacts and map inlet/outlet to CFD region names."""
    required = {"wall", "inlet", "outlet", "closed_surface"}
    missing = sorted(required - set(artifacts))
    if missing:
        raise ValueError(f"missing cut artifacts: {missing}")
    output = Path(output_directory)
    output.mkdir(parents=True, exist_ok=True)
    paths = {}
    for name in ("wall", "inlet", "outlet", "closed_surface"):
        path = output / f"{name}.stl"
        write_ascii_stl(path, artifacts[name], name)
        paths[name] = str(path)
    regions = {}
    for source_name, region_name in (("wall", "wall"), ("inlet", "inflow"), ("outlet", "outflow")):
        path = output / f"{source_name}.stl"
        regions[region_name] = {
            "file": path.name,
            "triangle_count": len(artifacts[source_name]),
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        }
    manifest = {
        "schema": "oneflow.stl-surface-regions",
        "version": 1,
        "closed_surface_file": "closed_surface.stl",
        "closed_surface_sha256": hashlib.sha256((output / "closed_surface.stl").read_bytes()).hexdigest(),
        "regions": regions,
    }
    manifest_path = output / "region_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    paths["region_manifest"] = str(manifest_path)
    return paths
