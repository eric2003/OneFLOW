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



def write_geometry_only_multi_cut_artifacts(
    output_directory: Path,
    wall_triangles: Sequence[Triangle],
    cap_triangles: Mapping[str, Sequence[Triangle]],
    closed_triangles: Sequence[Triangle],
) -> dict[str, str]:
    """Write geometric patches without assigning physical-region roles."""
    import re
    if not wall_triangles or not closed_triangles:
        raise ValueError("geometry-only multi-plane export requires wall and closed surfaces")
    if not cap_triangles or any(not triangles for triangles in cap_triangles.values()):
        raise ValueError("every geometry-only cut plane must produce a non-empty cap")
    if any(not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9_]+", name)
           for name in cap_triangles):
        raise ValueError("cut plane names must contain only letters, digits and underscores")
    output = Path(output_directory)
    output.mkdir(parents=True, exist_ok=True)
    (output / "region_manifest.json").unlink(missing_ok=True)
    paths = {}
    wall_path = output / "wall.stl"
    write_ascii_stl(wall_path, wall_triangles, "wall")
    paths["wall"] = str(wall_path)
    for name, triangles in cap_triangles.items():
        path = output / f"plane_{name}.stl"
        write_ascii_stl(path, triangles, f"plane_{name}")
        paths[f"plane_{name}"] = str(path)
    closed_path = output / "closed_surface.stl"
    write_ascii_stl(closed_path, closed_triangles, "closed_surface")
    paths["closed_surface"] = str(closed_path)
    return paths


def write_multi_cut_artifacts(
    output_directory: Path,
    wall_triangles: Sequence[Triangle],
    cap_triangles: Mapping[str, Sequence[Triangle]],
    cap_regions: Mapping[str, str],
) -> dict[str, str]:
    """Write a closed multi-port STL with configurable aggregate region names."""
    import re

    if not wall_triangles:
        raise ValueError("multi-plane cut requires a non-empty wall region")
    if not cap_triangles or set(cap_triangles) != set(cap_regions):
        raise ValueError("every named cut cap must have exactly one parent region")
    valid_name = lambda name: isinstance(name, str) and bool(
        re.fullmatch(r"[A-Za-z0-9_]+", name)
    )
    if any(not valid_name(name) for name in cap_triangles):
        raise ValueError("cut cap names must contain only letters, digits and underscores")
    reserved_names = {"wall", "closed_surface", "region_manifest"}
    if any(not valid_name(region) or region in reserved_names for region in cap_regions.values()):
        raise ValueError("parent regions must be valid names distinct from reserved artifact names")
    if set(cap_triangles) & reserved_names:
        raise ValueError("subregion names must not collide with reserved artifact names")
    if any(not triangles for triangles in cap_triangles.values()):
        raise ValueError("every named cut cap must contain triangles")

    output = Path(output_directory)
    output.mkdir(parents=True, exist_ok=True)

    aggregate = {"wall": list(wall_triangles)}
    for name, triangles in cap_triangles.items():
        aggregate.setdefault(cap_regions[name], []).extend(triangles)

    if set(cap_triangles) & set(aggregate):
        raise ValueError("subregion names must not collide with aggregate region names")

    closed = [triangle for triangles in aggregate.values() for triangle in triangles]
    paths = {}
    region_records = {}
    for name, triangles in aggregate.items():
        path = output / f"{name}.stl"
        write_ascii_stl(path, triangles, name)
        paths[name] = str(path)
        region_records[name] = {
            "file": path.name,
            "triangle_count": len(triangles),
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        }

    closed_path = output / "closed_surface.stl"
    write_ascii_stl(closed_path, closed, "closed_surface")
    paths["closed_surface"] = str(closed_path)
    subregions = {}
    for name, triangles in cap_triangles.items():
        path = output / f"{name}.stl"
        write_ascii_stl(path, triangles, name)
        paths[name] = str(path)
        subregions[name] = {
            "file": path.name,
            "triangle_count": len(triangles),
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "parent_region": cap_regions[name],
        }

    manifest_path = output / "region_manifest.json"
    manifest_path.write_text(json.dumps({
        "schema": "oneflow.stl-surface-regions",
        "version": 1,
        "closed_surface_file": closed_path.name,
        "closed_surface_sha256": hashlib.sha256(closed_path.read_bytes()).hexdigest(),
        "regions": region_records,
        "subregions": subregions,
    }, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    paths["region_manifest"] = str(manifest_path)
    return paths
