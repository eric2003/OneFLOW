#!/usr/bin/env python3
"""Generate a closed straight pipe with a piecewise-linear circular radius profile."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import struct
from collections import Counter
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[7]
DEFAULT_PROFILE = ((0.0, 0.5), (2.0, 0.5), (5.0, 0.35), (8.0, 0.25), (10.0, 0.25))
DEFAULT_CIRCUMFERENTIAL_DIVISIONS = 48


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _sub(a, b):
    return tuple(a[i] - b[i] for i in range(3))


def _dot(a, b):
    return sum(a[i] * b[i] for i in range(3))


def _norm(a):
    return math.sqrt(_dot(a, a))


def parse_profile(value: str):
    """Parse station:radius pairs from a compact, human-readable CLI value."""
    try:
        pairs = tuple(tuple(float(part.strip()) for part in item.split(":")) for item in value.split(","))
    except (TypeError, ValueError) as error:
        raise ValueError("Profile must look like '0:0.5,2:0.5,10:0.25'.") from error
    validate_profile(pairs)
    return pairs


def validate_profile(profile):
    if len(profile) < 2:
        raise ValueError("A variable-diameter profile needs at least two station/radius pairs.")
    previous = None
    for station, radius in profile:
        if not math.isfinite(station) or not math.isfinite(radius) or radius <= 0:
            raise ValueError("Profile stations must be finite and radii finite and positive.")
        if previous is not None and station <= previous:
            raise ValueError("Profile stations must be strictly increasing.")
        previous = station
    if not math.isclose(profile[0][0], 0.0, abs_tol=1e-9):
        raise ValueError("The first profile station must be zero.")
    return profile


def build_surface(profile=DEFAULT_PROFILE, circumferential_divisions=DEFAULT_CIRCUMFERENTIAL_DIVISIONS):
    profile = validate_profile(tuple(tuple(map(float, pair)) for pair in profile))
    if circumferential_divisions < 8:
        raise ValueError("Use at least 8 circumferential divisions.")
    n = int(circumferential_divisions)
    vertices = []
    for station, radius in profile:
        for j in range(n):
            angle = 2.0 * math.pi * j / n
            vertices.append((station, radius * math.cos(angle), radius * math.sin(angle)))

    faces = []
    labels = []
    for i in range(len(profile) - 1):
        for j in range(n):
            a = i * n + j
            b = i * n + (j + 1) % n
            c = (i + 1) * n + (j + 1) % n
            d = (i + 1) * n + j
            faces.extend(((a, b, c), (a, c, d)))
            labels.extend(("wall", "wall"))

    inlet_center = len(vertices)
    vertices.append((profile[0][0], 0.0, 0.0))
    outlet_center = len(vertices)
    vertices.append((profile[-1][0], 0.0, 0.0))
    last = (len(profile) - 1) * n
    for j in range(n):
        nxt = (j + 1) % n
        faces.extend(((inlet_center, nxt, j), (outlet_center, last + j, last + nxt)))
        labels.extend(("inflow", "outflow"))

    signed_volume = sum(_dot(vertices[a], _cross(vertices[b], vertices[c])) / 6.0 for a, b, c in faces)
    if signed_volume < 0:
        faces = [(a, c, b) for a, b, c in faces]
    return vertices, faces, labels


def inspect_surface(vertices, faces):
    uses, directed = Counter(), Counter()
    parent = list(range(len(vertices)))
    area = volume = 0.0
    degenerate = 0

    def find(value):
        while parent[value] != value:
            parent[value] = parent[parent[value]]
            value = parent[value]
        return value

    for a, b, c in faces:
        for x, y in ((a, b), (b, c), (c, a)):
            rx, ry = find(x), find(y)
            if rx != ry:
                parent[ry] = rx
        pa, pb, pc = vertices[a], vertices[b], vertices[c]
        normal = _cross(_sub(pb, pa), _sub(pc, pa))
        magnitude = _norm(normal)
        area += 0.5 * magnitude
        volume += _dot(pa, _cross(pb, pc)) / 6.0
        degenerate += magnitude <= 1e-14
        for x, y in ((a, b), (b, c), (c, a)):
            uses[(min(x, y), max(x, y))] += 1
            directed[(x, y)] += 1

    components = len({find(i) for i in range(len(vertices))})
    bad_edges = sum(count != 2 for count in uses.values())
    inconsistent = sum(directed[(x, y)] != 1 or directed[(y, x)] != 1 for x, y in uses)
    return {
        "vertex_count": len(vertices),
        "triangle_count": len(faces),
        "connected_component_count": components,
        "boundary_or_nonmanifold_edge_count": bad_edges,
        "inconsistently_oriented_edge_count": inconsistent,
        "degenerate_triangle_count": degenerate,
        "surface_area": area,
        "signed_volume": volume,
        "watertight": components == 1 and bad_edges == 0 and inconsistent == 0 and degenerate == 0,
    }


def write_stl(path, vertices, faces):
    with Path(path).open("wb") as stream:
        stream.write(b"OneFLOW variable-diameter pipe".ljust(80, b"\0")[:80])
        stream.write(struct.pack("<I", len(faces)))
        for a, b, c in faces:
            pa, pb, pc = vertices[a], vertices[b], vertices[c]
            normal = _cross(_sub(pb, pa), _sub(pc, pa))
            length = _norm(normal)
            if length:
                normal = tuple(value / length for value in normal)
            stream.write(struct.pack("<12fH", *normal, *pa, *pb, *pc, 0))


def generate(output, *, profile=DEFAULT_PROFILE, circumferential_divisions=DEFAULT_CIRCUMFERENTIAL_DIVISIONS, units="m"):
    output = Path(output).expanduser().resolve()
    if output.suffix.lower() != ".stl":
        raise ValueError("Output path must use .stl.")
    if output == REPOSITORY_ROOT or REPOSITORY_ROOT in output.parents:
        raise ValueError("Write generated assets outside the source tree.")
    if units not in {"m", "mm", "cm", "in"}:
        raise ValueError("Unsupported units.")
    profile = validate_profile(tuple(tuple(map(float, pair)) for pair in profile))
    vertices, faces, labels = build_surface(profile, circumferential_divisions)
    metrics = inspect_surface(vertices, faces)
    if not metrics["watertight"] or metrics["signed_volume"] <= 0:
        raise ValueError(f"STL topology/orientation failure: {metrics}")

    # Exact volume for a linearly varying radius over each profile interval.
    analytic_volume = 0.0
    for (x0, r0), (x1, r1) in zip(profile, profile[1:]):
        analytic_volume += math.pi * (x1 - x0) * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0
    metrics["analytic_volume"] = analytic_volume
    metrics["relative_volume_error"] = abs(metrics["signed_volume"] - analytic_volume) / analytic_volume
    if metrics["relative_volume_error"] > 0.03:
        raise ValueError(f"STL volume error exceeds 3%: {metrics}")

    output.parent.mkdir(parents=True, exist_ok=True)
    write_stl(output, vertices, faces)
    indices = {}
    for index, label in enumerate(labels):
        indices.setdefault(label, []).append(index)
    records = {}
    for name in ("wall", "inflow", "outflow"):
        patch = output.parent / f"{output.stem}.{name}.stl"
        write_stl(patch, vertices, [faces[index] for index in indices[name]])
        records[name] = {
            "file": patch.name,
            "sha256": hashlib.sha256(patch.read_bytes()).hexdigest(),
            "triangle_count": len(indices[name]),
        }

    region_path = output.parent / "region_manifest.json"
    region = {
        "schema": "oneflow.stl-surface-regions",
        "version": 1,
        "closed_surface_sha256": hashlib.sha256(output.read_bytes()).hexdigest(),
        "regions": records,
    }
    region_path.write_text(json.dumps(region, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    parameters = {
        "station_radius_pairs": [list(pair) for pair in profile],
        "circumferential_divisions": int(circumferential_divisions),
    }
    definition = {"kind": "straight_variable_diameter_pipe", "units": units, "parameters": parameters}
    stl_sha = hashlib.sha256(output.read_bytes()).hexdigest()
    manifest = {
        "schema": "oneflow.stl-geometry-manifest",
        "version": 1,
        "asset_id": "geometry.pipe.straight.variable_diameter",
        "geometry": "pipe_straight_variable_diameter",
        "units": units,
        "parameters": parameters,
        "definition": definition,
        "definition_sha256": hashlib.sha256(json.dumps(definition, sort_keys=True, separators=(",", ":")).encode()).hexdigest(),
        "surface": metrics,
        "patch_triangle_indices": indices,
        "region_manifest": region_path.name,
        "region_triangle_counts": {key: value["triangle_count"] for key, value in records.items()},
        "stl_file": output.name,
        "stl_sha256": stl_sha,
        "intended_gmsh_physical_groups": {"surface": ["wall", "inflow", "outflow"], "volume": ["fluid_domain"]},
    }
    sidecar = output.with_suffix(".geometry.json")
    sidecar.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return {"stl": output, "manifest": sidecar, "region_manifest_path": region_path, **manifest}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--profile", default=",".join(f"{x:g}:{r:g}" for x, r in DEFAULT_PROFILE))
    parser.add_argument("--circumferential-divisions", type=int, default=DEFAULT_CIRCUMFERENTIAL_DIVISIONS)
    parser.add_argument("--units", default="m")
    args = parser.parse_args()
    try:
        result = generate(args.output, profile=parse_profile(args.profile), circumferential_divisions=args.circumferential_divisions, units=args.units)
    except (OSError, ValueError) as error:
        parser.exit(2, f"Variable-diameter pipe generation failed: {error}\n")
    print(json.dumps(result, indent=2, default=str))


if __name__ == "__main__":
    main()
