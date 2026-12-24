#!/usr/bin/env python3
"""Generate a deterministic straight circular-pipe STL and semantic region manifests."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import struct
from collections import Counter
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[7]
DEFAULT_PARAMETERS = {
    "radius": 0.5,
    "length": 3.0,
    "circumferential_divisions": 48,
    "axial_divisions": 24,
}


def _cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def _sub(a, b):
    return tuple(a[i]-b[i] for i in range(3))


def _dot(a, b):
    return sum(a[i]*b[i] for i in range(3))


def _norm(a):
    return math.sqrt(_dot(a, a))


def build_surface(radius=0.5, length=3.0, circumferential_divisions=48,
                  axial_divisions=24):
    if not all(math.isfinite(value) for value in (radius, length)):
        raise ValueError("radius and length must be finite")
    if radius <= 0 or length <= 0:
        raise ValueError("radius and length must be positive")
    if circumferential_divisions < 8 or axial_divisions < 1:
        raise ValueError("Use at least 8 circumferential and 1 axial division")

    n = circumferential_divisions
    vertices = []
    for i in range(axial_divisions + 1):
        x = length * i / axial_divisions
        for j in range(n):
            angle = 2.0 * math.pi * j / n
            vertices.append((x, radius * math.cos(angle), radius * math.sin(angle)))

    faces, labels = [], []
    for i in range(axial_divisions):
        for j in range(n):
            a = i*n + j
            b = i*n + (j+1) % n
            c = (i+1)*n + (j+1) % n
            d = (i+1)*n + j
            faces.extend(((a, b, c), (a, c, d)))
            labels.extend(("wall", "wall"))

    inlet_center = len(vertices)
    vertices.append((0.0, 0.0, 0.0))
    outlet_center = len(vertices)
    vertices.append((length, 0.0, 0.0))
    last = axial_divisions*n
    for j in range(n):
        nxt = (j+1) % n
        faces.extend(((inlet_center, nxt, j), (outlet_center, last+j, last+nxt)))
        labels.extend(("inflow", "outflow"))

    signed_volume = sum(
        _dot(vertices[a], _cross(vertices[b], vertices[c])) / 6.0
        for a, b, c in faces
    )
    if signed_volume < 0:
        faces = [(a, c, b) for a, b, c in faces]
    return vertices, faces, labels


def inspect_surface(vertices, faces):
    edge_uses, directed = Counter(), Counter()
    parent = list(range(len(vertices)))

    def find(value):
        while parent[value] != value:
            parent[value] = parent[parent[value]]
            value = parent[value]
        return value

    area = volume = 0.0
    for a, b, c in faces:
        for left, right in ((a, b), (b, c), (c, a)):
            rl, rr = find(left), find(right)
            if rl != rr:
                parent[rr] = rl
        pa, pb, pc = vertices[a], vertices[b], vertices[c]
        cross = _cross(_sub(pb, pa), _sub(pc, pa))
        area += 0.5 * _norm(cross)
        volume += _dot(pa, _cross(pb, pc)) / 6.0
        for left, right in ((a, b), (b, c), (c, a)):
            edge_uses[(min(left, right), max(left, right))] += 1
            directed[(left, right)] += 1

    bad_edges = sum(count != 2 for count in edge_uses.values())
    inconsistent = sum(
        directed[(a, b)] != 1 or directed[(b, a)] != 1
        for a, b in edge_uses
    )
    components = len({find(index) for index in range(len(vertices))})
    return {
        "vertex_count": len(vertices),
        "triangle_count": len(faces),
        "connected_component_count": components,
        "boundary_or_nonmanifold_edge_count": bad_edges,
        "inconsistently_oriented_edge_count": inconsistent,
        "surface_area": area,
        "signed_volume": volume,
        "watertight": bad_edges == 0 and inconsistent == 0 and components == 1,
    }


def write_stl(path, vertices, faces):
    with path.open("wb") as stream:
        stream.write(b"OneFLOW deterministic straight circular pipe".ljust(80, b"\0")[:80])
        stream.write(struct.pack("<I", len(faces)))
        for a, b, c in faces:
            pa, pb, pc = vertices[a], vertices[b], vertices[c]
            normal = _cross(_sub(pb, pa), _sub(pc, pa))
            magnitude = _norm(normal)
            if magnitude:
                normal = tuple(value/magnitude for value in normal)
            stream.write(struct.pack("<12fH", *normal, *pa, *pb, *pc, 0))


def generate(output, *, units="m", **parameters):
    output = Path(output).expanduser().resolve()
    if output.suffix.lower() != ".stl":
        raise ValueError("Output path must use the .stl extension")
    if output == REPOSITORY_ROOT or REPOSITORY_ROOT in output.parents:
        raise ValueError("Generated STL assets must be written outside the source tree")
    if units not in {"m", "mm", "cm", "in"}:
        raise ValueError("Units must be one of m, mm, cm, in")

    parameters = {**DEFAULT_PARAMETERS, **parameters}
    vertices, faces, labels = build_surface(**parameters)
    metrics = inspect_surface(vertices, faces)
    analytic_volume = math.pi * parameters["radius"]**2 * parameters["length"]
    metrics["analytic_volume"] = analytic_volume
    metrics["relative_volume_error"] = abs(metrics["signed_volume"]-analytic_volume)/analytic_volume
    if not metrics["watertight"] or metrics["signed_volume"] <= 0:
        raise ValueError(f"Generated surface failed topology/orientation checks: {metrics}")
    if metrics["relative_volume_error"] > 0.02:
        raise ValueError(f"STL volume differs excessively from analytic volume: {metrics}")

    output.parent.mkdir(parents=True, exist_ok=True)
    write_stl(output, vertices, faces)
    patch_indices = {}
    for index, label in enumerate(labels):
        patch_indices.setdefault(label, []).append(index)

    region_records = {}
    for name in ("wall", "inflow", "outflow"):
        region_path = output.parent / f"{output.stem}.{name}.stl"
        write_stl(region_path, vertices, [faces[index] for index in patch_indices[name]])
        region_records[name] = {
            "file": region_path.name,
            "sha256": hashlib.sha256(region_path.read_bytes()).hexdigest(),
            "triangle_count": len(patch_indices[name]),
        }

    region_manifest_path = output.parent / "region_manifest.json"
    region_manifest = {
        "schema": "oneflow.stl-surface-regions",
        "version": 1,
        "closed_surface_sha256": hashlib.sha256(output.read_bytes()).hexdigest(),
        "regions": region_records,
    }
    region_manifest_path.write_text(
        json.dumps(region_manifest, indent=2, sort_keys=True)+"\n", encoding="utf-8"
    )

    definition = {"kind": "straight_circular_pipe", "units": units, "parameters": parameters}
    definition_sha256 = hashlib.sha256(
        json.dumps(definition, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    source_sha256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    manifest = {
        "schema": "oneflow.stl-geometry-manifest",
        "version": 1,
        "asset_id": "geometry.pipe.circular_pipe",
        "geometry": "circular_pipe",
        "units": units,
        "parameters": parameters,
        "definition": definition,
        "definition_sha256": definition_sha256,
        "generator": {
            "name": "oneflow_circular_pipe_python_geometry",
            "version": "1.0",
            "source": Path(__file__).resolve().relative_to(REPOSITORY_ROOT).as_posix(),
            "source_sha256": source_sha256,
        },
        "surface": metrics,
        "patch_triangle_indices": patch_indices,
        "region_manifest": region_manifest_path.name,
        "region_triangle_counts": {
            name: region_records[name]["triangle_count"] for name in ("wall", "inflow", "outflow")
        },
        "stl_file": output.name,
        "stl_sha256": hashlib.sha256(output.read_bytes()).hexdigest(),
        "intended_gmsh_physical_groups": {
            "surface": ["wall", "inflow", "outflow"], "volume": ["fluid_domain"]
        },
        "notes": "Inlet and outlet caps close the fluid-domain shell; they are not solid walls.",
    }
    sidecar = output.with_suffix(".geometry.json")
    sidecar.write_text(json.dumps(manifest, indent=2, sort_keys=True)+"\n", encoding="utf-8")
    return {"stl": output, "manifest": sidecar, "region_manifest_path": region_manifest_path, **manifest}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--radius", type=float, default=0.5)
    parser.add_argument("--length", type=float, default=3.0)
    parser.add_argument("--circumferential-divisions", type=int, default=48)
    parser.add_argument("--axial-divisions", type=int, default=24)
    parser.add_argument("--units", default="m")
    args = parser.parse_args()
    parameters = {
        key: value for key, value in vars(args).items()
        if key not in {"output", "units"}
    }
    try:
        report = generate(args.output, units=args.units, **parameters)
    except (OSError, ValueError) as error:
        parser.exit(2, f"Circular-pipe generation failed: {error}\n")
    print(json.dumps(report, indent=2, default=str))


if __name__ == "__main__":
    main()
