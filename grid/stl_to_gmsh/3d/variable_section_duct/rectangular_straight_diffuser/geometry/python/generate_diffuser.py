#!/usr/bin/env python3
"""Generate a parameterized straight rectangular diffuser surface and region manifests."""
from __future__ import annotations
import argparse, hashlib, json, math, sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[7]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))
from grid.stl_to_gmsh.swept_surface import build_swept_section_surface, inspect_swept_surface, write_binary_stl

DEFAULT_PARAMETERS = {
    "inlet_length": 1.0, "diffuser_length": 4.0, "outlet_length": 1.0,
    "inlet_width": 1.0, "outlet_width": 2.0,
    "inlet_height": 0.8, "outlet_height": 1.2,
    "inlet_divisions": 2, "diffuser_divisions": 24, "outlet_divisions": 2,
}
WALL_PATCHES = ("wall_bottom", "wall_right", "wall_top", "wall_left")
SURFACE_PATCHES = (*WALL_PATCHES, "inflow", "outflow")

def _parameters(overrides=None):
    p = {**DEFAULT_PARAMETERS, **(overrides or {})}
    for name in ("inlet_length", "diffuser_length", "outlet_length",
                 "inlet_width", "outlet_width", "inlet_height", "outlet_height"):
        value = p[name]
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be a finite positive number")
    for name in ("inlet_divisions", "diffuser_divisions", "outlet_divisions"):
        value = p[name]
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError(f"{name} must be an integer >= 1")
    return p

def _section(width, height):
    return ((-width/2, -height/2), (width/2, -height/2),
            (width/2, height/2), (-width/2, height/2))

def build_stations(parameters=None):
    """Build X-aligned frames; width and height grow independently and linearly."""
    p = _parameters(parameters)
    stations = []
    x0, x1, x2 = -p["inlet_length"], 0.0, p["diffuser_length"]
    x3 = x2 + p["outlet_length"]
    frame = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0))
    for i in range(p["inlet_divisions"] + 1):
        x = x0 + (x1-x0)*i/p["inlet_divisions"]
        stations.append(((x, 0.0, 0.0), *frame, _section(p["inlet_width"], p["inlet_height"])))
    for i in range(1, p["diffuser_divisions"] + 1):
        f = i/p["diffuser_divisions"]
        w = p["inlet_width"] + f*(p["outlet_width"]-p["inlet_width"])
        h = p["inlet_height"] + f*(p["outlet_height"]-p["inlet_height"])
        x = x1 + f*(x2-x1)
        stations.append(((x, 0.0, 0.0), *frame, _section(w, h)))
    for i in range(1, p["outlet_divisions"] + 1):
        x = x2 + (x3-x2)*i/p["outlet_divisions"]
        stations.append(((x, 0.0, 0.0), *frame, _section(p["outlet_width"], p["outlet_height"])))
    return stations

def analytic_volume(parameters=None):
    """Exact integral of the piecewise-constant/linear rectangular area."""
    p = _parameters(parameters)
    w0, w1 = p["inlet_width"], p["outlet_width"]
    h0, h1 = p["inlet_height"], p["outlet_height"]
    dw, dh = w1-w0, h1-h0
    transition = p["diffuser_length"]*(w0*h0 + (w0*dh+h0*dw)/2 + dw*dh/3)
    return p["inlet_length"]*w0*h0 + transition + p["outlet_length"]*w1*h1

def _face_labels(face_count, station_count):
    labels = []
    for _ in range(station_count-1):
        for patch in WALL_PATCHES:
            labels.extend((patch, patch))
    labels.extend(("inflow", "inflow", "outflow", "outflow"))
    if len(labels) != face_count:
        raise RuntimeError("Shared sweep face ordering changed; surface patch mapping must be reviewed")
    return labels

def _write(path, vertices, faces, name):
    write_binary_stl(path, vertices, faces, f"OneFLOW rectangular diffuser {name}")

def generate(output, *, units="m", **overrides):
    output = Path(output).expanduser().resolve()
    if output.suffix.lower() != ".stl":
        raise ValueError("Output path must use .stl")
    if output == REPOSITORY_ROOT or REPOSITORY_ROOT in output.parents:
        raise ValueError("Generated geometry must be written outside the source tree")
    if units not in {"m", "mm", "cm", "in"}:
        raise ValueError("Unsupported geometry units")
    p = _parameters(overrides)
    stations = build_stations(p)
    vertices, faces, _ = build_swept_section_surface(stations)
    labels = _face_labels(len(faces), len(stations))
    surface = inspect_swept_surface(vertices, faces)
    if not surface["watertight"]:
        raise ValueError(f"Generated diffuser shell is not watertight: {surface}")
    expected = analytic_volume(p)
    surface["analytic_volume"] = expected
    surface["relative_volume_error"] = abs(surface["signed_volume"]-expected)/expected
    if surface["relative_volume_error"] > 0.01:
        raise ValueError(f"Triangulated shell differs from analytic volume by >1%: {surface}")
    output.parent.mkdir(parents=True, exist_ok=True)
    _write(output, vertices, faces, "closed surface")
    groups = {"wall": WALL_PATCHES, "inflow": ("inflow",), "outflow": ("outflow",)}
    region_records = {}
    for name, patch_names in groups.items():
        selected = [face for face, label in zip(faces, labels) if label in patch_names]
        path = output.parent / f"{output.stem}.{name}.stl"
        _write(path, vertices, selected, name)
        region_records[name] = {"file": path.name, "triangle_count": len(selected),
                                "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    region_manifest = {
        "schema": "oneflow.stl-surface-regions", "version": 1,
        "closed_surface_file": output.name,
        "closed_surface_sha256": hashlib.sha256(output.read_bytes()).hexdigest(),
        "regions": region_records,
    }
    region_path = output.parent / "region_manifest.json"
    region_path.write_text(json.dumps(region_manifest, indent=2, sort_keys=True)+"\n", encoding="utf-8")
    patch_records = {}
    for name in SURFACE_PATCHES:
        selected = [face for face, label in zip(faces, labels) if label == name]
        path = output.parent / f"{output.stem}.{name}.stl"
        _write(path, vertices, selected, name)
        patch_records[name] = {"file": path.name, "triangle_count": len(selected),
                               "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                               "physical_region": "wall" if name in WALL_PATCHES else name}
    patch_manifest = {
        "schema": "oneflow.stl-surface-patches", "version": 1,
        "closed_surface_file": output.name,
        "closed_surface_sha256": hashlib.sha256(output.read_bytes()).hexdigest(),
        "patches": patch_records,
        "physical_groups": {"wall": list(WALL_PATCHES), "inflow": ["inflow"], "outflow": ["outflow"]},
    }
    patch_path = output.parent / "surface_patch_manifest.json"
    patch_path.write_text(json.dumps(patch_manifest, indent=2, sort_keys=True)+"\n", encoding="utf-8")
    definition = {"kind": "rectangular_straight_diffuser_linear_profile", "units": units, "parameters": p}
    source = Path(__file__).resolve()
    manifest = {
        "schema": "oneflow.stl-geometry-manifest", "version": 1,
        "asset_id": "geometry.variable_section_duct.rectangular_straight_diffuser",
        "geometry": "rectangular_straight_diffuser_linear_profile",
        "units": units, "parameters": p, "definition": definition,
        "definition_sha256": hashlib.sha256(json.dumps(definition, sort_keys=True, separators=(",", ":")).encode()).hexdigest(),
        "generator": {"source": source.relative_to(REPOSITORY_ROOT).as_posix(),
                      "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest()},
        "surface": surface, "region_manifest": region_path.name,
        "surface_patch_manifest": patch_path.name,
        "region_triangle_counts": {k: v["triangle_count"] for k, v in region_records.items()},
        "surface_patch_triangle_counts": {k: v["triangle_count"] for k, v in patch_records.items()},
        "stl_file": output.name, "stl_sha256": hashlib.sha256(output.read_bytes()).hexdigest(),
        "intended_gmsh_physical_groups": {"surface": ["wall", "inflow", "outflow"], "volume": ["fluid_domain"]},
        "notes": "Four wall patches retain separate identities but map to the single Physical Surface wall contract.",
    }
    sidecar = output.with_suffix(".geometry.json")
    sidecar.write_text(json.dumps(manifest, indent=2, sort_keys=True)+"\n", encoding="utf-8")
    return {"stl": output, "manifest": sidecar, "region_manifest_path": region_path,
            "surface_patch_manifest_path": patch_path, "surface": surface, **manifest}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--units", default="m")
    for name in ("inlet_length", "diffuser_length", "outlet_length", "inlet_width",
                 "outlet_width", "inlet_height", "outlet_height"):
        parser.add_argument("--"+name.replace("_", "-"), type=float, default=DEFAULT_PARAMETERS[name])
    for name in ("inlet_divisions", "diffuser_divisions", "outlet_divisions"):
        parser.add_argument("--"+name.replace("_", "-"), type=int, default=DEFAULT_PARAMETERS[name])
    args = parser.parse_args()
    values = {k: v for k, v in vars(args).items() if k not in {"output", "units"}}
    try:
        result = generate(args.output, units=args.units, **values)
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(2, f"Rectangular diffuser generation failed: {error}\n")
    print(json.dumps(result, indent=2, default=str))

if __name__ == "__main__":
    main()
