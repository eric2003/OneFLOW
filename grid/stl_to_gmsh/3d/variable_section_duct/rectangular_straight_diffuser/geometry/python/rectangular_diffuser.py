#!/usr/bin/env python3
"""Configuration-driven straight rectangular diffuser geometry."""
from __future__ import annotations
import argparse, hashlib, json, math, sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from grid.stl_to_gmsh.swept_surface import build_swept_section_surface, inspect_swept_surface, write_binary_stl

PROFILE_KEYS = ("y_min", "y_max", "z_min", "z_max")
SUPPORTED_UNITS = {"m", "mm", "cm", "in"}

WALL_PATCHES = ("wall_bottom", "wall_right", "wall_top", "wall_left")
SURFACE_PATCHES = (*WALL_PATCHES, "inflow", "outflow")


def _surface_patch_labels(face_count: int, station_count: int) -> list[str]:
    """Map shared polygon-sweep face ordering to four walls and two caps."""
    labels: list[str] = []
    for _ in range(station_count - 1):
        for patch in WALL_PATCHES:
            labels.extend((patch, patch))
    labels.extend(("inflow", "inflow", "outflow", "outflow"))
    if len(labels) != face_count:
        raise RuntimeError(
            "Shared sweep face ordering changed; rectangular patch mapping needs review"
        )
    return labels


def load_config(path: str | Path) -> dict[str, Any]:
    config_path = Path(path).expanduser().resolve()
    value = json.loads(config_path.read_text(encoding="utf-8"))
    validate_config(value)
    value["_config_path"] = str(config_path)
    return value

def validate_config(config: dict[str, Any]) -> dict[str, Any]:
    if not isinstance(config, dict) or config.get("schema") != "oneflow.rectangular-diffuser" or config.get("version") != 1:
        raise ValueError("Unsupported rectangular diffuser configuration")
    if config.get("units", "m") not in SUPPORTED_UNITS:
        raise ValueError("Unsupported geometry units")
    geometry = config.get("geometry")
    if not isinstance(geometry, dict) or geometry.get("kind") != "straight_rectangular_diffuser":
        raise ValueError("geometry.kind must be straight_rectangular_diffuser")
    if geometry.get("axis", "x") != "x":
        raise ValueError("Only straight diffusers aligned with the X axis are supported")
    if geometry.get("interpolation", "linear") != "linear":
        raise ValueError("Only linear station interpolation is currently supported")
    stations = geometry.get("stations")
    if not isinstance(stations, list) or len(stations) < 2:
        raise ValueError("At least two cross-section stations are required")
    previous_x = None
    for index, station in enumerate(stations):
        values = [station.get("x"), *(station.get(key) for key in PROFILE_KEYS)]
        if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) for v in values):
            raise ValueError(f"Station {index} coordinates must be finite numbers")
        x, ymin, ymax, zmin, zmax = values
        if previous_x is not None and x <= previous_x:
            raise ValueError("Station x coordinates must be strictly increasing")
        if ymax <= ymin or zmax <= zmin:
            raise ValueError(f"Station {index} must have positive width and height")
        if index < len(stations) - 1:
            divisions = station.get("divisions_to_next", 1)
            if isinstance(divisions, bool) or not isinstance(divisions, int) or divisions < 1:
                raise ValueError("divisions_to_next must be a positive integer")
        previous_x = x
    return config

def sample_stations(config: dict[str, Any]) -> list[tuple]:
    """Linearly interpolate all four wall coordinates between input stations."""
    validate_config(config)
    source = config["geometry"]["stations"]
    sampled = []
    for left, right in zip(source, source[1:]):
        divisions = left.get("divisions_to_next", 1)
        for step in range(divisions):
            f = step / divisions
            x = left["x"] + f * (right["x"] - left["x"])
            b = {key: left[key] + f * (right[key] - left[key]) for key in PROFILE_KEYS}
            section = ((b["y_min"], b["z_min"]), (b["y_max"], b["z_min"]),
                       (b["y_max"], b["z_max"]), (b["y_min"], b["z_max"]))
            sampled.append(((x, 0., 0.), (1., 0., 0.), (0., 1., 0.), section))
    last = source[-1]
    section = ((last["y_min"], last["z_min"]), (last["y_max"], last["z_min"]),
               (last["y_max"], last["z_max"]), (last["y_min"], last["z_max"]))
    sampled.append(((last["x"], 0., 0.), (1., 0., 0.), (0., 1., 0.), section))
    return sampled

def analytic_volume(config: dict[str, Any]) -> float:
    """Exact volume integral for linearly varying rectangular bounds per segment."""
    validate_config(config)
    total = 0.
    for a, b in zip(config["geometry"]["stations"], config["geometry"]["stations"][1:]):
        dx = b["x"] - a["x"]
        w0, w1 = a["y_max"] - a["y_min"], b["y_max"] - b["y_min"]
        h0, h1 = a["z_max"] - a["z_min"], b["z_max"] - b["z_min"]
        dw, dh = w1 - w0, h1 - h0
        total += dx * (w0*h0 + (w0*dh + h0*dw)/2. + dw*dh/3.)
    return total

def build_occ_geo(config: dict[str, Any], mesh_size: float, msh_version: float = 4.1) -> str:
    """Build an inspectable OCC loft from the same sampled sections as STL."""
    validate_config(config)
    if isinstance(mesh_size, bool) or not math.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("mesh_size must be finite and positive")
    if msh_version not in {2.2, 4.1}:
        raise ValueError("msh_version must be 2.2 or 4.1")
    stations = sample_stations(config)
    xs = [s[0][0] for s in stations]
    ys = [p[0] for s in stations for p in s[3]]
    zs = [p[1] for s in stations for p in s[3]]
    eps = max(1.e-5, (xs[-1]-xs[0])*1.e-6)
    clearance = max(eps, max(max(ys)-min(ys), max(zs)-min(zs))*1.e-5)
    lines = ['// OneFLOW configuration-driven rectangular diffuser.',
             'SetFactory("OpenCASCADE");',
             f"Mesh.MeshSizeMin = {mesh_size:.17g};",
             f"Mesh.MeshSizeMax = {mesh_size:.17g};",
             f"Mesh.MshFileVersion = {msh_version:.1f};", "Mesh.Algorithm3D = 1;"]
    point_tag, curve_tag, loop_tag, loops = 1, 1, 1001, []
    for center, _tangent, _normal, section in stations:
        points = []
        for y, z in section:
            lines.append(f"Point({point_tag}) = {{{center[0]:.17g}, {y:.17g}, {z:.17g}, {mesh_size:.17g}}};")
            points.append(point_tag); point_tag += 1
        curves = []
        for i in range(4):
            lines.append(f"Line({curve_tag}) = {{{points[i]}, {points[(i+1)%4]}}};")
            curves.append(curve_tag); curve_tag += 1
        lines.append(f"Curve Loop({loop_tag}) = {{{', '.join(map(str, curves))}}};")
        loops.append(loop_tag); loop_tag += 1
    lines += [
        f"ThruSections(1) = {{{', '.join(map(str, loops))}}};",
        "fluid[] = {1};", "boundary[] = Abs(Boundary{ Volume{fluid[]}; });",
        f"inlet[] = Surface In BoundingBox{{{xs[0]-eps:.17g}, {min(ys)-clearance:.17g}, {min(zs)-clearance:.17g}, {xs[0]+eps:.17g}, {max(ys)+clearance:.17g}, {max(zs)+clearance:.17g}}};",
        f"outlet[] = Surface In BoundingBox{{{xs[-1]-eps:.17g}, {min(ys)-clearance:.17g}, {min(zs)-clearance:.17g}, {xs[-1]+eps:.17g}, {max(ys)+clearance:.17g}, {max(zs)+clearance:.17g}}};",
        "wall[] = boundary[];", "wall[] -= inlet[];", "wall[] -= outlet[];",
        'Physical Surface("wall", 1) = {wall[]};',
        'Physical Surface("inflow", 2) = {inlet[]};',
        'Physical Surface("outflow", 3) = {outlet[]};',
        'Physical Volume("fluid_domain", 1) = {fluid[]};']
    return "\n".join(lines) + "\n"

def generate_stl(config_path: str | Path, output: str | Path) -> dict[str, Any]:
    config_path = Path(config_path).expanduser().resolve()
    config = load_config(config_path)
    target = Path(output).expanduser().resolve()
    if target.suffix.lower() != ".stl":
        raise ValueError("Output path must use .stl")
    if target == ROOT or ROOT in target.parents:
        raise ValueError("Generated geometry must be written outside the source tree")
    stations = sample_stations(config)
    vertices, faces, _ = build_swept_section_surface(stations)
    labels = _surface_patch_labels(len(faces), len(stations))
    surface = inspect_swept_surface(vertices, faces)
    if not surface["watertight"]:
        raise ValueError(f"Generated diffuser shell is not watertight: {surface}")
    expected = analytic_volume(config)
    surface["analytic_volume"] = expected
    surface["relative_volume_error"] = abs(surface["signed_volume"]-expected)/expected
    tolerance = float(config.get("validation", {}).get("relative_volume_tolerance", .01))
    if not math.isfinite(tolerance) or tolerance <= 0 or surface["relative_volume_error"] > tolerance:
        raise ValueError(f"Triangulated shell volume differs from analytic volume: {surface}")
    target.parent.mkdir(parents=True, exist_ok=True)
    write_binary_stl(target, vertices, faces, "OneFLOW rectangular straight diffuser")
    regions = {}
    for name in ("wall", "inflow", "outflow"):
        patch_labels = WALL_PATCHES if name == "wall" else (name,)
        selected = [face for face, label in zip(faces, labels) if label in patch_labels]
        patch = target.parent / f"{target.stem}.{name}.stl"
        write_binary_stl(patch, vertices, selected, f"rectangular diffuser {name}")
        regions[name] = {"file": patch.name, "triangle_count": len(selected),
                         "sha256": hashlib.sha256(patch.read_bytes()).hexdigest()}
    region = {"schema":"oneflow.stl-surface-regions", "version":1,
              "closed_surface_file":target.name,
              "closed_surface_sha256":hashlib.sha256(target.read_bytes()).hexdigest(),
              "regions":regions}
    region_path = target.parent / "region_manifest.json"
    region_path.write_text(json.dumps(region, indent=2, sort_keys=True)+"\n", encoding="utf-8")
    patch_records = {}
    for patch_name in SURFACE_PATCHES:
        selected = [face for face, label in zip(faces, labels) if label == patch_name]
        patch_path = target.parent / f"{target.stem}.{patch_name}.stl"
        write_binary_stl(patch_path, vertices, selected, f"rectangular diffuser {patch_name}")
        patch_records[patch_name] = {
            "file": patch_path.name,
            "triangle_count": len(selected),
            "sha256": hashlib.sha256(patch_path.read_bytes()).hexdigest(),
            "physical_region": "wall" if patch_name in WALL_PATCHES else patch_name,
        }
    patch_manifest = {
        "schema": "oneflow.stl-surface-patches",
        "version": 1,
        "closed_surface_file": target.name,
        "closed_surface_sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
        "patches": patch_records,
        "physical_groups": {
            "wall": list(WALL_PATCHES), "inflow": ["inflow"], "outflow": ["outflow"]
        },
    }
    patch_path = target.parent / "surface_patch_manifest.json"
    patch_path.write_text(
        json.dumps(patch_manifest, indent=2, sort_keys=True)+"\n", encoding="utf-8"
    )
    manifest = {
        "schema":"oneflow.stl-geometry-manifest", "version":1,
        "asset_id":f"geometry.variable_section_duct.{config['id']}",
        "geometry":"straight_rectangular_diffuser", "units":config.get("units","m"),
        "configuration":config_path.name,
        "configuration_sha256":hashlib.sha256(config_path.read_bytes()).hexdigest(),
        "parameters":config["geometry"], "surface":surface,
        "region_manifest":region_path.name,
        "surface_patch_manifest":patch_path.name,
        "region_triangle_counts":{k:v["triangle_count"] for k,v in regions.items()},
        "surface_patch_triangle_counts":{k:v["triangle_count"] for k,v in patch_records.items()},
        "stl_file":target.name, "stl_sha256":hashlib.sha256(target.read_bytes()).hexdigest(),
        "intended_gmsh_physical_groups":{"surface":["wall","inflow","outflow"],"volume":["fluid_domain"]},
        "provenance":config.get("provenance",{})}
    sidecar = target.with_suffix(".geometry.json")
    sidecar.write_text(json.dumps(manifest, indent=2, sort_keys=True)+"\n", encoding="utf-8")
    return {"stl":str(target), "manifest":str(sidecar), "region_manifest":str(region_path),
            "surface_patch_manifest":str(patch_path), "surface":surface,
            "region_triangle_counts":manifest["region_triangle_counts"],
            "surface_patch_triangle_counts":manifest["surface_patch_triangle_counts"]}

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        print(json.dumps(generate_stl(args.config, args.output), indent=2))
    except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as error:
        parser.exit(2, f"Rectangular diffuser generation failed: {error}\n")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
