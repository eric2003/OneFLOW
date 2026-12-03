from __future__ import annotations
import argparse, hashlib, json, math, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from grid.stl_to_gmsh.swept_surface import build_swept_section_surface, inspect_swept_surface, write_binary_stl
DEFAULT = {"length": 4.0, "across_flats": 1.0, "axial_divisions": 16, "units": "m"}

def build_stations(**parameters):
    p = {**DEFAULT, **parameters}
    for name in ("length", "across_flats"):
        if not math.isfinite(p[name]) or p[name] <= 0:
            raise ValueError(f"{name} must be finite and positive")
    n = p["axial_divisions"]
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise ValueError("axial_divisions must be an integer >= 1")
    radius = p["across_flats"] / math.sqrt(3.0)
    section = tuple((radius * math.cos(math.radians(60 * i)),
                     radius * math.sin(math.radians(60 * i))) for i in range(6))
    return [((p["length"] * i / n, 0.0, 0.0), (1.0, 0.0, 0.0),
             (0.0, 1.0, 0.0), section) for i in range(n + 1)]

def generate(output, **parameters):
    p = {**DEFAULT, **parameters}
    if p["units"] not in {"m", "mm", "cm", "in"}: raise ValueError("Unsupported units")
    target = Path(output).expanduser().resolve()
    if target.suffix.lower() != ".stl": raise ValueError("Output must be an STL file")
    if target == ROOT or ROOT in target.parents:
        raise ValueError("Generated assets must stay outside the source tree")
    vertices, faces, labels = build_swept_section_surface(build_stations(**p))
    surface = inspect_swept_surface(vertices, faces)
    if not surface["watertight"]: raise ValueError(f"Non-watertight hexagonal shell: {surface}")
    area = math.sqrt(3.0) * p["across_flats"] ** 2 / 2.0
    exact_volume = p["length"] * area
    if abs(surface["signed_volume"] - exact_volume) > max(1e-12, exact_volume * 1e-10):
        raise ValueError("STL volume differs from analytic regular-hexagon volume")
    target.parent.mkdir(parents=True, exist_ok=True)
    write_binary_stl(target, vertices, faces, "OneFLOW regular hexagonal duct")
    regions = {}
    for name in ("wall", "inflow", "outflow"):
        region_faces = [face for face, label in zip(faces, labels) if label == name]
        region_path = target.parent / f"{target.stem}.{name}.stl"
        write_binary_stl(region_path, vertices, region_faces, name)
        regions[name] = {"file": region_path.name, "triangle_count": len(region_faces),
                         "sha256": hashlib.sha256(region_path.read_bytes()).hexdigest()}
    region_manifest = {"schema": "oneflow.stl-surface-regions", "version": 1,
        "closed_surface_file": target.name,
        "closed_surface_sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
        "regions": regions}
    region_path = target.parent / "region_manifest.json"
    region_path.write_text(json.dumps(region_manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    definition = {"kind": "straight_regular_hexagonal_duct", "units": p["units"], "parameters": p}
    source = Path(__file__).resolve()
    manifest = {"schema": "oneflow.stl-geometry-manifest", "version": 1,
        "asset_id": "geometry.straight_duct.hexagonal_duct", "geometry": "straight_hexagonal_duct",
        "units": p["units"], "parameters": p, "definition": definition,
        "definition_sha256": hashlib.sha256(json.dumps(definition, sort_keys=True, separators=(",", ":")).encode()).hexdigest(),
        "generator": {"source": source.relative_to(ROOT).as_posix(),
                      "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest()},
        "surface": surface, "region_manifest": region_path.name,
        "region_triangle_counts": {k: v["triangle_count"] for k, v in regions.items()},
        "stl_file": target.name, "stl_sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
        "intended_gmsh_physical_groups": {"surface": ["wall", "inflow", "outflow"], "volume": ["fluid_domain"]},
        "notes": "Ideal straight internal-flow channel with a constant regular hexagonal cross-section; not a detailed fuel-pin bundle or a reproduction of a published test article."}
    manifest_path = target.with_suffix(".geometry.json")
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return {"stl": target, "surface": surface, "manifest": manifest_path}

def main():
    parser = argparse.ArgumentParser(description="Generate a regular hexagonal straight-duct STL.")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--length", type=float, default=DEFAULT["length"])
    parser.add_argument("--across-flats", type=float, default=DEFAULT["across_flats"])
    parser.add_argument("--axial-divisions", type=int, default=DEFAULT["axial_divisions"])
    parser.add_argument("--units", default=DEFAULT["units"])
    a = parser.parse_args()
    try:
        result = generate(a.output, length=a.length, across_flats=a.across_flats,
                          axial_divisions=a.axial_divisions, units=a.units)
    except (ValueError, OSError) as exc:
        parser.exit(2, f"{exc}\n")
    print(json.dumps({k: str(v) if isinstance(v, Path) else v for k, v in result.items()}, indent=2))
if __name__ == "__main__": main()
