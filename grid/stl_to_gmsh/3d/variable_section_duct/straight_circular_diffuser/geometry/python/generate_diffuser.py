#!/usr/bin/env python3
"""Generate a cosine-profile straight circular diffuser surface and regions."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[7]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

from grid.stl_to_gmsh.swept_surface import build_swept_surface, inspect_swept_surface, write_binary_stl

DEFAULT_PARAMETERS = {
    "inlet_diameter": 1.0, "outlet_diameter": 2.0,
    "inlet_length": 2.0, "diffuser_length": 4.0, "outlet_length": 2.0,
    "inlet_divisions": 8, "diffuser_divisions": 32, "outlet_divisions": 8,
    "circumferential_divisions": 48,
}


def cosine_radius(x: float, inlet_radius: float, outlet_radius: float, length: float) -> float:
    """Smoothly interpolate radius from inlet to outlet over 0 <= x <= length."""
    if not all(math.isfinite(value) for value in (x,inlet_radius,outlet_radius,length)):
        raise ValueError("Cosine-profile inputs must be finite")
    if length <= 0 or inlet_radius <= 0 or outlet_radius <= 0:
        raise ValueError("Length and endpoint radii must be positive")
    if x < 0 or x > length:
        raise ValueError("x must lie inside the diffuser section")
    return inlet_radius+(outlet_radius-inlet_radius)*(1.0-math.cos(math.pi*x/length))/2.0


def build_stations(**overrides):
    p = {**DEFAULT_PARAMETERS,**overrides}
    dimensions = ("inlet_diameter","outlet_diameter","inlet_length","diffuser_length","outlet_length")
    if any(not math.isfinite(p[key]) or p[key] <= 0 for key in dimensions):
        raise ValueError("Diameters and section lengths must be finite and positive")
    for key,minimum in (("inlet_divisions",1),("diffuser_divisions",2),
                        ("outlet_divisions",1),("circumferential_divisions",8)):
        value = p[key]
        if isinstance(value,bool) or not isinstance(value,int) or value < minimum:
            raise ValueError(f"{key} must be an integer >= {minimum}")

    r0,r1 = p["inlet_diameter"]/2.0,p["outlet_diameter"]/2.0
    stations = []
    for i in range(p["inlet_divisions"]+1):
        x = -p["inlet_length"]+p["inlet_length"]*i/p["inlet_divisions"]
        stations.append(((x,0.0,0.0),(1.0,0.0,0.0),(0.0,1.0,0.0),r0))
    for i in range(1,p["diffuser_divisions"]+1):
        x = p["diffuser_length"]*i/p["diffuser_divisions"]
        radius = cosine_radius(x,r0,r1,p["diffuser_length"])
        stations.append(((x,0.0,0.0),(1.0,0.0,0.0),(0.0,1.0,0.0),radius))
    for i in range(1,p["outlet_divisions"]+1):
        x = p["diffuser_length"]+p["outlet_length"]*i/p["outlet_divisions"]
        stations.append(((x,0.0,0.0),(1.0,0.0,0.0),(0.0,1.0,0.0),r1))
    return stations


def analytic_volume(parameters):
    p = {**DEFAULT_PARAMETERS,**parameters}
    r0,r1 = p["inlet_diameter"]/2.0,p["outlet_diameter"]/2.0
    mean,amplitude = (r0+r1)/2.0,(r1-r0)/2.0
    transition = p["diffuser_length"]*(mean**2+amplitude**2/2.0)
    return math.pi*(r0**2*p["inlet_length"]+transition+r1**2*p["outlet_length"])


def generate(output, *, units="m", **overrides):
    output = Path(output).expanduser().resolve()
    if output.suffix.lower() != ".stl":
        raise ValueError("Output path must use .stl")
    if output == REPOSITORY_ROOT or REPOSITORY_ROOT in output.parents:
        raise ValueError("Write generated assets outside the source tree")
    if units not in {"m","mm","cm","in"}:
        raise ValueError("Unsupported units")
    p = {**DEFAULT_PARAMETERS,**overrides}
    stations = build_stations(**p)
    vertices,faces,labels = build_swept_surface(stations,p["circumferential_divisions"])
    surface = inspect_swept_surface(vertices,faces)
    if not surface["watertight"]:
        raise ValueError(f"Generated diffuser shell is not a valid closed surface: {surface}")
    expected_volume = analytic_volume(p)
    surface["analytic_volume"] = expected_volume
    surface["relative_volume_error"] = abs(surface["signed_volume"]-expected_volume)/expected_volume
    if surface["relative_volume_error"] > 0.01:
        raise ValueError(f"Surface volume differs from analytic volume by >1%: {surface}")

    output.parent.mkdir(parents=True,exist_ok=True)
    write_binary_stl(output,vertices,faces,"OneFLOW straight circular diffuser")
    region_records = {}
    for name in ("wall","inflow","outflow"):
        selected = [face for face,label in zip(faces,labels) if label == name]
        patch = output.parent/f"{output.stem}.{name}.stl"
        write_binary_stl(patch,vertices,selected,f"diffuser {name}")
        region_records[name] = {
            "file":patch.name,"triangle_count":len(selected),
            "sha256":hashlib.sha256(patch.read_bytes()).hexdigest(),
        }
    region_manifest = {
        "schema":"oneflow.stl-surface-regions","version":1,
        "closed_surface_file":output.name,
        "closed_surface_sha256":hashlib.sha256(output.read_bytes()).hexdigest(),
        "regions":region_records,
    }
    region_path = output.parent/"region_manifest.json"
    region_path.write_text(json.dumps(region_manifest,indent=2,sort_keys=True)+"\n",encoding="utf-8")

    definition = {"kind":"straight_circular_diffuser_cosine_profile","units":units,"parameters":p}
    source = Path(__file__).resolve()
    manifest = {
        "schema":"oneflow.stl-geometry-manifest","version":1,
        "asset_id":"geometry.variable_section_duct.straight_circular_diffuser",
        "geometry":"straight_circular_diffuser_cosine_profile",
        "units":units,"parameters":p,"definition":definition,
        "definition_sha256":hashlib.sha256(json.dumps(definition,sort_keys=True,separators=(",",":")).encode()).hexdigest(),
        "generator":{"source":source.relative_to(REPOSITORY_ROOT).as_posix(),
                     "source_sha256":hashlib.sha256(source.read_bytes()).hexdigest()},
        "surface":surface,"region_manifest":region_path.name,
        "region_triangle_counts":{name:item["triangle_count"] for name,item in region_records.items()},
        "stl_file":output.name,"stl_sha256":hashlib.sha256(output.read_bytes()).hexdigest(),
        "intended_gmsh_physical_groups":{"surface":["wall","inflow","outflow"],"volume":["fluid_domain"]},
        "notes":"Cosine radius interpolation; end caps are inflow/outflow boundary patches, not solid walls.",
    }
    sidecar = output.with_suffix(".geometry.json")
    sidecar.write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    return {"stl":output,"manifest":sidecar,"region_manifest_path":region_path,**manifest}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    for name in ("inlet_diameter","outlet_diameter","inlet_length","diffuser_length","outlet_length"):
        parser.add_argument("--"+name.replace("_","-"),type=float,default=DEFAULT_PARAMETERS[name])
    for name in ("inlet_divisions","diffuser_divisions","outlet_divisions","circumferential_divisions"):
        parser.add_argument("--"+name.replace("_","-"),type=int,default=DEFAULT_PARAMETERS[name])
    parser.add_argument("--units",default="m")
    args = parser.parse_args()
    parameters = {key:value for key,value in vars(args).items() if key not in {"output","units"}}
    try:
        report = generate(args.output,units=args.units,**parameters)
    except (OSError,ValueError) as error:
        parser.exit(2,f"Diffuser generation failed: {error}\n")
    print(json.dumps(report,indent=2,default=str))


if __name__ == "__main__":
    main()
