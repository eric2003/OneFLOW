#!/usr/bin/env python3
"""Generate the parameterized rectangular C-bend diffuser geometry.

The centreline starts at the origin tangent to +X and turns towards +Y.
Section width is radial (local normal); section height is parallel to +Z.
"""
from __future__ import annotations
import argparse, hashlib, json, math, sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[7]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))
from grid.stl_to_gmsh.swept_surface import build_swept_section_surface, inspect_swept_surface, write_binary_stl

CONTRACT_PATH = REPOSITORY_ROOT / "tools/mesh_contracts/examples/pipe_c_bend_rectangular_diffuser.json"
CONTRACT_DEFINITION = json.loads(CONTRACT_PATH.read_text(encoding="utf-8"))
_CENTERLINE = CONTRACT_DEFINITION["geometry"]["centerline"]["parameters"]
_SECTION = CONTRACT_DEFINITION["geometry"]["cross_section"]["parameters"]
DEFAULT_PARAMETERS = {
    "centerline_radius": _CENTERLINE["centerline_radius"],
    "arc_angles_degrees": tuple(_CENTERLINE["arc_angles_degrees"]),
    "station_width_height_pairs": tuple(
        tuple(pair) for pair in _SECTION["station_width_height_pairs"]
    ),
    "arc_divisions_per_segment": CONTRACT_DEFINITION.get(
        "discretization", {}
    ).get("arc_divisions_per_segment", 8),
}

def _validate_parameters(parameters=None):
    p = {**DEFAULT_PARAMETERS, **(parameters or {})}
    radius = p["centerline_radius"]
    if isinstance(radius, bool) or not math.isfinite(radius) or radius <= 0:
        raise ValueError("centerline_radius must be finite and positive")
    angles = tuple(p["arc_angles_degrees"])
    if not angles or any(isinstance(a, bool) or not math.isfinite(a) or a <= 0 for a in angles):
        raise ValueError("arc_angles_degrees must contain positive finite angles")
    if math.radians(sum(angles)) >= 2.0 * math.pi:
        raise ValueError("The centreline turn must be less than 360 degrees")
    pairs = tuple(tuple(float(v) for v in pair) for pair in p["station_width_height_pairs"])
    if len(pairs) < 2 or any(len(pair) != 3 for pair in pairs):
        raise ValueError("station_width_height_pairs needs [arc_length, width, height] entries")
    if any(not all(math.isfinite(v) for v in pair) for pair in pairs):
        raise ValueError("Section station values must be finite")
    if any(pair[1] <= 0 or pair[2] <= 0 for pair in pairs):
        raise ValueError("Section width and height must be positive")
    if any(pairs[i][0] >= pairs[i + 1][0] for i in range(len(pairs) - 1)):
        raise ValueError("Section station arc lengths must be strictly increasing")
    arc_length = radius * math.radians(sum(angles))
    if not math.isclose(pairs[0][0], 0.0, abs_tol=1e-10) or not math.isclose(pairs[-1][0], arc_length, rel_tol=1e-9, abs_tol=1e-10):
        raise ValueError("Section stations must span the complete curved centreline")
    divisions = p["arc_divisions_per_segment"]
    if isinstance(divisions, bool) or not isinstance(divisions, int) or divisions < 1:
        raise ValueError("arc_divisions_per_segment must be a positive integer")
    p["arc_angles_degrees"], p["station_width_height_pairs"] = angles, pairs
    return p

def centreline_frame(radius, angle_radians):
    sine, cosine = math.sin(angle_radians), math.cos(angle_radians)
    return ((radius*sine, radius*(1-cosine), 0.0),
            (cosine, sine, 0.0), (-sine, cosine, 0.0), (0.0, 0.0, 1.0))

def interpolate_section(arc_length, pairs):
    if arc_length < pairs[0][0]-1e-12 or arc_length > pairs[-1][0]+1e-12:
        raise ValueError("Requested section lies outside the profile stations")
    for left, right in zip(pairs, pairs[1:]):
        if arc_length <= right[0]+1e-12:
            f=(arc_length-left[0])/(right[0]-left[0])
            return left[1]+f*(right[1]-left[1]), left[2]+f*(right[2]-left[2])
    return pairs[-1][1], pairs[-1][2]

def build_stations(parameters=None):
    p=_validate_parameters(parameters); radius=p["centerline_radius"]
    breaks=[0.0]
    for angle in p["arc_angles_degrees"]: breaks.append(breaks[-1]+math.radians(angle))
    samples=[]
    for a,b in zip(breaks,breaks[1:]):
        samples.extend(a+(b-a)*i/p["arc_divisions_per_segment"] for i in range(p["arc_divisions_per_segment"]))
    samples.append(breaks[-1])
    stations=[]
    for theta in samples:
        s=radius*theta; width,height=interpolate_section(s,p["station_width_height_pairs"])
        centre,tangent,normal,_=centreline_frame(radius,theta)
        section=((-width/2,-height/2),(width/2,-height/2),(width/2,height/2),(-width/2,height/2))
        stations.append((centre,tangent,normal,section))
    return stations

def analytic_volume(parameters=None):
    pairs=_validate_parameters(parameters)["station_width_height_pairs"]
    volume=0.0
    for a,b in zip(pairs,pairs[1:]):
        ds=b[0]-a[0]; dw=b[1]-a[1]; dh=b[2]-a[2]
        volume += ds*(a[1]*a[2]+(a[1]*dh+a[2]*dw)/2+dw*dh/3)
    return volume

def generate(output, parameters=None, *, units="m"):
    p=_validate_parameters(parameters); output=Path(output).expanduser().resolve()
    if output.suffix.lower()!=".stl": raise ValueError("Output path must use .stl")
    if output==REPOSITORY_ROOT or REPOSITORY_ROOT in output.parents:
        raise ValueError("Generated geometry must be written outside the source tree")
    if units not in {"m","mm","cm","in"}: raise ValueError("Unsupported geometry units")
    vertices,faces,labels=build_swept_section_surface(build_stations(p))
    surface=inspect_swept_surface(vertices,faces)
    if not surface["watertight"]: raise ValueError(f"Generated C-bend shell is not watertight: {surface}")
    expected=analytic_volume(p)
    surface["analytic_volume"]=expected
    surface["relative_volume_error"]=abs(surface["signed_volume"]-expected)/expected
    if surface["relative_volume_error"]>0.01: raise ValueError(f"Triangulated shell differs from analytic volume by >1%: {surface}")
    output.parent.mkdir(parents=True,exist_ok=True)
    write_binary_stl(output,vertices,faces,"OneFLOW rectangular C-bend diffuser")
    regions={}
    for name in ("wall","inflow","outflow"):
        selected=[face for face,label in zip(faces,labels) if label==name]
        patch=output.parent/f"{output.stem}.{name}.stl"
        write_binary_stl(patch,vertices,selected,f"C-bend {name}")
        regions[name]={"file":patch.name,"triangle_count":len(selected),"sha256":hashlib.sha256(patch.read_bytes()).hexdigest()}
    region_manifest={"schema":"oneflow.stl-surface-regions","version":1,"closed_surface_file":output.name,
        "closed_surface_sha256":hashlib.sha256(output.read_bytes()).hexdigest(),"regions":regions}
    region_path=output.parent/"region_manifest.json"
    region_path.write_text(json.dumps(region_manifest,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    definition={"kind":"rectangular_c_bend_diffuser","units":units,"parameters":p}
    source=Path(__file__).resolve()
    manifest={"schema":"oneflow.stl-geometry-manifest","version":1,
        "asset_id":"geometry.variable_section_duct.rectangular_c_bend_diffuser",
        "geometry":"rectangular_c_bend_diffuser","units":units,"parameters":p,"definition":definition,
        "definition_sha256":hashlib.sha256(json.dumps(definition,sort_keys=True,separators=(",",":")).encode()).hexdigest(),
        "generator":{"source":source.relative_to(REPOSITORY_ROOT).as_posix(),"source_sha256":hashlib.sha256(source.read_bytes()).hexdigest()},
        "surface":surface,"region_manifest":region_path.name,
        "region_triangle_counts":{name:item["triangle_count"] for name,item in regions.items()},
        "stl_file":output.name,"stl_sha256":hashlib.sha256(output.read_bytes()).hexdigest(),
        "surface_remeshing":{"method":"Gmsh region-aware reconstruction: Coherence Mesh + CreateTopology + CreateGeometry, then boundary 2D remeshing during the -3 run",
            "target_size_source":"route mesh_size","region_semantics":"wall/inflow/outflow restored from checksum-bound region manifest"},
        "intended_gmsh_physical_groups":{"surface":["wall","inflow","outflow"],"volume":["fluid_domain"]}}
    sidecar=output.with_suffix(".geometry.json")
    sidecar.write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    return {"stl":output,"manifest":sidecar,"region_manifest_path":region_path,**manifest}

def build_occ_geo(mesh_size=0.02, parameters=None, msh_version=4.1):
    if not math.isfinite(mesh_size) or mesh_size<=0: raise ValueError("mesh_size must be finite and positive")
    if msh_version not in {2.2,4.1}: raise ValueError("msh_version must be 2.2 or 4.1")
    p=_validate_parameters(parameters); stations=build_stations(p)
    point_tag=curve_tag=1; loop_tag=1001; loop_tags=[]
    lines=['// Generated by OneFLOW rectangular C-bend diffuser OCC route.',
        '// Formula and section stations are shared with the Manual STL route.',
        'SetFactory("OpenCASCADE");',f"Mesh.MeshSizeMin = {mesh_size:.17g};",
        f"Mesh.MeshSizeMax = {mesh_size:.17g};",f"Mesh.MshFileVersion = {msh_version:.1f};","Mesh.Algorithm3D = 1;"]
    for centre,_tangent,normal,section in stations:
        tags=[]
        for u,v in section:
            xyz=tuple(centre[k]+u*normal[k]+v*(0.0,0.0,1.0)[k] for k in range(3))
            lines.append(f"Point({point_tag}) = {{{xyz[0]:.17g}, {xyz[1]:.17g}, {xyz[2]:.17g}, {mesh_size:.17g}}};")
            tags.append(point_tag); point_tag+=1
        curves=[]
        for i in range(4):
            lines.append(f"Line({curve_tag}) = {{{tags[i]}, {tags[(i+1)%4]}}};")
            curves.append(curve_tag); curve_tag+=1
        lines.append(f"Curve Loop({loop_tag}) = {{{', '.join(map(str,curves))}}};")
        loop_tags.append(loop_tag); loop_tag+=1
    lines += [f"ThruSections(1) = {{{', '.join(map(str,loop_tags))}}};",
        "fluid[] = {1};","boundary[] = Abs(Boundary{ Volume{fluid[]}; });"]
    start=stations[0][0]; end=stations[-1][0]
    w0,h0=interpolate_section(0,p["station_width_height_pairs"])
    total_s=p["centerline_radius"]*math.radians(sum(p["arc_angles_degrees"]))
    w1,h1=interpolate_section(total_s,p["station_width_height_pairs"])
    eps=max(1e-6,mesh_size*1e-3)
    ib=(start[0]-eps,start[1]-w0,-h0,start[0]+eps,start[1]+w0,h0)
    ob=(end[0]-w1,end[1]-eps,-h1,end[0]+w1,end[1]+eps,h1)
    lines += ["inlet[] = Surface In BoundingBox{"+", ".join(f"{v:.17g}" for v in ib)+"};",
        "outlet[] = Surface In BoundingBox{"+", ".join(f"{v:.17g}" for v in ob)+"};",
        "wall[] = boundary[];","wall[] -= inlet[];","wall[] -= outlet[];",
        'Physical Surface("wall", 1) = {wall[]};',
        'Physical Surface("inflow", 2) = {inlet[]};',
        'Physical Surface("outflow", 3) = {outlet[]};',
        'Physical Volume("fluid_domain", 1) = {fluid[]};']
    return "\n".join(lines)+"\n"

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True); parser.add_argument("--units",default="m")
    args=parser.parse_args()
    try: result=generate(args.output,units=args.units)
    except (OSError,ValueError) as error: parser.exit(2,f"C-bend geometry generation failed: {error}\n")
    print(json.dumps(result,indent=2,default=str))

if __name__=="__main__": main()
