#!/usr/bin/env python3
"""Generate a constant-diameter S-bend pipe surface and named STL regions."""
from __future__ import annotations
import argparse, hashlib, json, math, struct
from collections import Counter
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[7]
DEFAULT_PARAMETERS = {
    "radius": 0.5, "centerline_radius": 5.0, "inlet_length": 3.0,
    "outlet_length": 3.0, "arc_angle_degrees": 30.0,
    "circumferential_divisions": 48, "arc_divisions": 24,
    "inlet_divisions": 12, "outlet_divisions": 12,
}

def _cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def _sub(a,b): return tuple(a[i]-b[i] for i in range(3))
def _dot(a,b): return sum(a[i]*b[i] for i in range(3))
def _norm(a): return math.sqrt(_dot(a,a))

def build_centerline(centerline_radius=5.0,inlet_length=3.0,outlet_length=3.0,
                     arc_angle_degrees=30.0,arc_divisions=24,inlet_divisions=12,outlet_divisions=12):
    values=(centerline_radius,inlet_length,outlet_length,arc_angle_degrees)
    if any(not math.isfinite(v) for v in values): raise ValueError("Centerline parameters must be finite.")
    if centerline_radius<=0 or inlet_length<=0 or outlet_length<=0: raise ValueError("Centerline radius and straight lengths must be positive.")
    if not 0<arc_angle_degrees<90: raise ValueError("arc_angle_degrees must be in (0, 90).")
    if arc_divisions<2 or inlet_divisions<1 or outlet_divisions<1: raise ValueError("Use >=2 arc and >=1 straight divisions.")
    angle=math.radians(arc_angle_degrees); stations=[]
    for i in range(inlet_divisions+1):
        x=-inlet_length+inlet_length*i/inlet_divisions
        stations.append(((x,0.,0.),(1.,0.,0.),(0.,1.,0.)))
    for i in range(1,arc_divisions+1):
        phi=angle*i/arc_divisions
        stations.append(((centerline_radius*math.sin(phi),centerline_radius*(1-math.cos(phi)),0.),
                         (math.cos(phi),math.sin(phi),0.),(-math.sin(phi),math.cos(phi),0.)))
    first_end=(centerline_radius*math.sin(angle),centerline_radius*(1-math.cos(angle)),0.)
    for i in range(1,arc_divisions+1):
        phi=angle*i/arc_divisions; heading=angle-phi
        center=(first_end[0]+centerline_radius*(math.sin(angle)-math.sin(heading)),
                first_end[1]+centerline_radius*(math.cos(heading)-math.cos(angle)),0.)
        stations.append((center,(math.cos(heading),math.sin(heading),0.),(-math.sin(heading),math.cos(heading),0.)))
    end=(2*centerline_radius*math.sin(angle),2*centerline_radius*(1-math.cos(angle)),0.)
    for i in range(1,outlet_divisions+1):
        x=outlet_length*i/outlet_divisions
        stations.append(((end[0]+x,end[1],0.),(1.,0.,0.),(0.,1.,0.)))
    return stations

def build_surface(radius=0.5,centerline_radius=5.0,inlet_length=3.,outlet_length=3.,
                  arc_angle_degrees=30.,circumferential_divisions=48,arc_divisions=24,
                  inlet_divisions=12,outlet_divisions=12):
    if not math.isfinite(radius) or radius<=0: raise ValueError("Pipe radius must be finite and positive.")
    if centerline_radius<=radius: raise ValueError("centerline_radius must exceed pipe radius.")
    if circumferential_divisions<8: raise ValueError("Use at least 8 circumferential divisions.")
    stations=build_centerline(centerline_radius,inlet_length,outlet_length,arc_angle_degrees,
                               arc_divisions,inlet_divisions,outlet_divisions)
    n=circumferential_divisions; vertices=[]
    for center,_tangent,normal in stations:
        for j in range(n):
            alpha=2*math.pi*j/n
            vertices.append(tuple(center[k]+radius*(math.cos(alpha)*normal[k]+(math.sin(alpha) if k==2 else 0.) )
                                  for k in range(3)))
    faces=[]; labels=[]
    for i in range(len(stations)-1):
        for j in range(n):
            a,b=i*n+j,i*n+(j+1)%n; c,d=(i+1)*n+(j+1)%n,(i+1)*n+j
            faces.extend(((a,b,c),(a,c,d))); labels.extend(("wall","wall"))
    inlet_center=len(vertices); vertices.append(stations[0][0])
    outlet_center=len(vertices); vertices.append(stations[-1][0]); last=(len(stations)-1)*n
    for j in range(n):
        nxt=(j+1)%n
        faces.extend(((inlet_center,nxt,j),(outlet_center,last+j,last+nxt)))
        labels.extend(("inflow","outflow"))
    signed=sum(_dot(vertices[a],_cross(vertices[b],vertices[c]))/6 for a,b,c in faces)
    if signed<0: faces=[(a,c,b) for a,b,c in faces]
    return vertices,faces,labels

def inspect_surface(vertices,faces):
    uses,directed=Counter(),Counter(); parent=list(range(len(vertices))); area=volume=0.; degenerate=0
    def find(x):
        while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
        return x
    for a,b,c in faces:
        for x,y in ((a,b),(b,c),(c,a)):
            rx,ry=find(x),find(y)
            if rx!=ry: parent[ry]=rx
        pa,pb,pc=vertices[a],vertices[b],vertices[c]; cross=_cross(_sub(pb,pa),_sub(pc,pa))
        mag=_norm(cross); area+=.5*mag; volume+=_dot(pa,_cross(pb,pc))/6; degenerate+=mag<=1e-14
        for x,y in ((a,b),(b,c),(c,a)): uses[(min(x,y),max(x,y))]+=1; directed[(x,y)]+=1
    components=len({find(i) for i in range(len(vertices))})
    bad=sum(v!=2 for v in uses.values())
    inconsistent=sum(directed[(x,y)]!=1 or directed[(y,x)]!=1 for x,y in uses)
    return {"vertex_count":len(vertices),"triangle_count":len(faces),"connected_component_count":components,
            "boundary_or_nonmanifold_edge_count":bad,"inconsistently_oriented_edge_count":inconsistent,
            "degenerate_triangle_count":degenerate,"surface_area":area,"signed_volume":volume,
            "watertight":components==1 and bad==0 and inconsistent==0}

def write_stl(path,vertices,faces):
    with Path(path).open("wb") as stream:
        stream.write(b"OneFLOW constant-diameter S-bend".ljust(80,b"\0")[:80]); stream.write(struct.pack("<I",len(faces)))
        for a,b,c in faces:
            pa,pb,pc=vertices[a],vertices[b],vertices[c]; normal=_cross(_sub(pb,pa),_sub(pc,pa)); length=_norm(normal)
            if length: normal=tuple(v/length for v in normal)
            stream.write(struct.pack("<12fH",*normal,*pa,*pb,*pc,0))

def generate(output,*,units="m",**parameters):
    output=Path(output).expanduser().resolve()
    if output.suffix.lower()!=".stl": raise ValueError("Output path must use .stl.")
    if output==REPOSITORY_ROOT or REPOSITORY_ROOT in output.parents: raise ValueError("Write generated assets outside the source tree.")
    if units not in {"m","mm","cm","in"}: raise ValueError("Unsupported units.")
    parameters={**DEFAULT_PARAMETERS,**parameters}; vertices,faces,labels=build_surface(**parameters)
    metrics=inspect_surface(vertices,faces)
    if not metrics["watertight"] or metrics["signed_volume"]<=0: raise ValueError(f"STL topology/orientation failure: {metrics}")
    analytic=math.pi*parameters["radius"]**2*(parameters["inlet_length"]+parameters["outlet_length"]+
             2*parameters["centerline_radius"]*math.radians(parameters["arc_angle_degrees"]))
    metrics["analytic_volume"]=analytic; metrics["relative_volume_error"]=abs(metrics["signed_volume"]-analytic)/analytic
    if metrics["relative_volume_error"]>.03: raise ValueError(f"STL volume error exceeds 3%: {metrics}")
    output.parent.mkdir(parents=True,exist_ok=True); write_stl(output,vertices,faces)
    indices={}
    for i,label in enumerate(labels): indices.setdefault(label,[]).append(i)
    records={}
    for name in ("wall","inflow","outflow"):
        patch=output.parent/f"{output.stem}.{name}.stl"; write_stl(patch,vertices,[faces[i] for i in indices[name]])
        records[name]={"file":patch.name,"sha256":hashlib.sha256(patch.read_bytes()).hexdigest(),"triangle_count":len(indices[name])}
    closed_sha256=hashlib.sha256(output.read_bytes()).hexdigest()
    region_path=output.parent/"region_manifest.json"
    region={"schema":"oneflow.stl-surface-regions","version":1,"organization":"partitioned",
            "closed_surface_sha256":closed_sha256,"regions":records}
    region_path.write_text(json.dumps(region,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    unified_region_path=output.parent/"region_manifest_unified.json"
    unified_region={"schema":"oneflow.stl-surface-regions","version":1,"organization":"unified",
                    "closed_surface_sha256":closed_sha256,
                    "regions":{name:{"triangle_indices":indices[name]} for name in ("wall","inflow","outflow")}}
    unified_region_path.write_text(json.dumps(unified_region,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    definition={"kind":"pipe_bend_s_bend_constant_diameter","units":units,"parameters":parameters}
    manifest={"schema":"oneflow.stl-geometry-manifest","version":1,
      "asset_id":"geometry.pipe_bend.s_bend.constant_diameter","geometry":"pipe_bend_s_bend_constant_diameter",
      "units":units,"parameters":parameters,"definition":definition,
      "definition_sha256":hashlib.sha256(json.dumps(definition,sort_keys=True,separators=(",",":")).encode()).hexdigest(),
      "surface":metrics,"patch_triangle_indices":indices,"region_manifest":region_path.name,
      "region_manifest_unified":unified_region_path.name,
      "region_triangle_counts":{k:v["triangle_count"] for k,v in records.items()},
      "stl_file":output.name,"stl_sha256":hashlib.sha256(output.read_bytes()).hexdigest(),
      "intended_gmsh_physical_groups":{"surface":["wall","inflow","outflow"],"volume":["fluid_domain"]}}
    sidecar=output.with_suffix(".geometry.json")
    sidecar.write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    return {"stl":output,"manifest":sidecar,"region_manifest_path":region_path,
            "unified_region_manifest_path":unified_region_path,**manifest}

def main():
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument("--output",type=Path,required=True)
    for name in ("radius","centerline_radius","inlet_length","outlet_length","arc_angle_degrees"):
        parser.add_argument("--"+name.replace("_","-"),type=float,default=DEFAULT_PARAMETERS[name])
    for name in ("circumferential_divisions","arc_divisions","inlet_divisions","outlet_divisions"):
        parser.add_argument("--"+name.replace("_","-"),type=int,default=DEFAULT_PARAMETERS[name])
    parser.add_argument("--units",default="m"); args=parser.parse_args()
    values={k:v for k,v in vars(args).items() if k not in {"output","units"}}
    try: result=generate(args.output,units=args.units,**values)
    except (OSError,ValueError) as error: parser.exit(2,f"S-bend generation failed: {error}\n")
    print(json.dumps(result,indent=2,default=str))
if __name__=="__main__": main()
