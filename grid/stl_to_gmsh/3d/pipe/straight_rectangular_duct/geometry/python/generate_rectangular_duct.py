from __future__ import annotations
import argparse,hashlib,json,math,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from grid.stl_to_gmsh.swept_surface import build_swept_section_surface,inspect_swept_surface,write_binary_stl
DEFAULT={"length":4.0,"width":1.0,"height":0.8,"axial_divisions":16,"units":"m"}
def build_stations(**kw):
 p={**DEFAULT,**kw}
 for k in ("length","width","height"):
  if not math.isfinite(p[k]) or p[k]<=0:raise ValueError(f"{k} must be finite and positive")
 n=p["axial_divisions"]
 if isinstance(n,bool) or not isinstance(n,int) or n<1:raise ValueError("axial_divisions must be >= 1")
 section=((-p["width"]/2,-p["height"]/2),(p["width"]/2,-p["height"]/2),(p["width"]/2,p["height"]/2),(-p["width"]/2,p["height"]/2))
 return [((p["length"]*i/n,0.,0.),(1.,0.,0.),(0.,1.,0.),section) for i in range(n+1)]
def generate(output,**kw):
 p={**DEFAULT,**kw};out=Path(output).expanduser().resolve()
 if p["units"] not in {"m","mm","cm","in"}:raise ValueError("Unsupported units")
 if out.suffix.lower()!=".stl":raise ValueError("Output must be STL")
 if out==ROOT or ROOT in out.parents:raise ValueError("Generated assets must stay outside source tree")
 v,f,l=build_swept_section_surface(build_stations(**p));m=inspect_swept_surface(v,f)
 if not m["watertight"]:raise ValueError(f"Non-watertight shell: {m}")
 exact=p["length"]*p["width"]*p["height"]
 if abs(m["signed_volume"]-exact)>max(1e-12,exact*1e-10):raise ValueError("STL volume differs from analytic volume")
 out.parent.mkdir(parents=True,exist_ok=True);write_binary_stl(out,v,f,"OneFLOW rectangular duct")
 regions={}
 for name in ("wall","inflow","outflow"):
  faces=[face for face,label in zip(f,l) if label==name];patch=out.parent/f"{out.stem}.{name}.stl"
  write_binary_stl(patch,v,faces,name);regions[name]={"file":patch.name,"triangle_count":len(faces),"sha256":hashlib.sha256(patch.read_bytes()).hexdigest()}
 rm={"schema":"oneflow.stl-surface-regions","version":1,"closed_surface_file":out.name,"closed_surface_sha256":hashlib.sha256(out.read_bytes()).hexdigest(),"regions":regions}
 (out.parent/"region_manifest.json").write_text(json.dumps(rm,indent=2,sort_keys=True)+"\n",encoding="utf-8")
 d={"kind":"straight_rectangular_duct","units":p["units"],"parameters":p}
 source=Path(__file__).resolve()
 manifest={"schema":"oneflow.stl-geometry-manifest","version":1,"asset_id":"geometry.pipe.straight_rectangular_duct","geometry":"straight_rectangular_duct","units":p["units"],"parameters":p,"definition":d,"definition_sha256":hashlib.sha256(json.dumps(d,sort_keys=True,separators=(",",":")).encode()).hexdigest(),"generator":{"source":source.relative_to(ROOT).as_posix(),"source_sha256":hashlib.sha256(source.read_bytes()).hexdigest()},"surface":m,"region_manifest":"region_manifest.json","region_triangle_counts":{k:v["triangle_count"] for k,v in regions.items()},"stl_file":out.name,"stl_sha256":hashlib.sha256(out.read_bytes()).hexdigest(),"intended_gmsh_physical_groups":{"surface":["wall","inflow","outflow"],"volume":["fluid_domain"]},"notes":"A constant rectangular polygon swept along a straight X-axis path; inlet/outlet caps are not wall regions."}
 side=out.with_suffix(".geometry.json");side.write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n",encoding="utf-8")
 return {"stl":out,"surface":m,"manifest":side}
def main():
 a=argparse.ArgumentParser();a.add_argument("--output",type=Path,required=True)
 for k in ("length","width","height"):a.add_argument("--"+k,type=float,default=DEFAULT[k])
 a.add_argument("--axial-divisions",type=int,default=16);a.add_argument("--units",default="m");x=a.parse_args()
 try:r=generate(x.output,length=x.length,width=x.width,height=x.height,axial_divisions=x.axial_divisions,units=x.units)
 except (ValueError,OSError) as e:a.exit(2,str(e)+"\n")
 print(json.dumps({k:str(v) if isinstance(v,Path) else v for k,v in r.items()},indent=2))
if __name__=="__main__":main()
