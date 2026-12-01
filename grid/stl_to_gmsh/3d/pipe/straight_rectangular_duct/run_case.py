from __future__ import annotations
import argparse,contextlib,hashlib,io,json,math,shutil,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[5]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
GEO=ROOT/"grid/stl_to_gmsh/3d/pipe/straight_rectangular_duct/geometry/python"
if str(GEO) not in sys.path:sys.path.insert(0,str(GEO))
from generate_rectangular_duct import generate
from grid.stl_import.cut_surface_cli import main as cut_main
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as mesh_stl
from grid.stl_to_gmsh.swept_surface import write_binary_stl
GROUPS={(2,"wall"),(2,"inflow"),(2,"outflow"),(3,"fluid_domain")}
def geo_text(h):
 L,W,H=4.,1.,.8;e=1e-4
 return "\n".join(['SetFactory("OpenCASCADE");',f"Mesh.MeshSizeMin={h};",f"Mesh.MeshSizeMax={h};","Mesh.MshFileVersion=4.1;",f"Box(1)={{0,{-W/2},{-H/2},{L},{W},{H}}};","fluid[]={1};","boundary[]=Abs(Boundary{Volume{fluid[]};});",f"inlet[]=Surface In BoundingBox{{{-e},{-W},{-H},{e},{W},{H}}};",f"outlet[]=Surface In BoundingBox{{{L-e},{-W},{-H},{L+e},{W},{H}}};","wall[]=boundary[]; wall[]-=inlet[]; wall[]-=outlet[];",'Physical Surface("wall",1)={wall[]};','Physical Surface("inflow",2)={inlet[]};','Physical Surface("outflow",3)={outlet[]};','Physical Volume("fluid_domain",1)={fluid[]};',""])
def export_msh2(src,stl):
 lines=src.read_text(encoding="utf-8").splitlines();names={};nodes={};groups={"wall":[],"inflow":[],"outflow":[]};i=0
 while i<len(lines):
  tag=lines[i].strip()
  if tag=="$PhysicalNames":
   n=int(lines[i+1])
   for x in lines[i+2:i+2+n]:
    d,t,name=x.split(maxsplit=2);names[(int(d),int(t))]=name.strip().strip('"')
   i+=n+3
  elif tag=="$Nodes":
   n=int(lines[i+1])
   for x in lines[i+2:i+2+n]:
    f=x.split();nodes[int(f[0])]=tuple(map(float,f[1:4]))
   i+=n+3
  elif tag=="$Elements":
   n=int(lines[i+1])
   for x in lines[i+2:i+2+n]:
    f=list(map(int,x.split()))
    if f[1]!=2:continue
    nt=f[2];name=names.get((2,f[3]))
    if name not in groups:raise RuntimeError(f"Unexpected OCC group {name}")
    tri=tuple(f[3+nt:])
    if len(tri)!=3:raise RuntimeError("Only TRI_3 export supported")
    groups[name].append(tri)
   i+=n+3
  else:i+=1
 if not nodes or any(not groups[k] for k in groups):raise RuntimeError("OCC surface mesh is missing named patches")
 used=sorted({v for fs in groups.values() for f in fs for v in f});idx={v:j for j,v in enumerate(used)};verts=[nodes[v] for v in used]
 allf=[f for k in ("wall","inflow","outflow") for f in groups[k]];write_binary_stl(stl,verts,allf,"OCC rectangular duct")
 rec={}
 for k,fs in groups.items():
  p=stl.parent/f"{stl.stem}.{k}.stl";write_binary_stl(p,verts,[tuple(idx[v] for v in f) for f in fs],k)
  rec[k]={"file":p.name,"triangle_count":len(fs),"sha256":hashlib.sha256(p.read_bytes()).hexdigest()}
 m={"schema":"oneflow.stl-surface-regions","version":1,"closed_surface_file":stl.name,"closed_surface_sha256":hashlib.sha256(stl.read_bytes()).hexdigest(),"regions":rec}
 (stl.parent/"region_manifest.json").write_text(json.dumps(m,indent=2,sort_keys=True)+"\n",encoding="utf-8")
def run_case(case_dir,gmsh,mesh_size=.25,route="manual_stl"):
 if not math.isfinite(mesh_size) or mesh_size<=0:raise ValueError("mesh_size must be positive")
 if route not in {"occ_native","occ_to_stl","manual_stl","generic_circular_cut"}:raise ValueError(route)
 case=Path(case_dir).expanduser().resolve();inp=case/"input";out=case/"results";inp.mkdir(parents=True,exist_ok=True);out.mkdir(parents=True,exist_ok=True)
 msh=out/"rectangular_duct.msh";geo=inp/"rectangular_duct.geo";stl=inp/"rectangular_duct.stl";exe=shutil.which(gmsh) or gmsh
 msh.unlink(missing_ok=True);msh.with_suffix(".report.json").unlink(missing_ok=True)
 if route=="occ_native":
  geo.write_text(geo_text(mesh_size),encoding="utf-8");subprocess.run([exe,str(geo),"-3","-format","msh4","-o",str(msh)],cwd=ROOT,check=True,capture_output=True,text=True)
 else:
  if route=="occ_to_stl":
   geo.write_text(geo_text(mesh_size),encoding="utf-8");surf=inp/"occ_surface.msh"
   subprocess.run([exe,str(geo),"-2","-format","msh2","-o",str(surf)],cwd=ROOT,check=True,capture_output=True,text=True);export_msh2(surf,stl)
  else:generate(stl)
  if route=="generic_circular_cut":
   cut=inp/"generic_circular_cut";shutil.rmtree(cut,ignore_errors=True);args=["--input",str(stl),"--output-directory",str(cut),"--inlet-point","0.05","0","0","--inlet-normal","1","0","0","--outlet-point","3.95","0","0","--outlet-normal","1","0","0","--inlet-keep","positive","--outlet-keep","negative"]
   with contextlib.redirect_stdout(io.StringIO()):code=cut_main(args)
   if code:raise RuntimeError(f"Generic Circular Cut failed: {code}")
   stl=cut/"closed_surface.stl"
  report=mesh_stl(stl,msh,exe,mesh_size,mesh_size,gmsh_num_threads=1,gmsh_algorithm_3d=4,gmsh_random_factor_3d=0.,gmsh_random_seed=1)
  if report.get("validated") is not True:raise RuntimeError("Region-aware STL mesher did not validate")
 summary=inspect_msh4(msh);groups={(x["dimension"],x["name"]) for x in summary["physical_groups"]}
 if groups!=GROUPS:raise RuntimeError(f"Physical Groups mismatch: {groups}")
 counts={(x["dimension"],x["name"]):x.get("element_count",0) for x in summary["physical_groups"]}
 if any(counts.get(k,0)<=0 for k in GROUPS) or not summary["tetrahedron_elements"]:raise RuntimeError("Missing boundary/volume elements")
 result={"schema":"oneflow.straight-rectangular-duct.route-validation","version":1,"route":route,"geometry_source":"occ" if route in {"occ_native","occ_to_stl"} else "manual_stl","surface_operation":"generic_circular_cut" if route=="generic_circular_cut" else None,"mesh_file":str(msh),"mesh_summary":summary,"validated":True}
 (out/"rectangular_duct.route-report.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n",encoding="utf-8")
 print(f"PASS: {route} rectangular duct mesh: {msh}",flush=True);return msh
def main():
 p=argparse.ArgumentParser();p.add_argument("--case-directory",type=Path,required=True);p.add_argument("--gmsh",required=True);p.add_argument("--mesh-size",type=float,default=.25);p.add_argument("--route",required=True);a=p.parse_args()
 try:run_case(a.case_directory,a.gmsh,a.mesh_size,a.route)
 except (ValueError,OSError,RuntimeError,subprocess.CalledProcessError) as e:p.exit(2,f"Rectangular duct route failed: {e}\n")
if __name__=="__main__":main()
