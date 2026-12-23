#!/usr/bin/env python3
"""Generate a square T-junction STL and automatic TETRA_4 volume mesh."""
from __future__ import annotations
import argparse, subprocess, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path: sys.path.insert(0,str(ROOT))
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from grid.stl_to_gmsh.pipe_tee_square_occ import (
 OPERATING_MODES, expected_physical_groups, validate_square_tee_msh_geometry,
)
from grid.stl_to_gmsh.converter import inspect_msh4
GENERATOR=ROOT/"grid/stl_to_gmsh/3d/pipe_tee/square_duct/geometry/python/generate_square_tee.py"
def run_case(case_directory:Path,gmsh:str,mesh_size:float=0.75,operating_mode:str="main_left_branch_inlets")->Path:
 case_directory=case_directory.expanduser().resolve(); events=case_directory/"events"; events.mkdir(parents=True,exist_ok=True); inp=case_directory/"input"; out=case_directory/"results"
 inp.mkdir(parents=True,exist_ok=True); out.mkdir(parents=True,exist_ok=True)
 stl=inp/"square_tee.stl"; mesh=out/"square_tee.msh"
 subprocess.run([sys.executable,str(GENERATOR),"--output",str(stl),"--operating-mode",operating_mode],check=True,cwd=ROOT)
 report=generate_volume_mesh(
  stl,mesh,gmsh,mesh_size,mesh_size,
  physical_subregions=[name for _region,name in OPERATING_MODES[operating_mode].values()],
 )
 if report.get("validated") is not True: raise RuntimeError("Square T-junction STL-derived volume meshing failed.")
 summary=inspect_msh4(mesh)
 groups={(item["dimension"],item["name"]) for item in summary["physical_groups"]}
 expected=expected_physical_groups(operating_mode)
 if groups != expected: raise RuntimeError(f"Manual STL Physical Groups {sorted(groups)} do not match {sorted(expected)}")
 boundary_geometry=validate_square_tee_msh_geometry(mesh)
 validation={"schema":"oneflow.square-pipe-tee-boundary-validation","version":1,
             "geometry_source":"manual_stl","geometry_variant":"square_duct",
             "operating_mode":operating_mode,"mesh":str(mesh),
             "mesh_summary":summary,"boundary_geometry":boundary_geometry}
 mesh.with_suffix(".geometry-validation.json").write_text(
     __import__("json").dumps(validation,indent=2,sort_keys=True)+"\n",encoding="utf-8")
 return mesh
def main():
 parser=argparse.ArgumentParser(description=__doc__); parser.add_argument("--case-directory",type=Path,required=True)
 parser.add_argument("--gmsh",required=True); parser.add_argument("--mesh-size",type=float,default=0.75)
 parser.add_argument("--operating-mode",choices=("main_left_branch_inlets","main_inlets","branch_inlet"),default="main_left_branch_inlets")
 args=parser.parse_args()
 try: mesh=run_case(args.case_directory,args.gmsh,args.mesh_size,args.operating_mode)
 except (OSError,ValueError,RuntimeError,subprocess.CalledProcessError) as error: parser.exit(2,f"Square T-junction Case failed: {error}\n")
 print(f"PASS: generated {mesh}"); return 0
if __name__=="__main__": raise SystemExit(main())
