#!/usr/bin/env python3
"""Generate and validate the rectangular C-bend generic_planar_cut route."""
from __future__ import annotations
import argparse, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path: sys.path.insert(0,str(ROOT))
GEOMETRY=ROOT/"grid/stl_to_gmsh/3d/variable_section_duct/rectangular_c_bend_diffuser/geometry/python"
if str(GEOMETRY) not in sys.path: sys.path.insert(0,str(GEOMETRY))
from run_routes import run_route

def run_case(case_directory: Path, gmsh: str, mesh_size: float=0.02):
    return run_route("generic_planar_cut",case_directory,gmsh,mesh_size)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory",type=Path,required=True)
    parser.add_argument("--gmsh",required=True)
    parser.add_argument("--mesh-size",type=float,default=0.02)
    args=parser.parse_args()
    try: run_case(args.case_directory,args.gmsh,args.mesh_size)
    except (OSError,ValueError,RuntimeError) as error: parser.exit(2,f"generic_planar_cut failed: {error}\n")
    return 0
if __name__=="__main__": raise SystemExit(main())
