from __future__ import annotations
import argparse,importlib.util,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[7]
spec=importlib.util.spec_from_file_location("rectangular_duct_shared",ROOT/"grid/stl_to_gmsh/3d/straight_duct/rectangular_duct/run_case.py")
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
def main():
 p=argparse.ArgumentParser();p.add_argument("--case-directory",type=Path,required=True);p.add_argument("--gmsh",required=True);p.add_argument("--mesh-size",type=float,default=.25);a=p.parse_args()
 module.run_case(a.case_directory,a.gmsh,a.mesh_size,"generic_planar_cut")
if __name__=="__main__":main()
