#!/usr/bin/env python3
"""Native C++ implementation of the rectangular C-bend manual_stl route."""
from pathlib import Path
import sys
sys.dont_write_bytecode = True
ROOT=Path(__file__).resolve().parents[8]
GEOMETRY=ROOT/"grid/stl_to_gmsh/3d/variable_section_duct/rectangular_c_bend_diffuser/geometry/python"
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
if str(GEOMETRY) not in sys.path:sys.path.insert(0,str(GEOMETRY))
from tools.oneflow_gui.executable_discovery import discover_geometry_executable
from run_cpp_route import main
if __name__=="__main__":raise SystemExit(main("manual_stl",discover_geometry_executable,native_cpp_volume_mesh=True))
