#!/usr/bin/env python3
"""Shared native C++ route adapter for the rectangular C-bend diffuser."""
from __future__ import annotations
import argparse
from pathlib import Path
from tools.oneflow_gui.executable_discovery import discover_geometry_executable
from run_routes import run_route

def main(
    route: str,
    discover_executable=discover_geometry_executable,
    *,
    native_cpp_volume_mesh: bool = False,
) -> int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory",type=Path,required=True)
    parser.add_argument("--gmsh",required=True)
    parser.add_argument("--mesh-size",type=float,default=0.02)
    parser.add_argument("--geometry-executable",type=Path)
    parser.add_argument(
        "--native-cpp-volume-mesh", action="store_true",
        default=native_cpp_volume_mesh,
    )
    args=parser.parse_args()
    try:
        executable=args.geometry_executable or discover_executable(ROOT)
        run_route(
            route,args.case_directory,args.gmsh,args.mesh_size,
            geometry_executable=executable,
            native_cpp_volume_mesh=args.native_cpp_volume_mesh,
        )
    except (OSError,ValueError,RuntimeError) as error:
        parser.exit(2,f"native C++ rectangular C-bend {route} route failed: {error}\\n")
    return 0

ROOT=Path(__file__).resolve().parents[7]
