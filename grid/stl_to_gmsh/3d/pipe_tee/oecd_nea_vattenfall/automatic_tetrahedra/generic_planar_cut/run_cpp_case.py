#!/usr/bin/env python3
"""Native C++ source generation plus the shared three-port generic cutter."""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[7]
PARENT = Path(__file__).resolve().parents[1]
ROUTE_DIR = Path(__file__).resolve().parent
for item in (ROOT, PARENT, ROUTE_DIR):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

from run_pipe_tee_cpp_case import SOURCE, EXTRACTOR, build
from run_case import (
    DEFAULT_MESH_SIZE, DEFAULT_SOURCE_MESH_SIZE, run_case as run_generic_planar_cut,
)

def run_case(
    case_directory: Path,
    *,
    gmsh: str,
    mesh_size: float = DEFAULT_MESH_SIZE,
    source_mesh_size: float = DEFAULT_SOURCE_MESH_SIZE,
    compiler: str | None = None,
    operating_mode: str = "main_left_branch_inlets",
) -> Path:
    case_root = Path(case_directory).expanduser().resolve()
    if case_root == ROOT or ROOT in case_root.parents:
        raise ValueError("Generated T-junction assets must stay outside the OneFLOW source tree.")
    if operating_mode not in {"main_left_branch_inlets", "main_inlets", "branch_inlet"}:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    gmsh_executable = shutil.which(gmsh) or (
        str(Path(gmsh).expanduser().resolve())
        if Path(gmsh).expanduser().is_file() else None
    )
    if not gmsh_executable:
        raise FileNotFoundError(f"Gmsh executable was not found: {gmsh}")

    input_dir = case_root / "input"
    input_dir.mkdir(parents=True, exist_ok=True)
    source_stl = input_dir / "oecd_nea_vattenfall_generic_source.stl"
    build_dir = case_root / ".build"
    executable = build(build_dir, compiler)
    benchmark_path = SOURCE.parents[2] / "automatic_tetrahedra" / "benchmark.json"
    geometry = json.loads(benchmark_path.read_text(encoding="utf-8"))["geometry"]

    command = [
        str(executable),
        "--output", str(source_stl),
        "--gmsh", gmsh_executable,
        "--python", sys.executable,
        "--extractor", str(EXTRACTOR),
        "--mesh-size", str(source_mesh_size),
        "--main-diameter", str(geometry["main_pipe"]["inner_diameter"]),
        "--branch-diameter", str(geometry["branch_pipe"]["inner_diameter"]),
        "--main-inlet-length", str(geometry["main_pipe"]["inlet_length"]),
        "--main-outlet-length", str(geometry["main_pipe"]["outlet_length"]),
        "--branch-inlet-length", str(geometry["branch_pipe"]["inlet_length"]),
        "--operating-mode", operating_mode,
    ]
    subprocess.run(command, cwd=ROOT, check=True)

    return run_generic_planar_cut(
        case_root,
        gmsh=gmsh_executable,
        mesh_size=mesh_size,
        operating_mode=operating_mode,
        source_mesh_size=source_mesh_size,
        source_stl_generated=True,
    )

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=DEFAULT_MESH_SIZE)
    parser.add_argument("--source-mesh-size", type=float, default=DEFAULT_SOURCE_MESH_SIZE)
    parser.add_argument("--compiler")
    parser.add_argument(
        "--operating-mode",
        choices=("main_left_branch_inlets", "main_inlets", "branch_inlet"),
        default="main_left_branch_inlets",
    )
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory,
            gmsh=args.gmsh,
            mesh_size=args.mesh_size,
            source_mesh_size=args.source_mesh_size,
            compiler=args.compiler,
            operating_mode=args.operating_mode,
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"Native C++ Generic Planar Cut failed: {error}\n")
    print(f"PASS: native C++ source + shared three-plane cut generated {mesh}")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
