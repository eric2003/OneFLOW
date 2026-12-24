#!/usr/bin/env python3
"""Run the independent OCC → STL → generic STL volume-meshing route."""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
GEOMETRY = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/straight_circular_diffuser/geometry/python"
if str(GEOMETRY) not in sys.path:
    sys.path.insert(0, str(GEOMETRY))

from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from occ_native import write_occ_geo
from occ_to_stl import export_msh4_surface

EXPECTED_GROUPS = {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")}


def _validate_mesh(path: Path) -> dict:
    summary = inspect_msh4(path)
    groups = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
    if groups != EXPECTED_GROUPS:
        raise RuntimeError(f"Physical Groups {sorted(groups)} != {sorted(EXPECTED_GROUPS)}")
    counts = {
        (item["dimension"], item["name"]): item.get("element_count", 0)
        for item in summary["physical_groups"]
    }
    empty = sorted(f"{dimension}:{name}" for dimension, name in EXPECTED_GROUPS
                   if counts.get((dimension, name), 0) <= 0)
    if empty:
        raise RuntimeError(f"Empty Physical Groups: {empty}")
    if summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
        raise RuntimeError("Volume mesh must contain tetrahedra and boundary triangles")
    return summary


def run_case(case_directory: Path, gmsh: str, mesh_size: float = 0.15) -> Path:
    executable = shutil.which(gmsh) or gmsh
    case_root = Path(case_directory).expanduser().resolve()
    events_directory = case_root / "events"
    events_directory.mkdir(parents=True, exist_ok=True)
    input_dir, results_dir = case_root / "input", case_root / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    geo = write_occ_geo(input_dir / "diffuser_occ_to_stl.geo", mesh_size, msh_version=4.1)
    surface_msh = input_dir / "diffuser_occ_surface.msh"
    stl = input_dir / "diffuser_occ.stl"
    mesh = results_dir / "diffuser.msh"
    route_report_path = results_dir / "diffuser.route-report.json"
    for stale in (surface_msh, stl, stl.with_suffix(".geometry.json"),
                  input_dir / "region_manifest.json", mesh, mesh.with_suffix(".geo"),
                  mesh.with_suffix(".report.json"), route_report_path):
        stale.unlink(missing_ok=True)

    command = [executable, str(geo), "-2", "-format", "msh4", "-o", str(surface_msh)]
    try:
        surface_result = subprocess.run(command, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as error:
        detail = error.stderr or error.stdout or str(error)
        raise RuntimeError(f"OCC surface meshing failed: {detail[-5000:]}") from error
    if not surface_msh.is_file() or surface_msh.stat().st_size == 0:
        raise RuntimeError("Gmsh returned success but did not create an OCC surface MSH4.1 file")
    export_report = export_msh4_surface(surface_msh, stl)
    volume_report = generate_volume_mesh(stl, mesh, executable, mesh_size, mesh_size)
    if volume_report.get("validated") is not True:
        raise RuntimeError("OCC-to-STL generic volume meshing did not pass the shared mesh contract")
    summary = _validate_mesh(mesh)
    report = {
        "schema": "oneflow.straight-circular-diffuser.route-validation",
        "version": 1,
        "route": "occ_to_stl",
        "geometry_source": "OpenCASCADE ThruSections exported to named-region STL",
        "geometry_file": str(geo),
        "surface_mesh_file": str(surface_msh),
        "surface_stl_file": str(stl),
        "surface_export": export_report,
        "surface_gmsh_stdout_tail": surface_result.stdout[-4000:],
        "surface_gmsh_stderr_tail": surface_result.stderr[-4000:],
        "volume_mesh_report": str(mesh.with_suffix(".report.json")),
        "mesh_file": str(mesh),
        "mesh_summary": summary,
        "validated": True,
    }
    route_report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"PASS: diffuser OCC-to-STL route validated: {mesh}", flush=True)
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.15)
    args = parser.parse_args()
    try:
        run_case(args.case_directory, args.gmsh, args.mesh_size)
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"OCC-to-STL diffuser failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
