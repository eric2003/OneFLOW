#!/usr/bin/env python3
"""Run the independent parametric Manual STL diffuser volume-meshing route."""
from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
GEOMETRY = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/straight_circular_diffuser/geometry/python"
if str(GEOMETRY) not in sys.path:
    sys.path.insert(0, str(GEOMETRY))

from generate_diffuser import generate as generate_manual_surface
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh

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
    case_root = Path(case_directory).expanduser().resolve()
    events_directory = case_root / "events"
    events_directory.mkdir(parents=True, exist_ok=True)
    input_dir, results_dir = case_root / "input", case_root / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    stl = input_dir / "diffuser_manual.stl"
    mesh = results_dir / "diffuser.msh"
    route_report_path = results_dir / "diffuser.route-report.json"
    for stale in (
        stl, stl.with_suffix(".geometry.json"), input_dir / "region_manifest.json",
        mesh, mesh.with_suffix(".geo"), mesh.with_suffix(".report.json"), route_report_path,
    ):
        stale.unlink(missing_ok=True)

    geometry_report = generate_manual_surface(stl)
    volume_report = generate_volume_mesh(stl, mesh, shutil.which(gmsh) or gmsh, mesh_size, mesh_size)
    if volume_report.get("validated") is not True:
        raise RuntimeError("Manual STL generic volume meshing did not pass the shared mesh contract")
    summary = _validate_mesh(mesh)
    report = {
        "schema": "oneflow.straight-circular-diffuser.route-validation",
        "version": 1,
        "route": "manual_stl",
        "geometry_source": "independent parametric triangulated shell; no OCC geometry",
        "surface_stl_file": str(stl),
        "geometry_manifest": str(stl.with_suffix(".geometry.json")),
        "region_manifest": str(input_dir / "region_manifest.json"),
        "geometry_metrics": geometry_report["surface"],
        "volume_mesh_report": str(mesh.with_suffix(".report.json")),
        "mesh_file": str(mesh),
        "mesh_summary": summary,
        "validated": True,
    }
    route_report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"PASS: diffuser Manual STL route validated: {mesh}", flush=True)
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.15)
    args = parser.parse_args()
    try:
        run_case(args.case_directory, args.gmsh, args.mesh_size)
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(2, f"Manual STL diffuser failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
