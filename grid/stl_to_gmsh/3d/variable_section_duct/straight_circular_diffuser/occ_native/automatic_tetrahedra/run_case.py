#!/usr/bin/env python3
"""Generate and validate the independent OCC Native diffuser volume mesh."""
from __future__ import annotations

import argparse
import json
import math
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
from occ_native import write_occ_geo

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


def run_case(case_directory: Path, gmsh: str, mesh_size: float = 0.15, **parameters) -> Path:
    if not math.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("mesh_size must be finite and positive")
    executable = shutil.which(gmsh) or gmsh
    case_root = Path(case_directory).expanduser().resolve()
    input_dir, results_dir = case_root / "input", case_root / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    geo = write_occ_geo(input_dir / "diffuser_occ_native.geo", mesh_size, **parameters)
    mesh = results_dir / "diffuser.msh"
    report_path = results_dir / "diffuser.report.json"
    mesh.unlink(missing_ok=True)
    report_path.unlink(missing_ok=True)
    command = [executable, str(geo), "-3", "-format", "msh4", "-o", str(mesh)]
    try:
        completed = subprocess.run(command, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as error:
        detail = error.stderr or error.stdout or str(error)
        raise RuntimeError(f"Gmsh OCC Native meshing failed: {detail[-5000:]}") from error
    if not mesh.is_file() or mesh.stat().st_size == 0:
        raise RuntimeError("Gmsh returned success but did not create a non-empty MSH file")
    summary = _validate_mesh(mesh)
    report = {
        "schema": "oneflow.straight-circular-diffuser.route-validation",
        "version": 1,
        "route": "occ_native",
        "geometry_source": "OpenCASCADE ThruSections; no STL intermediary",
        "geometry_file": str(geo),
        "mesh_file": str(mesh),
        "gmsh_command": command,
        "gmsh_stdout_tail": completed.stdout[-4000:],
        "gmsh_stderr_tail": completed.stderr[-4000:],
        "mesh_summary": summary,
        "validated": True,
    }
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"PASS: diffuser OCC Native volume mesh validated: {mesh}", flush=True)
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
        parser.exit(2, f"OCC Native diffuser failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
