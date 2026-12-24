#!/usr/bin/env python3
"""Run the independent OCC → named-region STL → volume-mesh route."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
GEOMETRY = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/python"
if str(GEOMETRY) not in sys.path:
    sys.path.insert(0, str(GEOMETRY))

from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from occ_surface_export import export_msh2_surface
from rectangular_diffuser import build_occ_geo, load_config

EXPECTED_GROUPS = {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")}
DEFAULT_CONFIG = GEOMETRY.parent / "configs" / "generic.json"


def validate_mesh(path: Path) -> dict:
    summary = inspect_msh4(path)
    groups = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
    if groups != EXPECTED_GROUPS:
        raise RuntimeError(f"Physical Groups {sorted(groups)} != {sorted(EXPECTED_GROUPS)}")
    counts = {
        (item["dimension"], item["name"]): item.get("element_count", 0)
        for item in summary["physical_groups"]
    }
    empty = sorted(
        f"{dimension}:{name}" for dimension, name in EXPECTED_GROUPS
        if counts.get((dimension, name), 0) <= 0
    )
    if empty:
        raise RuntimeError(f"Empty Physical Groups: {empty}")
    if summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
        raise RuntimeError("Volume mesh must contain tetrahedra and boundary triangles")
    return summary


def run_case(
    case_directory: Path,
    gmsh: str,
    config_path: Path = DEFAULT_CONFIG,
    mesh_size: float | None = None,
) -> Path:
    config_path = Path(config_path).expanduser().resolve()
    config = load_config(config_path)
    configured_size = config.get("discretization", {}).get("mesh_size", 0.15)
    size = configured_size if mesh_size is None else mesh_size
    if isinstance(size, bool) or not isinstance(size, (int, float)) or not math.isfinite(size) or size <= 0:
        raise ValueError("mesh_size must be finite and positive")

    executable = shutil.which(gmsh) or gmsh
    case_root = Path(case_directory).expanduser().resolve()
    events_directory = case_root / "events"
    events_directory.mkdir(parents=True, exist_ok=True)
    input_dir, results_dir = case_root / "input", case_root / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    geo = input_dir / "rectangular_straight_diffuser_occ_to_stl.geo"
    surface_mesh = input_dir / "rectangular_straight_diffuser_occ_surface.msh"
    stl = input_dir / "rectangular_straight_diffuser_occ.stl"
    volume_mesh = results_dir / "rectangular_straight_diffuser.msh"
    route_report_path = results_dir / "rectangular_straight_diffuser.route-report.json"

    geo.write_text(build_occ_geo(config, float(size), msh_version=2.2), encoding="utf-8")
    for stale in (
        surface_mesh, stl, stl.with_suffix(".geometry.json"),
        input_dir / "region_manifest.json", volume_mesh,
        volume_mesh.with_suffix(".geo"), volume_mesh.with_suffix(".report.json"),
        route_report_path,
    ):
        stale.unlink(missing_ok=True)
    command = [executable, str(geo), "-2", "-format", "msh2", "-o", str(surface_mesh)]
    try:
        surface_result = subprocess.run(command, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as error:
        detail = error.stderr or error.stdout or str(error)
        raise RuntimeError(f"OCC surface meshing failed: {detail[-5000:]}") from error
    if not surface_mesh.is_file() or surface_mesh.stat().st_size == 0:
        raise RuntimeError("Gmsh did not create a non-empty OCC surface MSH2 file")

    export_report = export_msh2_surface(
        surface_mesh,
        stl,
        asset_id=f"geometry.variable_section_duct.{config['id']}",
        geometry_name="rectangular_straight_diffuser",
        configuration_sha256=hashlib.sha256(config_path.read_bytes()).hexdigest(),
    )
    volume_report = generate_volume_mesh(stl, volume_mesh, executable, float(size), float(size))
    if volume_report.get("validated") is not True:
        raise RuntimeError("OCC-to-STL volume meshing did not pass the shared mesh contract")
    summary = validate_mesh(volume_mesh)
    report = {
        "schema": "oneflow.rectangular-straight-diffuser.route-validation",
        "version": 1,
        "route": "occ_to_stl",
        "geometry_source": "configuration-driven OpenCASCADE solid exported as named-region STL",
        "configuration_file": str(config_path),
        "configuration_id": config["id"],
        "configuration_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest(),
        "geometry_file": str(geo),
        "surface_mesh_file": str(surface_mesh),
        "surface_stl_file": str(stl),
        "surface_export": export_report,
        "surface_gmsh_stdout_tail": surface_result.stdout[-4000:],
        "surface_gmsh_stderr_tail": surface_result.stderr[-4000:],
        "volume_mesh_report": str(volume_mesh.with_suffix(".report.json")),
        "mesh_file": str(volume_mesh),
        "mesh_summary": summary,
        "validated": True,
    }
    route_report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n",
                                 encoding="utf-8")
    print(f"PASS: straight rectangular diffuser OCC-to-STL route validated: {volume_mesh}", flush=True)
    return volume_mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--mesh-size", type=float)
    args = parser.parse_args()
    try:
        run_case(args.case_directory, args.gmsh, args.config, args.mesh_size)
    except (OSError, ValueError, RuntimeError, KeyError, TypeError) as error:
        parser.exit(2, f"OCC-to-STL rectangular diffuser failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
