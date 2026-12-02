#!/usr/bin/env python3
"""Run the independent configuration-driven Manual STL volume-meshing route."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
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
from rectangular_diffuser import generate_stl, load_config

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

    case_root = Path(case_directory).expanduser().resolve()
    input_dir, results_dir = case_root / "input", case_root / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    stl = input_dir / "rectangular_straight_diffuser_manual.stl"
    volume_mesh = results_dir / "rectangular_straight_diffuser.msh"
    route_report_path = results_dir / "rectangular_straight_diffuser.route-report.json"
    for stale in (
        stl, stl.with_suffix(".geometry.json"), input_dir / "region_manifest.json",
        input_dir / "surface_patch_manifest.json", volume_mesh,
        volume_mesh.with_suffix(".geo"), volume_mesh.with_suffix(".report.json"),
        route_report_path,
    ):
        stale.unlink(missing_ok=True)

    geometry_report = generate_stl(config_path, stl)
    executable = shutil.which(gmsh) or gmsh
    volume_report = generate_volume_mesh(stl, volume_mesh, executable, float(size), float(size))
    if volume_report.get("validated") is not True:
        raise RuntimeError("Manual STL volume meshing did not pass the shared mesh contract")
    summary = validate_mesh(volume_mesh)
    patch_manifest_path = input_dir / "surface_patch_manifest.json"
    patch_manifest = json.loads(patch_manifest_path.read_text(encoding="utf-8"))
    expected_patches = {
        "wall_bottom", "wall_right", "wall_top", "wall_left", "inflow", "outflow"
    }
    if set(patch_manifest.get("patches", {})) != expected_patches:
        raise RuntimeError("Manual STL did not preserve all six surface patch identities")

    report = {
        "schema": "oneflow.rectangular-straight-diffuser.route-validation",
        "version": 1,
        "route": "manual_stl",
        "geometry_source": "independent parameterized polygonal sweep; no OCC geometry",
        "configuration_file": str(config_path),
        "configuration_id": config["id"],
        "configuration_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest(),
        "surface_stl_file": str(stl),
        "geometry_manifest": str(stl.with_suffix(".geometry.json")),
        "region_manifest": str(input_dir / "region_manifest.json"),
        "surface_patch_manifest": str(patch_manifest_path),
        "geometry_metrics": geometry_report["surface"],
        "volume_mesh_report": str(volume_mesh.with_suffix(".report.json")),
        "mesh_file": str(volume_mesh),
        "mesh_summary": summary,
        "validated": True,
    }
    route_report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n",
                                 encoding="utf-8")
    print(f"PASS: rectangular straight diffuser Manual STL route validated: {volume_mesh}", flush=True)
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
        parser.exit(2, f"Manual STL rectangular diffuser failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
