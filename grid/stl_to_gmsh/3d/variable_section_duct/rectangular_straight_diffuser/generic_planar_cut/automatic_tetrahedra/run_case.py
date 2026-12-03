#!/usr/bin/env python3
"""Run the blind-input Generic Planar Cut rectangular diffuser route."""
from __future__ import annotations

import argparse
import hashlib
import contextlib
import io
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

from grid.stl_import.cut_surface_cli import main as cut_surface_main
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from cut_planes import build_cut_planes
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


def cut_independent_source(source_stl: Path, cut_directory: Path, planes: dict) -> dict:
    arguments = [
        "--input", str(source_stl),
        "--output-directory", str(cut_directory),
        "--inlet-point", *(str(value) for value in planes["inlet"]["point"]),
        "--inlet-normal", *(str(value) for value in planes["inlet"]["normal"]),
        "--outlet-point", *(str(value) for value in planes["outlet"]["point"]),
        "--outlet-normal", *(str(value) for value in planes["outlet"]["normal"]),
        "--inlet-keep", "positive" if planes["inlet"]["keep_positive"] else "negative",
        "--outlet-keep", "positive" if planes["outlet"]["keep_positive"] else "negative",
    ]
    with contextlib.redirect_stdout(io.StringIO()):
        result = cut_surface_main(arguments)
    if result != 0:
        raise RuntimeError(f"Generic Planar Cut returned {result}")
    report_path = cut_directory / "cut_report.json"
    manifest_path = cut_directory / "region_manifest.json"
    report = json.loads(report_path.read_text(encoding="utf-8"))
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if report.get("analytic_geometry_metadata_read") is not False:
        raise RuntimeError("Generic cutter must not consume analytic geometry metadata")
    if set(manifest.get("regions", {})) != {"wall", "inflow", "outflow"}:
        raise RuntimeError("Generic Planar Cut did not create wall/inflow/outflow regions")
    return {"report": report, "region_manifest": manifest}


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
    input_dir, results_dir = case_root / "input", case_root / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    source_dir = input_dir / "generic_planar_cut_source"
    cut_dir = input_dir / "generic_planar_cut"
    source_stl = source_dir / "rectangular_straight_diffuser_untrimmed_source.stl"
    volume_mesh = results_dir / "rectangular_straight_diffuser.msh"
    route_report_path = results_dir / "rectangular_straight_diffuser.route-report.json"

    for directory in (source_dir, cut_dir):
        if directory.exists():
            shutil.rmtree(directory)
        directory.mkdir(parents=True, exist_ok=True)
    volume_mesh.unlink(missing_ok=True)
    volume_mesh.with_suffix(".geo").unlink(missing_ok=True)
    volume_mesh.with_suffix(".report.json").unlink(missing_ok=True)
    route_report_path.unlink(missing_ok=True)

    # Generate a fresh closed source in this route's own directory. Never read the Manual STL route or its region manifests.
    source_geometry = generate_stl(config_path, source_stl)
    planes = build_cut_planes(config)
    cut = cut_independent_source(source_stl, cut_dir, planes)
    cut_stl = cut_dir / "closed_surface.stl"
    if not cut_stl.is_file() or cut_stl.stat().st_size == 0:
        raise RuntimeError("Generic Planar Cut did not produce a closed surface STL")

    volume_report = generate_volume_mesh(
        cut_stl, volume_mesh, executable, float(size), float(size),
        gmsh_num_threads=1,
        gmsh_algorithm_3d=4,
        gmsh_random_factor_3d=0.0,
        gmsh_random_seed=1,
        # The cut shell is already a validated discrete boundary. Preserve its
        # topology instead of reparameterizing the planar wall patches.
        region_surface_topology="preserve",
    )
    if volume_report.get("validated") is not True:
        raise RuntimeError("Generic Planar Cut volume mesh did not pass the shared mesh contract")
    summary = validate_mesh(volume_mesh)
    report = {
        "schema": "oneflow.rectangular-straight-diffuser.route-validation",
        "version": 1,
        "route": "generic_planar_cut",
        "geometry_source": "independently generated untrimmed source STL, blind-input two-plane cut",
        "configuration_file": str(config_path),
        "configuration_id": config["id"],
        "configuration_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest(),
        "source_stl": str(source_stl),
        "source_geometry_metrics": source_geometry["surface"],
        "cut_surface_stl": str(cut_stl),
        "cut_report": str(cut_dir / "cut_report.json"),
        "region_manifest": str(cut_dir / "region_manifest.json"),
        "cutting_planes": planes,
        "cut_counts": cut["report"]["counts"],
        "volume_mesh_report": str(volume_mesh.with_suffix(".report.json")),
        "mesh_file": str(volume_mesh),
        "mesh_summary": summary,
        "validated": True,
    }
    route_report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n",
                                 encoding="utf-8")
    print(f"PASS: rectangular straight diffuser Generic Planar Cut route validated: {volume_mesh}",
          flush=True)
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
        parser.exit(2, f"Generic Planar Cut rectangular diffuser failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
