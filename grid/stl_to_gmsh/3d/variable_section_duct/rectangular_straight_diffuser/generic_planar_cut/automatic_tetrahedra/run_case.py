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
from grid.stl_import.reader import read_stl
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from tools.verification.implementation_events import (
    ImplementationStageEvent,
    refresh_implementation_event_directory,
)
from cut_planes import build_cut_planes
from rectangular_diffuser import generate_stl, load_config, sample_stations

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


def validate_station_caps(cut_directory: Path, config: dict, planes: dict,
                         tolerance: float = 1.0e-8) -> dict:
    """Compare blind-cut caps with the configured sampled terminal station rings."""
    stations = sample_stations(config)
    checks = {}
    for region, station_index, cap_name in (
        ("inlet", 1, "inlet.stl"),
        ("outlet", len(stations) - 2, "outlet.stl"),
    ):
        station = stations[station_index]
        plane_x = float(planes[region]["point"][0])
        expected_vertices = {
            (plane_x, float(y), float(z)) for y, z in station[3]
        }
        cap_triangles = read_stl(cut_directory / cap_name)
        actual_vertices = {
            point for triangle in cap_triangles for point in triangle
        }
        if len(actual_vertices) != len(expected_vertices):
            raise RuntimeError(
                f"{region} cap has {len(actual_vertices)} vertices; "
                f"station ring has {len(expected_vertices)}"
            )
        for expected in expected_vertices:
            if min(math.dist(expected, actual) for actual in actual_vertices) > tolerance:
                raise RuntimeError(f"{region} cap does not reuse the configured station-ring vertices")
        for actual in actual_vertices:
            if abs(actual[0] - plane_x) > tolerance:
                raise RuntimeError(f"{region} cap contains a vertex outside its cutting plane")

        cap_area = 0.0
        for a, b, c in cap_triangles:
            ab = tuple(b[i] - a[i] for i in range(3))
            ac = tuple(c[i] - a[i] for i in range(3))
            cross = (
                ab[1] * ac[2] - ab[2] * ac[1],
                ab[2] * ac[0] - ab[0] * ac[2],
                ab[0] * ac[1] - ab[1] * ac[0],
            )
            cap_area += 0.5 * math.sqrt(sum(value * value for value in cross))
        section = station[3]
        expected_area = abs(sum(
            section[index][0] * section[(index + 1) % len(section)][1]
            - section[(index + 1) % len(section)][0] * section[index][1]
            for index in range(len(section))
        )) * 0.5
        if not math.isclose(cap_area, expected_area, rel_tol=1.0e-6, abs_tol=1.0e-12):
            raise RuntimeError(
                f"{region} cap area {cap_area:.17g} does not match "
                f"station-ring area {expected_area:.17g}"
            )
        checks[region] = {
            "station_index": station_index,
            "plane_x": plane_x,
            "vertex_count": len(actual_vertices),
            "cap_area": cap_area,
            "expected_area": expected_area,
            "matches_station_ring": True,
        }
    return checks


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
    events_directory = refresh_implementation_event_directory(case_root / "events")
    implementation_id = "stl_to_gmsh.variable_section_duct.rectangular_straight_diffuser.generic_planar_cut.python"

    def record_stage(stage_id: str, module: str):
        return ImplementationStageEvent(
            events_directory / f"{stage_id}.events.jsonl",
            stage_id,
            language="python",
            implementation_id=implementation_id,
            module=module,
            mode="PYTHON",
        )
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
    with record_stage("source_stl_generation", "rectangular_diffuser.generate_stl"):
        source_geometry = generate_stl(config_path, source_stl)
    planes = build_cut_planes(config)
    with record_stage("surface_cut", "grid.stl_import.cut_surface_cli"):
        cut = cut_independent_source(source_stl, cut_dir, planes)
    with record_stage("surface_validation", "rectangular_diffuser.validate_station_caps"):
        cut_geometry_validation = validate_station_caps(cut_dir, config, planes)
        cut_stl = cut_dir / "closed_surface.stl"
        if not cut_stl.is_file() or cut_stl.stat().st_size == 0:
            raise RuntimeError("Generic Planar Cut did not produce a closed surface STL")

    with record_stage("volume_mesh_generation", "grid.stl_to_gmsh.generate_volume_mesh"):
        volume_report = generate_volume_mesh(
            cut_stl, volume_mesh, executable, float(size), float(size),
            gmsh_num_threads=1,
            gmsh_algorithm_3d=4,
            gmsh_random_factor_3d=0.0,
            gmsh_random_seed=1,
        )
        if volume_report.get("validated") is not True:
            raise RuntimeError("Generic Planar Cut volume mesh did not pass the shared mesh contract")
    with record_stage("mesh_validation", "grid.stl_to_gmsh.converter.inspect_msh4"):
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
        "cut_geometry_validation": cut_geometry_validation,
        "volume_mesh_report": str(volume_mesh.with_suffix(".report.json")),
        "mesh_file": str(volume_mesh),
        "mesh_summary": summary,
        "validated": True,
    }
    route_report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n",
                                 encoding="utf-8")
    print(f"PASS: straight rectangular diffuser Generic Planar Cut route validated: {volume_mesh}",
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
