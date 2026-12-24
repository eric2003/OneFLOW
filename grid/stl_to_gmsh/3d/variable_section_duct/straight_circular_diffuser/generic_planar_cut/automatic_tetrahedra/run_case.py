#!/usr/bin/env python3
"""Run the blind-input Generic Planar Cut diffuser volume-meshing route."""
from __future__ import annotations

import argparse
import contextlib
import importlib.util
import io
import json
import shutil
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
import grid  # noqa: F401 -- package initialization applies the shared runtime bootstrap
GEOMETRY = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/straight_circular_diffuser/geometry/python"
if str(GEOMETRY) not in sys.path:
    sys.path.insert(0, str(GEOMETRY))

from generate_diffuser import DEFAULT_PARAMETERS, generate as generate_manual_surface
from grid.stl_import.cut_surface_cli import main as cut_surface_main
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
_cut_plane_spec = importlib.util.spec_from_file_location(
    "oneflow_diffuser_cut_planes", GEOMETRY / "cut_planes.py"
)
if _cut_plane_spec is None or _cut_plane_spec.loader is None:
    raise RuntimeError("Cannot load diffuser cut-plane adapter")
_cut_plane_module = importlib.util.module_from_spec(_cut_plane_spec)
_cut_plane_spec.loader.exec_module(_cut_plane_module)
build_diffuser_cut_planes = _cut_plane_module.build_diffuser_cut_planes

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


def _cut_surface(output: Path, source: Path) -> dict:
    planes = build_diffuser_cut_planes(DEFAULT_PARAMETERS)
    arguments = [
        "--input", str(source), "--output-directory", str(output),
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
    report = json.loads((output / "cut_report.json").read_text(encoding="utf-8"))
    if report.get("analytic_geometry_metadata_read") is not False:
        raise RuntimeError("Generic Planar Cut unexpectedly consumed analytic geometry metadata")
    manifest = json.loads((output / "region_manifest.json").read_text(encoding="utf-8"))
    if set(manifest.get("regions", {})) != {"wall", "inflow", "outflow"}:
        raise RuntimeError("Generic Planar Cut did not produce wall/inflow/outflow regions")
    return {"cut_report": report, "planes": planes}


def run_case(case_directory: Path, gmsh: str, mesh_size: float = 0.15) -> Path:
    executable = shutil.which(gmsh) or gmsh
    case_root = Path(case_directory).expanduser().resolve()
    events_directory = case_root / "events"
    events_directory.mkdir(parents=True, exist_ok=True)
    input_dir, results_dir = case_root / "input", case_root / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    source = input_dir / "diffuser_manual_source.stl"
    cut_dir = input_dir / "generic_planar_cut"
    mesh = results_dir / "diffuser.msh"
    route_report_path = results_dir / "diffuser.route-report.json"
    for stale in (source, source.with_suffix(".geometry.json"), input_dir / "region_manifest.json",
                  mesh, mesh.with_suffix(".geo"), mesh.with_suffix(".report.json"), route_report_path):
        stale.unlink(missing_ok=True)
    if cut_dir.exists():
        shutil.rmtree(cut_dir)

    geometry = generate_manual_surface(source)
    cut = _cut_surface(cut_dir, source)
    cut_stl = cut_dir / "closed_surface.stl"
    volume_report = generate_volume_mesh(
        cut_stl, mesh, executable, mesh_size, mesh_size,
        gmsh_num_threads=1,
        gmsh_algorithm_3d=4,
        gmsh_random_factor_3d=0.0,
        gmsh_random_seed=1,
    )
    if volume_report.get("validated") is not True:
        raise RuntimeError("Generic Planar Cut volume meshing did not pass the shared mesh contract")
    summary = _validate_mesh(mesh)
    report = {
        "schema": "oneflow.straight-circular-diffuser.route-validation",
        "version": 1,
        "route": "generic_planar_cut",
        "geometry_source": "blind-input generic two-plane cut of independent Manual STL",
        "source_stl": str(source),
        "cut_surface_stl": str(cut_stl),
        "cut_report": str(cut_dir / "cut_report.json"),
        "region_manifest": str(cut_dir / "region_manifest.json"),
        "cutting_planes": cut["planes"],
        "cut_counts": cut["cut_report"]["counts"],
        "volume_mesh_report": str(mesh.with_suffix(".report.json")),
        "mesh_file": str(mesh),
        "mesh_summary": summary,
        "validated": True,
    }
    route_report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"PASS: diffuser Generic Planar Cut route validated: {mesh}", flush=True)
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
        parser.exit(2, f"Generic Planar Cut diffuser failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
