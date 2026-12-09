#!/usr/bin/env python3
"""Run the blind-input Generic Planar Cut route for the square-duct T-junction."""
from __future__ import annotations
import argparse, json, math, shutil, subprocess, sys, time
from pathlib import Path
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from grid.stl_to_gmsh.pipe_tee_square_occ import OPERATING_MODES, export_surface, geo_text, validate_square_tee_msh_geometry

DEFAULT_MESH_SIZE = 0.75
CUT_TOLERANCE = 1.0e-7
EXPECTED_GROUPS = {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")}

def build_cut_planes(operating_mode: str) -> list[dict]:
    """Describe exact terminal planes without consulting source metadata."""
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    mapping = OPERATING_MODES[operating_mode]
    ports = (
        ("main_left", (-2.0, 0.0, 0.0), (1.0, 0.0, 0.0), True),
        ("main_right", (2.0, 0.0, 0.0), (1.0, 0.0, 0.0), False),
        ("branch", (0.0, 0.0, 2.5), (0.0, 0.0, 1.0), False),
    )
    return [{
        "name": name, "point": list(point), "normal": list(normal),
        "keep_positive": keep_positive,
        "subregion": mapping[name][1], "parent_region": mapping[name][0],
    } for name, point, normal, keep_positive in ports]

def _run(command: list[str], label: str, cwd: Path, timeout: float = 600.0) -> dict:
    try:
        result = subprocess.run(command, cwd=cwd, check=True, capture_output=True,
                                text=True, timeout=timeout)
    except subprocess.TimeoutExpired as error:
        detail = error.stderr or error.stdout or "no process output"
        raise RuntimeError(f"{label} timed out after {timeout:g} s: {str(detail)[-6000:]}") from error
    except subprocess.CalledProcessError as error:
        detail = error.stderr or error.stdout or str(error)
        raise RuntimeError(f"{label} failed: {str(detail)[-6000:]}") from error
    return {"command": command, "stdout_tail": result.stdout[-6000:],
            "stderr_tail": result.stderr[-6000:]}

def _validate_mesh(mesh: Path) -> dict:
    if not mesh.is_file():
        raise RuntimeError(f"Generic Planar Cut did not produce the expected mesh: {mesh}")
    summary = inspect_msh4(mesh)
    actual = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
    if actual != EXPECTED_GROUPS:
        raise RuntimeError(f"Generic Planar Cut Physical Groups {sorted(actual)} do not match {sorted(EXPECTED_GROUPS)}")
    counts = {(item["dimension"], item["name"]): item.get("element_count", 0)
              for item in summary["physical_groups"]}
    empty = sorted(f"{dim}:{name}" for dim, name in EXPECTED_GROUPS if counts.get((dim, name), 0) <= 0)
    if empty:
        raise RuntimeError(f"Generic Planar Cut has empty Physical Groups: {empty}")
    if summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
        raise RuntimeError("Generic Planar Cut must contain TETRA_4 volume and TRI_3 boundary elements")
    return summary

def run_case(case_directory: Path, gmsh: str, mesh_size: float = DEFAULT_MESH_SIZE,
             operating_mode: str = "main_left_branch_inlets") -> Path:
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    if not math.isfinite(mesh_size) or mesh_size <= 0.0:
        raise ValueError("mesh_size must be positive and finite")
    root = Path(case_directory).expanduser().resolve()
    if root == ROOT or ROOT in root.parents:
        raise ValueError("Generated T-junction assets must stay outside the OneFLOW source tree.")
    executable = shutil.which(gmsh) or gmsh
    inputs, results = root / "input", root / "results"
    inputs.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    source_geo = inputs / "generic_planar_cut_source.geo"
    source_msh = inputs / "generic_planar_cut_source.msh"
    source_stl = inputs / "generic_planar_cut_source.stl"
    planes_file = inputs / "generic_planar_cut_planes.json"
    cut_directory = inputs / "generic_planar_cut"
    mesh = results / "square_tee.msh"
    route_report_path = results / "square_tee.route-report.json"
    for stale in (source_msh, source_stl, mesh, mesh.with_suffix(".report.json"),
                  mesh.with_suffix(".geometry-validation.json"), route_report_path):
        stale.unlink(missing_ok=True)
    if cut_directory.exists(): shutil.rmtree(cut_directory)

    timings = {}
    print("Generic Planar Cut: prepare OCC source shell", flush=True)
    started = time.perf_counter()
    source_geo.write_text(geo_text(mesh_size, operating_mode, preserve_ports=True), encoding="ascii")
    timings["source_geometry_setup"] = time.perf_counter() - started

    print("Generic Planar Cut: generate coarse source surface mesh", flush=True)
    started = time.perf_counter()
    source_meshing = _run([executable, str(source_geo), "-2", "-format", "msh2", "-o", str(source_msh)],
                          "Square-duct OCC source-surface meshing", inputs)
    timings["source_surface_meshing"] = time.perf_counter() - started

    print("Generic Planar Cut: export blind STL input", flush=True)
    started = time.perf_counter()
    exported = export_surface(source_msh, source_stl, operating_mode, refinement_levels=0)
    timings["source_stl_export"] = time.perf_counter() - started

    planes = build_cut_planes(operating_mode)
    planes_file.write_text(json.dumps({
        "schema": "oneflow.generic-multi-plane-cut-request", "version": 1,
        "planes": planes, "tolerance": CUT_TOLERANCE,
    }, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    print("Generic Planar Cut: cut three terminal planes from STL", flush=True)
    started = time.perf_counter()
    cut_execution = _run([
        sys.executable, "-B", "-m", "grid.stl_import.cut_surface_cli",
        "--input", str(source_stl), "--output-directory", str(cut_directory),
        "--planes-json", str(planes_file), "--tolerance", str(CUT_TOLERANCE),
    ], "Square-duct Generic Planar Cut", ROOT)
    timings["multi_plane_cut"] = time.perf_counter() - started
    cut_report_path = cut_directory / "cut_report.json"
    if not cut_report_path.is_file():
        raise RuntimeError("Generic Planar Cut CLI completed without writing cut_report.json")
    cut_report = json.loads(cut_report_path.read_text(encoding="utf-8"))
    if cut_report.get("analytic_geometry_metadata_read") is not False:
        raise RuntimeError("Generic Planar Cut must not read analytic geometry metadata")
    if cut_report.get("source_region_manifest_read") is not False:
        raise RuntimeError("Generic Planar Cut must not read the source region manifest")
    if cut_report.get("closed_surface_is_closed") is not True:
        raise RuntimeError("Generic Planar Cut did not produce a closed volume-meshable surface")
    for plane in planes:
        cap = cut_report.get("caps", {}).get(plane["subregion"], {})
        if not cap.get("reused_from_source") or cap.get("generated") or cap.get("omitted"):
            raise RuntimeError(f"Unexpected source-cap reuse result for {plane['name']}: {cap}")
    cut_surface = Path(cut_report["artifacts"]["closed_surface"])
    if not cut_surface.is_file():
        raise RuntimeError(f"Generic Planar Cut output STL is missing: {cut_surface}")

    print("Generic Planar Cut: generate coarse TETRA_4 volume mesh", flush=True)
    started = time.perf_counter()
    volume_report = generate_volume_mesh(
        cut_surface, mesh, executable, mesh_size, mesh_size,
        region_surface_topology="reparametrize", gmsh_timeout_seconds=600.0,
    )
    timings["volume_mesh_generation"] = time.perf_counter() - started
    if volume_report.get("validated") is not True:
        raise RuntimeError("Generic Planar Cut square T-junction volume meshing failed")

    print("Generic Planar Cut: validate Physical Groups and analytic boundary", flush=True)
    summary = _validate_mesh(mesh)
    boundary_geometry = validate_square_tee_msh_geometry(mesh)
    validation = {
        "schema": "oneflow.square-pipe-tee-boundary-validation", "version": 1,
        "route": "generic_planar_cut", "geometry_source": "generic_planar_cut",
        "geometry_variant": "square_duct",
        "geometry_input_policy": "blind_input_no_geometry_metadata_or_source_region_manifest",
        "operating_mode": operating_mode, "mesh_size": mesh_size,
        "cut_tolerance": CUT_TOLERANCE, "source_surface_file": str(source_stl),
        "cut_surface_file": str(cut_surface), "mesh": str(mesh),
        "mesh_summary": summary, "boundary_geometry": boundary_geometry,
        "cut_report": cut_report, "source_surface": exported["surface"],
        "stage_timings_seconds": timings,
    }
    mesh.with_suffix(".geometry-validation.json").write_text(
        json.dumps(validation, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    route_report = {
        "schema": "oneflow.square-pipe-tee-route-validation", "version": 1,
        "route": "generic_planar_cut", "geometry_source": "generic_planar_cut",
        "geometry_variant": "square_duct", "operating_mode": operating_mode,
        "source_geometry_file": str(source_geo), "source_surface_mesh": str(source_msh),
        "source_surface_file": str(source_stl), "planes_file": str(planes_file),
        "cut_report_file": str(cut_report_path), "mesh_file": str(mesh),
        "mesh_summary": summary, "source_meshing": source_meshing,
        "cut_execution": cut_execution,
        "volume_mesh_report": str(mesh.with_suffix(".report.json")),
        "stage_timings_seconds": timings, "validated": True,
    }
    route_report_path.write_text(json.dumps(route_report, indent=2, sort_keys=True) + "\n",
                                 encoding="utf-8")
    print(f"PASS: square-duct Generic Planar Cut mesh validated: {mesh}", flush=True)
    return mesh

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=DEFAULT_MESH_SIZE)
    parser.add_argument("--operating-mode", choices=tuple(OPERATING_MODES),
                        default="main_left_branch_inlets")
    args = parser.parse_args()
    try:
        run_case(args.case_directory, args.gmsh, args.mesh_size, args.operating_mode)
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"Square-duct Generic Planar Cut failed: {error}\n")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
