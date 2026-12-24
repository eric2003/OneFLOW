#!/usr/bin/env python3
"""Isolated full-route cross-over experiment for the two circular T-tee generators.

This experiment intentionally does not modify or register production Cases.
It reuses the existing route implementations as read-only method references,
while adapting their OCC geometry inputs to the selected target geometry.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import re
import shutil
import subprocess
import sys
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from oneflow_python_runtime import configure_python_runtime
configure_python_runtime()
TEE_ROOT = ROOT / "grid/stl_to_gmsh/3d/pipe_tee"
CIRCULAR_PY = TEE_ROOT / "circular_duct/geometry/python"
OECD_PY = TEE_ROOT / "oecd_nea_vattenfall/geometry/python"
CIRCULAR_BENCHMARK = TEE_ROOT / "circular_duct/automatic_tetrahedra/benchmark.json"
OECD_BENCHMARK = TEE_ROOT / "oecd_nea_vattenfall/automatic_tetrahedra/benchmark.json"
MODE = "main_left_branch_inlets"
# Use one controlled target size for both surface strategies on each geometry.
# 20% of the smallest port diameter gives the smaller branch at least five
# target edge lengths across its diameter; the prior 35% of main diameter
# produced only about two target lengths across the OECD branch.
CROSS_OVER_MESH_SIZE_RATIO = 0.20
SURFACE_MSH_VERSION = "4.1"
SURFACE_MSH_FORMAT = "msh4"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load experiment method module: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _geometry(geometry_id: str) -> dict:
    source = CIRCULAR_BENCHMARK if geometry_id == "circular_duct" else OECD_BENCHMARK
    data = json.loads(source.read_text(encoding="utf-8"))
    if geometry_id == "circular_duct":
        g = data["geometry"]
        # The canonical circular-duct benchmark is authored in millimetres;
        # this isolated cross-over experiment uses SI metres internally.
        scale_to_m = 1.0e-3 if g.get("units") == "mm" else 1.0
        main_radius = float(g["main_duct"]["radius"])
        branch_radius = float(g["branch_duct"]["radius"])
        main_d = 2.0 * main_radius * scale_to_m
        branch_d = 2.0 * branch_radius * scale_to_m
        return {
            "id": geometry_id, "main_diameter": main_d, "branch_diameter": branch_d,
            "main_left": abs(float(g["main_duct"]["x_min"])) * scale_to_m,
            "main_right": float(g["main_duct"]["x_max"]) * scale_to_m,
            "branch_end": float(g["branch_duct"]["z_max"]) * scale_to_m,
            "mesh_size": CROSS_OVER_MESH_SIZE_RATIO * min(main_d, branch_d),
        }
    g = data["geometry"]
    return {
        "id": geometry_id,
        "main_diameter": float(g["main_pipe"]["inner_diameter"]),
        "branch_diameter": float(g["branch_pipe"]["inner_diameter"]),
        "main_left": float(g["main_pipe"]["inlet_length"]),
        "main_right": float(g["main_pipe"]["outlet_length"]),
        "branch_end": float(g["branch_pipe"]["inlet_length"]),
        "mesh_size": CROSS_OVER_MESH_SIZE_RATIO * min(
            float(g["main_pipe"]["inner_diameter"]),
            float(g["branch_pipe"]["inner_diameter"]),
        ),
    }


def _surface_mesh_size(geometry: dict, strategy: str) -> float:
    """Return the geometry-controlled target size shared by both strategies.

    Strategy-specific refinement/export behavior remains under test, but the
    target OCC surface and downstream volume mesh resolution must be identical
    within each geometry row of the cross-over matrix.
    """
    if strategy not in {"circular", "oecd"}:
        raise ValueError(f"Unsupported cross-over surface strategy: {strategy}")
    return geometry["mesh_size"]


def _inspect_cross_over_volume_mesh(path: Path, geometry: dict) -> dict:
    """Require every tetrahedron to lie within the intended analytic pipe union."""
    from grid.stl_to_gmsh.converter import inspect_msh4

    contract = {
        "main_diameter": geometry["main_diameter"],
        "branch_diameter": geometry["branch_diameter"],
        "main_inlet_length": geometry["main_left"],
        "main_outlet_length": geometry["main_right"],
        "branch_inlet_length": geometry["branch_end"],
    }
    summary = inspect_msh4(path, geometry_contract=contract)
    validation = summary.get("geometry_validation") or {}
    if (
        validation.get("status") != "PASS"
        or validation.get("checked_tetrahedra") != summary.get("tetrahedron_elements")
    ):
        raise ValueError(
            "Cross-over volume mesh failed analytic fluid-domain containment validation."
        )
    return summary


def _geo_text(geometry: dict, strategy: str) -> str:
    """Create the target geometry using the selected route's OCC meshing conventions."""
    ml, mr = geometry["main_left"], geometry["main_right"]
    rm, rb = geometry["main_diameter"] / 2.0, geometry["branch_diameter"] / 2.0
    lb, h = geometry["branch_end"], _surface_mesh_size(geometry, strategy)
    if strategy == "circular":
        # The original absolute 1e-7 m OCC selector tolerance is not scale-safe
        # when this route is transferred to the much smaller OECD geometry.
        # Adapt only the selector slab; retain Circular STL refinement/orientation.
        eps = max(1.0e-7, h * 1.0e-3)
        groups = """
Physical Surface("main_left", 2) = {left[]};
Physical Surface("main_right", 3) = {right[]};
Physical Surface("branch", 4) = {branch[]};
"""
    else:
        eps = max(1.0e-5, h * 1.0e-3)
        groups = """
Physical Surface("main_inflow", 2) = {left[]};
Physical Surface("outflow", 3) = {right[]};
Physical Surface("branch_inflow", 4) = {branch[]};
"""
    return f'''SetFactory("OpenCASCADE");
Geometry.OCCBooleanPreserveNumbering = 0;
Mesh.MshFileVersion = {SURFACE_MSH_VERSION};
Mesh.MeshSizeMin = {h:.12g};
Mesh.MeshSizeMax = {h:.12g};
Mesh.MeshSizeFromCurvature = 16;
Mesh.MeshSizeExtendFromBoundary = 1;
Cylinder(1) = {{{-ml:.12g}, 0, 0, {ml + mr:.12g}, 0, 0, {rm:.12g}}};
Cylinder(2) = {{0, 0, 0, 0, 0, {lb:.12g}, {rb:.12g}}};
fluid[] = BooleanUnion{{ Volume{{1}}; Delete; }}{{ Volume{{2}}; Delete; }};
surfaces[] = Boundary{{ Volume{{fluid[]}}; }};
left[] = Surface In BoundingBox{{ {-ml-eps:.12g}, {-rm-eps:.12g}, {-rm-eps:.12g}, {-ml+eps:.12g}, {rm+eps:.12g}, {rm+eps:.12g} }};
right[] = Surface In BoundingBox{{ {mr-eps:.12g}, {-rm-eps:.12g}, {-rm-eps:.12g}, {mr+eps:.12g}, {rm+eps:.12g}, {rm+eps:.12g} }};
branch[] = Surface In BoundingBox{{ {-rb-eps:.12g}, {-rb-eps:.12g}, {lb-eps:.12g}, {rb+eps:.12g}, {rb+eps:.12g}, {lb+eps:.12g} }};
wall[] = surfaces[];
wall[] -= left[];
wall[] -= right[];
wall[] -= branch[];
Physical Surface("wall", 1) = {{wall[]}};
{groups}
Physical Volume("fluid_domain", 1) = {{fluid[]}};
'''


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_project_manifest(
    case_dir: Path, geometry_id: str, strategy: str, geometry: dict, stl: Path,
) -> Path:
    """Write the same checksum-aware project contract used by Mesh Generation."""
    region_path = stl.parent / "region_manifest.json"
    regions = json.loads(region_path.read_text(encoding="utf-8"))
    if regions.get("schema") != "oneflow.stl-surface-regions":
        raise ValueError(f"Unsupported cross-over region manifest: {region_path}")
    if set(regions.get("regions", {})) != {"wall", "inflow", "outflow"}:
        raise ValueError("Cross-over STL must retain wall, inflow and outflow regions.")
    if _sha(stl) != regions.get("closed_surface_sha256"):
        raise ValueError("Cross-over STL checksum does not match region_manifest.json.")
    subregions = regions.get("subregions", {})
    if not isinstance(subregions, dict) or not subregions:
        raise ValueError("Cross-over STL must retain named port subregions.")
    for collection_name in ("regions", "subregions"):
        records = regions[collection_name]
        for region_name, record in records.items():
            if not isinstance(record, dict):
                raise ValueError(f"Invalid {collection_name} record: {region_name}")
            filename = record.get("file")
            if (
                not isinstance(filename, str)
                or Path(filename).name != filename
                or "/" in filename or "\\" in filename
            ):
                raise ValueError(f"Unsafe STL region filename for {region_name}: {filename!r}")
            region_file = stl.parent / filename
            if not region_file.is_file() or _sha(region_file) != record.get("sha256"):
                raise ValueError(f"Missing or checksum-mismatched STL region: {region_file}")
            if collection_name == "subregions" and record.get("parent_region") not in regions["regions"]:
                raise ValueError(f"Invalid parent region for STL subregion: {region_name}")
    geometry_name = (
        "circular_duct_comparison_pipe_tee"
        if geometry_id == "circular_duct"
        else "pipe_tee_oecd_nea_vattenfall"
    )
    mesh_case_id = (
        "stl_to_gmsh_pipe_tee_circular_duct_occ_to_stl"
        if geometry_id == "circular_duct"
        else "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl"
    )
    manifest = {
        "schema": "oneflow.mesh-generation-project",
        "version": 1,
        "name": f"{geometry_id}_{strategy}_cross_over",
        "template_case_id": None,
        "mesh_case_id": mesh_case_id,
        "input_stl": "input/cross_over_surface.stl",
        "output_mesh": "results/cross_over_volume.msh",
        "mesh_size": geometry["mesh_size"],
        "boundary_name": "wall",
        "volume_name": "fluid_domain",
        "source_stl": str(stl.resolve()),
        "geometry": geometry_name,
        "boundary_regions": sorted(regions["regions"]),
        "boundary_subregions": sorted(subregions),
        "benchmark_family": "pipe_tee",
        "geometry_variant": geometry_id,
        "geometry_source": "occ_to_stl",
        "volume_mesh_method": "automatic_tetrahedra",
        "port_identities": ["main_left", "main_right", "branch"],
        "cross_over_generation_method": strategy,
        "operating_mode": MODE,
        "experimental_only": True,
    }
    path = case_dir / "project.json"
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def _residual_summary(report: dict, validation_root: Path) -> dict | None:
    """Summarize the solver residual table when the shared workflow recorded it."""
    artifact_records = (report.get("artifacts") or {}).get("files", [])
    candidates = []
    for record in artifact_records:
        if not isinstance(record, dict) or not isinstance(record.get("path"), str):
            continue
        relative = Path(record["path"])
        if (
            not relative.is_absolute()
            and ".." not in relative.parts
            and "oneflow_cfd_solve" in relative.parts
            and relative.suffix.lower() == ".dat"
            and relative.name.lower().startswith("res")
        ):
            candidate = validation_root / relative
            if candidate.is_file():
                candidates.append(candidate)
    if not candidates:
        return None
    residual_file = sorted(candidates, key=lambda item: item.as_posix().casefold())[0]
    variables: list[str] = []
    rows: list[list[float]] = []
    reading_variables = False
    for line in residual_file.read_text(encoding="utf-8", errors="replace").splitlines():
        stripped = line.strip()
        if stripped.lower().startswith("variables"):
            reading_variables = True
            variables.extend(re.findall(r'"([^"]+)"', stripped))
            continue
        if reading_variables and stripped.startswith('"'):
            variables.extend(re.findall(r'"([^"]+)"', stripped))
            continue
        if not variables or not stripped:
            continue
        fields = stripped.split()
        if len(fields) != len(variables):
            continue
        try:
            values = [float(field) for field in fields]
        except ValueError:
            continue
        rows.append(values)
    residual_indices = [
        index for index, name in enumerate(variables)
        if name.lower().startswith("res")
    ]
    if not rows or not residual_indices:
        return None
    first = rows[0]
    last = rows[-1]
    finite = all(
        math.isfinite(row[index])
        for row in rows for index in residual_indices
    )
    first_residuals = {
        variables[index]: (
            first[index] if math.isfinite(first[index]) else str(first[index])
        )
        for index in residual_indices
    }
    last_residuals = {
        variables[index]: (
            last[index] if math.isfinite(last[index]) else str(last[index])
        )
        for index in residual_indices
    }
    ratios = {}
    for index in residual_indices:
        ratio = last[index] / first[index] if first[index] != 0.0 else None
        ratios[variables[index]] = (
            ratio if ratio is None or math.isfinite(ratio) else str(ratio)
        )
    return {
        "file": residual_file.relative_to(validation_root).as_posix(),
        "row_count": len(rows),
        "first_iteration": first[0],
        "last_iteration": last[0],
        "residuals_first": first_residuals,
        "residuals_last": last_residuals,
        "last_to_first_ratio": ratios,
        "finite": finite,
    }


def build_cfd_validation_command(
    repository_root: Path, geometry_id: str, mesh_file: Path,
    project_directory: Path, stage_root: Path, oneflow_executable: Path,
    gmsh: str, max_steps: int = 2,
) -> list[str]:
    """Reuse the shared Mesh-to-CFD workflow for one existing cross-over MSH."""
    case_ids = {
        "circular_duct": "stl_to_gmsh_pipe_tee_circular_duct_occ_to_stl",
        "oecd_nea_vattenfall": "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl",
    }
    if geometry_id not in case_ids:
        raise ValueError(f"Unsupported cross-over target geometry: {geometry_id}")
    if max_steps < 1:
        raise ValueError("CFD smoke-test steps must be at least one.")
    return [
        sys.executable, str(repository_root / "tools/oneflow_gui/mesh_validation.py"),
        "--oneflow-executable", str(oneflow_executable),
        "--gmsh", gmsh,
        "--mesh-case-id", case_ids[geometry_id],
        "--cfd-template-id", "laminar_flat_plate",
        "--max-steps", str(max_steps),
        "--operating-mode", MODE,
        "--stage-root", str(stage_root),
        "--mesh-file", str(mesh_file),
        "--project-directory", str(project_directory),
    ]


def _load_existing_cell_result(
    case_dir: Path, geometry_id: str, strategy: str,
) -> dict:
    """Load and checksum-check the completed matrix cell without regenerating it."""
    input_dir, result_dir = case_dir / "input", case_dir / "results"
    stl = input_dir / "cross_over_surface.stl"
    surface_msh = input_dir / "cross_over_surface.msh"
    volume_msh = result_dir / "cross_over_volume.msh"
    volume_report = volume_msh.with_suffix(".report.json")
    result_path = result_dir / "cross-over-result.json"
    required = (stl, surface_msh, input_dir / "region_manifest.json",
                stl.with_suffix(".geometry.json"), volume_msh, volume_report, result_path)
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise FileNotFoundError(
            "Cannot reuse this cross-over cell; required artifacts are missing: "
            + ", ".join(missing)
        )
    previous = json.loads(result_path.read_text(encoding="utf-8"))
    if (
        previous.get("geometry_id") != geometry_id
        or previous.get("generation_method") != strategy
        or previous.get("status") != "PROCESS_PASS"
        or previous.get("operating_mode") != MODE
        or previous.get("geometry_parameters_m") != _geometry(geometry_id)
        or previous.get("surface_mesh_size_m") != _surface_mesh_size(_geometry(geometry_id), strategy)
        or previous.get("volume_mesh_size_m") != _geometry(geometry_id)["mesh_size"]
    ):
        raise ValueError(
            f"Existing cross-over result does not match the current {geometry_id}/{strategy} contract or did not pass."
        )
    if previous.get("stl_sha256") != _sha(stl):
        raise ValueError("Existing cross-over STL checksum differs from its recorded result.")
    if previous.get("surface_msh_sha256") != _sha(surface_msh):
        raise ValueError("Existing cross-over surface MSH checksum differs from its recorded result.")
    expected_volume_sha = previous.get("volume_mesh_sha256")
    if expected_volume_sha and expected_volume_sha != _sha(volume_msh):
        raise ValueError("Existing volume MSH checksum differs from its recorded result.")
    report = json.loads(volume_report.read_text(encoding="utf-8"))
    if report.get("validated") is not True:
        raise ValueError("Existing volume-mesh report does not record validated=true.")
    mesh_summary = _inspect_cross_over_volume_mesh(volume_msh, _geometry(geometry_id))
    result = dict(previous)
    result.update({
        "status": "PROCESS_PASS",
        "volume_mesh": str(volume_msh),
        "volume_report": str(volume_report),
        "volume_mesh_sha256": _sha(volume_msh),
        "volume_mesh_summary": mesh_summary,
        "geometry_validation": mesh_summary["geometry_validation"],
        "reused_existing_mesh": True,
    })
    return result


def run_one(geometry_id: str, strategy: str, output_root: Path, gmsh: str, oneflow_executable: Path | None = None, max_steps: int = 2, reuse_existing_mesh: bool = False) -> dict:
    geometry = _geometry(geometry_id)
    case_dir = output_root / geometry_id / f"{strategy}_method"
    input_dir, result_dir = case_dir / "input", case_dir / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    result_dir.mkdir(parents=True, exist_ok=True)
    geo = input_dir / "cross_over_surface.geo"
    surface_msh = input_dir / "cross_over_surface.msh"
    stl = input_dir / "cross_over_surface.stl"
    volume_msh = result_dir / "cross_over_volume.msh"
    executable = shutil.which(gmsh) or gmsh
    if reuse_existing_mesh:
        result = _load_existing_cell_result(case_dir, geometry_id, strategy)
    else:
        geo.write_text(_geo_text(geometry, strategy), encoding="ascii")
        subprocess.run(
            [executable, str(geo), "-2", "-format", SURFACE_MSH_FORMAT, "-o", str(surface_msh)],
            check=True, cwd=input_dir, capture_output=True, text=True,
        )

        if strategy == "circular":
            method = _load_module("cross_over_circular_method", CIRCULAR_PY / "circular_tee_occ.py")
            method.export_surface(surface_msh, stl, MODE)
        else:
            method = _load_module("cross_over_oecd_method", OECD_PY / "generate_pipe_tee.py")
            method.export_surface(
                surface_msh, stl, mesh_size=_surface_mesh_size(geometry, strategy),
                geometry_parameters={
                    "main_diameter": geometry["main_diameter"],
                    "branch_diameter": geometry["branch_diameter"],
                    "main_inlet_length": geometry["main_left"],
                    "main_outlet_length": geometry["main_right"],
                    "branch_inlet_length": geometry["branch_end"],
                    "mesh_size": _surface_mesh_size(geometry, strategy),
                },
                operating_mode=MODE,
            )

        # The imported exporters write their original Case identity into sidecars.
        # Replace only the experiment sidecar so provenance describes this matrix cell.
        experiment_manifest = {
            "schema": "oneflow.pipe-tee-cross-over-experiment",
            "version": 1,
            "geometry_id": geometry_id,
            "generation_method": strategy,
            "operating_mode": MODE,
            "geometry_parameters_m": geometry,
            "surface_mesh_size_m": _surface_mesh_size(geometry, strategy),
            "volume_mesh_size_m": geometry["mesh_size"],
            "mesh_size_ratio_to_minimum_port_diameter": CROSS_OVER_MESH_SIZE_RATIO,
            "experiment_scope": "shared_geometry_and_volume_mesher; compare surface_strategy_export_refinement",
            "surface_msh_sha256": _sha(surface_msh),
            "stl_sha256": _sha(stl),
            "region_manifest": "region_manifest.json",
            "method_source": (
                "circular_duct/geometry/python/circular_tee_occ.py"
                if strategy == "circular"
                else "oecd_nea_vattenfall/geometry/python/generate_pipe_tee.py"
            ),
            "experimental_only": True,
        }
        stl.with_suffix(".cross-over.json").write_text(
            json.dumps(experiment_manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )

        from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
        report = generate_volume_mesh(stl, volume_msh, executable,
                                      geometry["mesh_size"], geometry["mesh_size"])
        if report.get("validated") is not True:
            raise RuntimeError("Shared STL-to-volume meshing did not pass structural validation.")
        mesh_summary = _inspect_cross_over_volume_mesh(volume_msh, geometry)
        result = {
            **experiment_manifest,
            "status": "PROCESS_PASS",
            "volume_mesh": str(volume_msh),
            "volume_report": str(volume_msh.with_suffix(".report.json")),
            "volume_mesh_sha256": _sha(volume_msh),
            "volume_mesh_summary": mesh_summary,
            "geometry_validation": mesh_summary.get("geometry_validation"),
        }
    if oneflow_executable is not None and result["status"] == "PROCESS_PASS":
        try:
            oneflow_path = Path(oneflow_executable).expanduser()
            resolved_oneflow = shutil.which(str(oneflow_path)) or (
                str(oneflow_path.resolve()) if oneflow_path.is_file() else None
            )
            if not resolved_oneflow:
                raise FileNotFoundError(f"OneFLOW executable not found: {oneflow_executable}")
            project_manifest = _write_project_manifest(
                case_dir, geometry_id, strategy, geometry, stl
            )
            validation_root = case_dir / "cfd_validation"
            command = build_cfd_validation_command(
                ROOT, geometry_id, volume_msh, case_dir, validation_root,
                Path(resolved_oneflow), executable, max_steps,
            )
            completed = subprocess.run(
                command, cwd=ROOT, capture_output=True, text=True, check=False,
            )
            cfd_log = result_dir / "cfd-validation.log"
            cfd_log.write_text(
                "$ " + json.dumps(command, ensure_ascii=True) + "\n"
                + completed.stdout + completed.stderr,
                encoding="utf-8", newline="\n",
            )
            print(f"=== CFD smoke: geometry={geometry_id}, method={strategy} ===", flush=True)
            if completed.stdout:
                print(completed.stdout, end="", flush=True)
            if completed.stderr:
                print(completed.stderr, end="", file=sys.stderr, flush=True)
            report_path = validation_root / "mesh-validation-report.json"
            cfd_report = None
            if report_path.is_file():
                cfd_report = json.loads(report_path.read_text(encoding="utf-8"))
            residual_summary = (
                _residual_summary(cfd_report, validation_root)
                if isinstance(cfd_report, dict) else None
            )
            cfd_passed = (
                completed.returncode == 0
                and isinstance(cfd_report, dict)
                and cfd_report.get("schema") == "oneflow.run-report"
                and (residual_summary is None or residual_summary["finite"])
            )
            if residual_summary is not None:
                print("CFD residual summary: " + json.dumps(residual_summary, sort_keys=True), flush=True)
            result["cfd_validation"] = {
                "status": "PASS" if cfd_passed else "FAIL",
                "exit_code": completed.returncode,
                "report": str(report_path) if report_path.is_file() else None,
                "console_log": str(cfd_log),
                "project_manifest": str(project_manifest),
                "stages": cfd_report.get("stages", {}) if isinstance(cfd_report, dict) else {},
                "metrics": cfd_report.get("metrics", {}) if isinstance(cfd_report, dict) else {},
                "residual_summary": residual_summary,
                "note": "CFD smoke completion and finite residuals are diagnostic only; they are not mesh-quality acceptance or physical validation.",
            }
        except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as error:
            result["cfd_validation"] = {
                "status": "FAIL",
                "error_type": type(error).__name__,
                "error": str(error),
                "note": "CFD validation failed after mesh generation; matrix execution continues.",
            }
    elif oneflow_executable is not None:
        result["cfd_validation"] = {
            "status": "NOT_RUN",
            "note": "CFD was skipped because the volume-mesh generation checks did not pass.",
        }
    else:
        result["cfd_validation"] = {
            "status": "NOT_RUN",
            "note": "No OneFLOW executable was supplied.",
        }
    (result_dir / "cross-over-result.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-root", type=Path, required=True,
                        help="Dedicated experiment output directory outside the source tree.")
    parser.add_argument("--gmsh", default="gmsh")
    parser.add_argument("--oneflow-executable", type=Path, required=True,
                        help="OneFLOW executable used for CGNS ingestion and CFD smoke tests.")
    parser.add_argument("--max-steps", type=int, default=2,
                        help="Bounded CFD smoke-test iteration count (default: 2).")
    parser.add_argument("--reuse-existing-meshes", action="store_true",
                        help="Reuse checksum-matched MSH/STL artifacts and skip mesh regeneration.")
    parser.add_argument("--geometry", choices=("circular_duct", "oecd_nea_vattenfall", "all"), default="all")
    parser.add_argument("--strategy", choices=("circular", "oecd", "all"), default="all")
    args = parser.parse_args()
    if args.max_steps < 1:
        parser.error("--max-steps must be at least one.")
    oneflow_path = args.oneflow_executable.expanduser()
    resolved_oneflow = shutil.which(str(oneflow_path)) or (
        str(oneflow_path.resolve()) if oneflow_path.is_file() else None
    )
    if not resolved_oneflow:
        parser.error(f"OneFLOW executable not found: {args.oneflow_executable}")
    args.oneflow_executable = Path(resolved_oneflow)
    output_root = args.output_root.expanduser().resolve()
    if output_root == ROOT or ROOT in output_root.parents:
        parser.error("--output-root must be outside the OneFLOW source tree.")
    geometries = ("circular_duct", "oecd_nea_vattenfall") if args.geometry == "all" else (args.geometry,)
    strategies = ("circular", "oecd") if args.strategy == "all" else (args.strategy,)
    results = []
    for geometry_id in geometries:
        for strategy in strategies:
            print(f"=== Cross-over: geometry={geometry_id}, method={strategy} ===", flush=True)
            try:
                results.append(run_one(
                    geometry_id, strategy, output_root, args.gmsh,
                    args.oneflow_executable, args.max_steps,
                    args.reuse_existing_meshes,
                ))
            except Exception as error:
                traceback.print_exc()
                results.append({
                    "geometry_id": geometry_id,
                    "generation_method": strategy,
                    "status": "PROCESS_FAIL",
                    "error_type": type(error).__name__,
                    "error": str(error),
                    "experimental_only": True,
                })
    summary = {"schema": "oneflow.pipe-tee-cross-over-matrix", "version": 1,
               "experimental_only": True, "results": results}
    output_root.mkdir(parents=True, exist_ok=True)
    (output_root / "cross-over-matrix.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return 0 if all(
        item.get("status") == "PROCESS_PASS"
        and (item.get("cfd_validation") or {}).get("status") == "PASS"
        for item in results
    ) else 1


if __name__ == "__main__":
    raise SystemExit(main())
