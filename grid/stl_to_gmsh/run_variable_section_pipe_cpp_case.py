#!/usr/bin/env python3
"""Run the prebuilt C++ Variable-Section Pipe producer and validate it against Python."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

CASE = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/straight_circular_diffuser"
GEOMETRY = CASE / "geometry/python"
if str(GEOMETRY) not in sys.path:
    sys.path.insert(0, str(GEOMETRY))

from generate_diffuser import DEFAULT_PARAMETERS, analytic_volume, generate as generate_python_reference
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from grid.stl_to_gmsh.run_rectangular_diffuser_cpp_case import (
    _validate_mesh, discover_geometry_executable,
)

def _run(command: list[str], *, label: str) -> subprocess.CompletedProcess:
    try:
        return subprocess.run(command, cwd=ROOT, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as error:
        detail = error.stderr or error.stdout or str(error)
        raise RuntimeError(f"{label} failed: {detail[-5000:]}") from error


def _clean_stl_family(stl: Path) -> None:
    for artifact in stl.parent.glob(f"{stl.stem}.*.stl"):
        artifact.unlink(missing_ok=True)


def _compare_with_python(cpp_manifest: dict, python_report: dict, parameters: dict) -> dict:
    cpp_surface = cpp_manifest["surface"]
    python_surface = python_report["surface"]
    analytic = analytic_volume(parameters)
    if not math.isclose(cpp_surface["analytic_volume"], analytic, rel_tol=1.0e-12):
        raise RuntimeError("C++ analytic volume does not match the Python cosine-profile reference")
    cpp_counts = cpp_manifest["region_triangle_counts"]
    python_counts = python_report["region_triangle_counts"]
    if set(cpp_counts) != set(python_counts):
        raise RuntimeError("C++ and Python boundary-region names differ")
    if cpp_counts["wall"] != python_counts["wall"]:
        raise RuntimeError("C++ and Python lateral-wall triangulations differ")
    circumferential = int(parameters["circumferential_divisions"])
    # The C++ sweep uses a centroid fan (N cap triangles); the Python
    # reference uses polygon triangulation (N-2). Both describe the same
    # planar circular-polygon caps, so compare their geometry and not counts.
    if (cpp_counts["inflow"], cpp_counts["outflow"]) != (circumferential, circumferential):
        raise RuntimeError("Unexpected C++ inlet/outlet cap triangulation")
    if (python_counts["inflow"], python_counts["outflow"]) != (
        circumferential - 2, circumferential - 2
    ):
        raise RuntimeError("Unexpected Python inlet/outlet cap triangulation")
    if cpp_surface["triangle_count"] - python_surface["triangle_count"] != 4:
        raise RuntimeError("C++ and Python cap triangulation difference is not the expected four triangles")
    if not math.isclose(cpp_surface["signed_volume"], python_surface["signed_volume"],
                        rel_tol=1.0e-8, abs_tol=1.0e-12):
        raise RuntimeError("C++ and Python swept-surface volumes differ")
    if cpp_surface["relative_volume_error"] > 0.01 or python_surface["relative_volume_error"] > 0.01:
        raise RuntimeError("C++ or Python surface differs from analytic volume by more than 1%")
    return {
        "analytic_volume": analytic,
        "cpp_signed_volume": cpp_surface["signed_volume"],
        "python_signed_volume": python_surface["signed_volume"],
        "cpp_triangle_count": cpp_surface["triangle_count"],
        "python_triangle_count": python_surface["triangle_count"],
        "cpp_region_triangle_counts": cpp_counts,
        "python_region_triangle_counts": python_counts,
        "cap_triangulation_difference": "C++ centroid fan N; Python polygon triangulation N-2 per end",
        "matched": True,
    }


def run_case(case_directory: Path, *, gmsh: str, mesh_size: float = 0.15,
             parameters: dict | None = None, units: str = "m",
             executable: Path | None = None) -> Path:
    if not gmsh:
        raise ValueError("Gmsh executable is required")
    if not math.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("mesh_size must be finite and positive")
    if units not in {"m", "mm", "cm", "in"}:
        raise ValueError("units must be one of m, mm, cm, in")
    selected = {**DEFAULT_PARAMETERS, **(parameters or {})}
    # Let the Python reference validate all user-facing parameter ranges/types.
    analytic_volume(selected)
    case_root = case_directory.expanduser().resolve()
    input_dir, results_dir = case_root / "input", case_root / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)

    stl = input_dir / "variable_section_pipe_cpp.stl"
    mesh = results_dir / "variable_section_pipe_cpp.msh"
    report_path = results_dir / "variable_section_pipe_cpp.route-report.json"
    for stale in (stl, stl.with_suffix(".geometry.json"),
                  input_dir / "region_manifest.json", mesh,
                  mesh.with_suffix(".geo"), mesh.with_suffix(".report.json"), report_path):
        stale.unlink(missing_ok=True)
    _clean_stl_family(stl)

    executable = (executable or discover_geometry_executable()).expanduser().resolve()
    if not executable.is_file():
        raise FileNotFoundError(executable)
    command = [str(executable), "variable-section-pipe", "--output", str(stl), "--units", units]
    for key, flag in (
        ("inlet_diameter", "--inlet-diameter"),
        ("outlet_diameter", "--outlet-diameter"),
        ("inlet_length", "--inlet-length"),
        ("diffuser_length", "--diffuser-length"),
        ("outlet_length", "--outlet-length"),
        ("inlet_divisions", "--inlet-divisions"),
        ("diffuser_divisions", "--diffuser-divisions"),
        ("outlet_divisions", "--outlet-divisions"),
        ("circumferential_divisions", "--circumferential-divisions"),
    ):
        command.extend((flag, str(selected[key])))
    _run(command, label="Native C++ Variable-Section Pipe generation")

    cpp_manifest_path = stl.with_suffix(".geometry.json")
    cpp_manifest = json.loads(cpp_manifest_path.read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory(prefix="variable-section-pipe-python-reference-",
                                     dir=input_dir) as temporary:
        reference_stl = Path(temporary) / "reference.stl"
        python_report = generate_python_reference(reference_stl, units=units, **selected)
        parity = _compare_with_python(cpp_manifest, python_report, selected)

    volume_report = generate_volume_mesh(
        stl, mesh, shutil.which(gmsh) or gmsh, mesh_size, mesh_size)
    if volume_report.get("validated") is not True:
        raise RuntimeError("C++ Variable-Section Pipe failed the shared volume-mesh contract")
    mesh_summary = _validate_mesh(mesh)
    report = {
        "schema": "oneflow.variable-section-pipe.cpp-route-validation",
        "version": 1,
        "route": "manual_stl",
        "implementation": "native_cpp_geometry_kernel",
        "geometry_executable": str(executable),
        "geometry_command": command,
        "case_directory": str(case_root),
        "units": units,
        "parameters": selected,
        "python_reference_parity": parity,
        "surface_stl_file": str(stl),
        "geometry_manifest": str(cpp_manifest_path),
        "region_manifest": str(input_dir / "region_manifest.json"),
        "volume_mesh_report": str(mesh.with_suffix(".report.json")),
        "mesh_file": str(mesh),
        "mesh_summary": mesh_summary,
        "validated": True,
    }
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"PASS: Native C++ Variable-Section Pipe route validated: {mesh}", flush=True)
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.15)
    parser.add_argument("--executable", type=Path)
    parser.add_argument("--units", default="m")
    for key, default in DEFAULT_PARAMETERS.items():
        parser.add_argument("--" + key.replace("_", "-"), type=int if "divisions" in key else float,
                            default=default)
    args = parser.parse_args()
    selected = {key: getattr(args, key) for key in DEFAULT_PARAMETERS}
    try:
        run_case(args.case_directory, gmsh=args.gmsh, mesh_size=args.mesh_size,
                 parameters=selected, units=args.units, executable=args.executable)
    except (OSError, RuntimeError, ValueError, KeyError, TypeError, ImportError) as error:
        parser.exit(2, f"Native C++ Variable-Section Pipe failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
