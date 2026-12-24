#!/usr/bin/env python3
"""Run a Square Duct T-junction route with the native OneFLOW Geometry CLI."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

# Configure the external cache before importing project modules.
_oneflow_previous_dont_write_bytecode = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    from oneflow_python_runtime import configure_python_runtime
    configure_python_runtime()
finally:
    sys.dont_write_bytecode = _oneflow_previous_dont_write_bytecode

from grid.stl_to_gmsh.pipe_tee_square_occ import (
    OPERATING_MODES, expected_physical_groups,
)
from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
from tools.verification.implementation_events import (
    ImplementationStageEvent, refresh_implementation_event_directory,
)
ROUTES = ("manual_stl", "occ_native", "occ_to_stl", "generic_planar_cut")


def _run(command: list[str], label: str, cwd: Path, timeout: float = 600.0) -> None:
    try:
        result = subprocess.run(
            command, cwd=cwd, check=True, capture_output=True, text=True,
            timeout=timeout,
        )
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        detail = getattr(error, "stderr", None) or getattr(error, "stdout", None) or str(error)
        raise RuntimeError(f"{label} failed: {str(detail)[-8000:]}") from error


def _validate_mesh(
    geometry_cli: Path,
    mesh: Path,
    mode: str,
    *,
    events_directory: Path | None = None,
    implementation_id: str | None = None,
) -> dict:
    report_path = mesh.with_suffix(".native-validation.json")
    command = [
        str(geometry_cli), "validate-square-tee",
        "--mesh", str(mesh), "--operating-mode", mode,
        "--output", str(report_path),
    ]

    def validate() -> dict:
        _run(
            command,
            "Native C++ Square Duct MSH and analytic boundary validation",
            ROOT,
        )
        if not report_path.is_file():
            raise RuntimeError("Native C++ Square Duct validator did not write its report.")
        report = json.loads(report_path.read_text(encoding="utf-8"))
        if report.get("status") != "PASS":
            raise RuntimeError("Native C++ Square Duct validator did not return PASS.")
        return report

    if events_directory is not None and implementation_id is not None:
        with ImplementationStageEvent(
            events_directory / "mesh_validation.events.jsonl",
            "mesh_validation", language="cpp",
            implementation_id=implementation_id,
            module="OneFLOW_Geometry_CLI",
        ):
            return validate()
    return validate()


def _cut_command(geometry_cli: Path, source: Path, output: Path,
                 mode: str, events_file: Path | None = None,
                 export_events_file: Path | None = None) -> list[str]:
    # Keep each port's physical-region identity nested with its plane.
    # Tolerance is omitted so the native C++ adapter derives it from the
    # measured source-STL edge/altitude scales.
    planes = [
        {
            "name": "main_left", "point": [-2.0, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0], "keep_positive": True,
        },
        {
            "name": "main_right", "point": [2.0, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0], "keep_positive": False,
        },
        {
            "name": "branch", "point": [0.0, 0.0, 2.5],
            "normal": [0.0, 0.0, 1.0], "keep_positive": False,
        },
    ]
    mapping = OPERATING_MODES[mode]
    request = {
        "schema": "oneflow.generic-multi-plane-cut-request",
        "version": 1,
        "planes": [
            {
                **plane,
                "boundary": {
                    "subregion_name": mapping[plane["name"]][1],
                    "parent_region": mapping[plane["name"]][0],
                },
            }
            for plane in planes
        ],
        "generate_caps": True,
    }
    output.mkdir(parents=True, exist_ok=True)
    request_path = output / "generic_plane_request.json"
    request_path.write_text(
        json.dumps(request, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    command = [
        str(geometry_cli), "cut-three",
        "--input", str(source), "--output-directory", str(output),
        "--request", str(request_path),
        "--stage-id", "surface_cut",
        "--operating-mode", mode, "--units", "m",
    ]
    if events_file is not None:
        command.extend(("--events", str(events_file)))
    if export_events_file is not None:
        command.extend(("--export-events", str(export_events_file)))
    return command


def run_case(
    case_directory: Path,
    *,
    gmsh: str,
    mesh_size: float = 0.75,
    operating_mode: str = "main_left_branch_inlets",
    route: str = "manual_stl",
    executable: Path | None = None,
) -> Path:
    if route not in ROUTES:
        raise ValueError(f"Unsupported native C++ Square Duct route: {route}")
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported operating mode: {operating_mode}")
    if not math.isfinite(mesh_size) or mesh_size <= 0.0:
        raise ValueError("mesh_size must be positive and finite")

    root = Path(case_directory).expanduser().resolve()
    if root == ROOT or ROOT in root.parents:
        raise ValueError("Generated T-junction assets must stay outside the source tree.")
    inputs, results, events = root / "input", root / "results", root / "events"
    inputs.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    refresh_implementation_event_directory(events)
    implementation_id = f"stl_to_gmsh.pipe_tee.square_duct.{route}"
    geometry_cli = (executable or discover_geometry_executable()).expanduser().resolve()
    if not geometry_cli.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI executable does not exist: {geometry_cli}")
    gmsh_executable = shutil.which(gmsh) or gmsh

    stl = inputs / "square_tee.stl"
    mesh = results / "square_tee.msh"
    surface_geo = inputs / "square_tee_occ.geo"
    surface_msh = inputs / "square_tee_occ_surface.msh"
    cut_directory = inputs / "generic_planar_cut"
    mesh.unlink(missing_ok=True)
    volume_report_path = mesh.with_suffix(".volume-mesh.report.json")
    volume_events_path = mesh.with_suffix(".volume-mesh.events.jsonl")
    volume_report_path.unlink(missing_ok=True)
    volume_events_path.unlink(missing_ok=True)

    if route == "manual_stl":
        with ImplementationStageEvent(
            events / "source_stl_generation.events.jsonl",
            "source_stl_generation", language="cpp",
            implementation_id=implementation_id,
            module="OneFLOW_Geometry_CLI",
        ):
            _run([
                str(geometry_cli), "square-tee-stl",
                "--output", str(stl), "--operating-mode", operating_mode,
            ], "Native C++ Manual STL generation", ROOT)
            if not stl.is_file() or stl.stat().st_size == 0:
                raise RuntimeError("Native C++ Manual STL producer did not create a non-empty STL.")
            if not (inputs / "region_manifest.json").is_file():
                raise RuntimeError("Native C++ Manual STL producer did not create region_manifest.json.")
        volume_surface = stl
    elif route == "occ_native":
        _run([
            str(geometry_cli), "square-tee-occ-geo",
            "--output", str(surface_geo), "--mesh-size", str(mesh_size),
            "--operating-mode", operating_mode,
        ], "Native C++ OCC geometry generation", ROOT)
        _run([
            str(geometry_cli), "mesh-volume",
            "--geo", str(surface_geo), "--msh", str(mesh),
            "--gmsh", gmsh_executable, "--msh-version", "4.1",
            "--working-directory", str(inputs),
            "--exact-physical-groups",
            *[argument for name in sorted(expected_physical_groups(operating_mode))
              for argument in ("--require-group", f"{name[1]}:{name[0]}")],
        ], "Native C++ OCC volume meshing and validation", ROOT)
        native_validation = _validate_mesh(geometry_cli, mesh, operating_mode)
        summary = dict(native_validation["mesh_summary"])
        summary["physical_groups"] = native_validation["physical_groups"]
        report = {
            "schema": "oneflow.square-pipe-tee-boundary-validation", "version": 1,
            "route": route, "geometry_source": route, "geometry_variant": "square_duct",
            "implementation": "native_cpp_geometry", "operating_mode": operating_mode,
            "mesh": str(mesh), "mesh_summary": summary, "boundary_geometry": native_validation,
        }
        mesh.with_suffix(".geometry-validation.json").write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        return mesh
    else:
        geometry_size = min(mesh_size, 0.25) if route == "occ_to_stl" else mesh_size
        _run([
            str(geometry_cli), "square-tee-occ-geo",
            "--output", str(surface_geo), "--mesh-size", str(geometry_size),
            "--operating-mode", operating_mode, "--preserve-ports", "true",
        ], "Native C++ OCC source geometry generation", ROOT)
        _run([
            gmsh_executable, str(surface_geo), "-2", "-format", "msh4",
            "-setnumber", "Mesh.MshFileVersion", "4.1",
            "-o", str(surface_msh),
        ], "Gmsh OCC source surface meshing", inputs)
        _run([
            str(geometry_cli), "square-tee-export",
            "--input", str(surface_msh), "--output", str(stl),
            "--operating-mode", operating_mode,
        ], "Native C++ OCC-to-STL region export", ROOT)
        volume_surface = stl
        if route == "generic_planar_cut":
            if cut_directory.exists():
                shutil.rmtree(cut_directory)
            _run(
                _cut_command(
                    geometry_cli, stl, cut_directory, operating_mode,
                    events / "surface_cut.events.jsonl",
                    events / "cut_surface_export.events.jsonl",
                ),
                "Native C++ blind-input three-plane cut with native plane/tolerance derivation",
                ROOT,
            )
            volume_surface = cut_directory / "closed_surface.stl"
            if not volume_surface.is_file():
                raise RuntimeError("Native C++ three-plane cutter did not create closed_surface.stl")

    manifest = volume_surface.parent / "region_manifest.json"
    if not manifest.is_file():
        raise RuntimeError(
            f"Native C++ {route} requires the STL region manifest produced by its C++ surface route: {manifest}"
        )
    volume_command = [
        str(geometry_cli), "mesh-stl-volume",
        "--stl", str(volume_surface),
        "--region-manifest", str(manifest),
        "--msh", str(mesh),
        "--gmsh", gmsh_executable,
        "--msh-version", "4.1",
        "--working-directory", str(volume_surface.parent),
        "--mesh-size-min", str(mesh_size),
        "--mesh-size-max", str(mesh_size),
        "--preserve-port-subregions",
    ]
    if route == "manual_stl":
        volume_command.extend([
            "--report", str(volume_report_path),
            "--events", str(volume_events_path),
            "--implementation-events",
            str(events / "volume_mesh_generation.events.jsonl"),
            "--implementation-id", implementation_id,
            "--stage-id", "volume_mesh_generation",
        ])
    _run(volume_command, f"Native C++ {route} STL volume meshing", ROOT)

    native_volume_report = None
    if route == "manual_stl":
        if not volume_report_path.is_file():
            raise RuntimeError("Native C++ Manual STL volume pipeline did not write its report.")
        native_volume_report = json.loads(volume_report_path.read_text(encoding="utf-8"))
        if (native_volume_report.get("validated") is not True
                or native_volume_report.get("status") != "success"):
            raise RuntimeError("Native C++ Manual STL volume pipeline did not validate.")

    native_validation = _validate_mesh(
        geometry_cli, mesh, operating_mode,
        events_directory=events if route == "manual_stl" else None,
        implementation_id=implementation_id if route == "manual_stl" else None,
    )
    summary = dict(native_validation["mesh_summary"])
    summary["physical_groups"] = native_validation["physical_groups"]
    validation = {
        "schema": "oneflow.square-pipe-tee-boundary-validation", "version": 1,
        "route": route, "geometry_source": route, "geometry_variant": "square_duct",
        "implementation": "native_cpp_geometry", "operating_mode": operating_mode,
        "mesh": str(mesh), "mesh_summary": summary, "boundary_geometry": native_validation,
        "validated": True,
        "native_volume_mesh_report": native_volume_report,
    }
    mesh.with_suffix(".geometry-validation.json").write_text(
        json.dumps(validation, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.75)
    parser.add_argument("--operating-mode", choices=tuple(OPERATING_MODES),
                        default="main_left_branch_inlets")
    parser.add_argument("--route", "--geometry", dest="route", choices=ROUTES, required=True)
    parser.add_argument("--executable", type=Path)
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory, gmsh=args.gmsh, mesh_size=args.mesh_size,
            operating_mode=args.operating_mode, route=args.route,
            executable=args.executable,
        )
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError,
            subprocess.TimeoutExpired) as error:
        parser.exit(2, f"Native C++ Square Duct Case failed: {error}\n")
    print(f"PASS: native C++ Square Duct {args.route} generated {mesh}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
