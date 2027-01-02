#!/usr/bin/env python3
"""Run the prebuilt native C++ straight-rectangular-diffuser geometry backend."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
CASE = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
from tools.oneflow_gui.executable_discovery import discover_geometry_executable as _discover_geometry_executable
from tools.verification.implementation_events import (
    ImplementationStageEvent,
    refresh_implementation_event_directory,
)
CONFIG = CASE / "geometry/configs/generic.json"
EXPECTED_GROUPS = {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")}


def discover_geometry_executable() -> Path:
    """Use the shared executable discovery contract."""
    return _discover_geometry_executable(ROOT)


def _run(command: list[str], *, label: str) -> subprocess.CompletedProcess:
    try:
        return subprocess.run(command, cwd=ROOT, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as error:
        detail = error.stderr or error.stdout or str(error)
        raise RuntimeError(f"{label} failed: {detail[-5000:]}") from error


def _validate_mesh(mesh: Path) -> dict:
    from grid.stl_to_gmsh.converter import inspect_msh4

    if not mesh.is_file() or mesh.stat().st_size == 0:
        raise RuntimeError(f"Mesh was not created: {mesh}")
    summary = inspect_msh4(mesh)
    actual = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
    if actual != EXPECTED_GROUPS:
        raise RuntimeError(f"Invalid Physical Groups: {sorted(actual)}")
    counts = {
        (item["dimension"], item["name"]): item.get("element_count", 0)
        for item in summary["physical_groups"]
    }
    empty = sorted(f"{dim}:{name}" for dim, name in EXPECTED_GROUPS
                   if counts.get((dim, name), 0) <= 0)
    if empty:
        raise RuntimeError(f"Empty Physical Groups: {empty}")
    if summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
        raise RuntimeError(f"Mesh has no tetrahedra or boundary triangles: {summary}")
    return summary


def _clean(paths: list[Path]) -> None:
    for path in paths:
        if path.is_dir():
            shutil.rmtree(path)
        else:
            path.unlink(missing_ok=True)


def _clean_stl_family(stl: Path) -> None:
    for artifact in stl.parent.glob(f"{stl.stem}.*.stl"):
        artifact.unlink(missing_ok=True)


def _write_runtime_config(config: dict, input_directory: Path, mesh_size: float) -> Path:
    """Persist the selected meshing size without mutating the source geometry config."""
    runtime_config = input_directory / "rectangular_diffuser_runtime.json"
    runtime_data = dict(config)
    discretization = dict(runtime_data.get("discretization", {}))
    discretization["mesh_size"] = float(mesh_size)
    runtime_data["discretization"] = discretization
    runtime_config.write_text(
        json.dumps(runtime_data, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    return runtime_config


def _run_cpp_occ_native_case(
    case_directory: Path,
    *,
    gmsh: str,
    config_path: Path,
    mesh_size: float | None,
    executable: Path | None,
) -> Path:
    """Dispatch the OCC Native CPP workflow; all validation and stages live in C++."""
    case_directory = case_directory.expanduser().resolve()
    geometry_cli = (executable or discover_geometry_executable()).expanduser().resolve()
    command = [
        str(geometry_cli),
        "rectangular-diffuser-occ-native-case",
        "--case-directory", str(case_directory),
        "--config", str(config_path.expanduser().resolve()),
        "--gmsh", str(gmsh),
    ]
    if mesh_size is not None:
        command.extend(["--mesh-size", str(mesh_size)])
    completed = subprocess.run(command, cwd=ROOT, check=False)
    if completed.returncode != 0:
        raise RuntimeError(
            "Native C++ OCC Native route failed "
            f"(OneFLOW_Geometry_CLI exit code {completed.returncode})."
        )
    return case_directory / "results" / "rectangular_straight_diffuser.msh"


def run_case(case_directory: Path, *, route: str, gmsh: str,
             config_path: Path = CONFIG, mesh_size: float | None = None,
             executable: Path | None = None,
             native_cpp_volume_mesh: bool = False,
             implementation_mode: str | None = None) -> Path:
    routes = {"manual_stl", "occ_native", "occ_to_stl", "generic_planar_cut"}
    if route not in routes:
        raise ValueError(f"Unsupported C++ route {route!r}; expected one of {sorted(routes)}")
    # OCC Native is a fully native pipeline: Python is only the process
    # dispatcher. Configuration preflight, geometry, volume meshing, MSH 4.1
    # parsing and physical-group validation are performed and logged by C++.
    if route == "occ_native" and native_cpp_volume_mesh:
        return _run_cpp_occ_native_case(
            case_directory,
            gmsh=gmsh,
            config_path=config_path,
            mesh_size=mesh_size,
            executable=executable,
        )
    if not gmsh:
        raise ValueError("Gmsh executable is required")
    case_directory = case_directory.expanduser().resolve()
    # Establish the event sink before any fallible configuration or executable
    # discovery work, so a failed CPP invocation still leaves a truthful log.
    workspace = case_directory
    events_directory = refresh_implementation_event_directory(workspace / "events")
    effective_mode = implementation_mode or (
        "CPP" if native_cpp_volume_mesh else "HYBRID"
    )
    implementation_id = (
        f"stl_to_gmsh.variable_section_duct.rectangular_straight_diffuser."
        f"{route}.{effective_mode.lower()}"
    )

    def record_stage(
        stage_id: str, language: str, module: str, role: str = "core"
    ):
        return ImplementationStageEvent(
            events_directory / f"{stage_id}.events.jsonl",
            stage_id,
            language=language,
            implementation_id=implementation_id,
            module=module,
            mode=effective_mode,
            role=role,
        )

    input_dir, results_dir = workspace / "input", workspace / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    config_path = config_path.expanduser().resolve()
    with record_stage("implementation_preflight", "python", "rectangular_diffuser.cpp_runner", role="orchestration"):
        if not config_path.is_file():
            raise FileNotFoundError(config_path)
        config = json.loads(config_path.read_text(encoding="utf-8"))
        configured_mesh_size = config.get("discretization", {}).get("mesh_size", 0.005)
        effective_mesh_size = configured_mesh_size if mesh_size is None else mesh_size
        if (isinstance(effective_mesh_size, bool) or
                not isinstance(effective_mesh_size, (int, float)) or
                not math.isfinite(effective_mesh_size) or effective_mesh_size <= 0):
            raise ValueError("mesh_size must be finite and positive")
        runtime_config = _write_runtime_config(config, input_dir, float(effective_mesh_size))
        executable = (executable or discover_geometry_executable()).expanduser().resolve()
        if not executable.is_file():
            raise FileNotFoundError(executable)

    mesh = results_dir / "rectangular_straight_diffuser.msh"
    report_path = results_dir / "rectangular_straight_diffuser.cpp-route-report.json"
    artifacts: dict[str, str] = {}
    command_records: dict[str, list[str]] = {}
    native_summary: dict | None = None
    _clean([mesh, report_path, mesh.with_suffix(".geo"), mesh.with_suffix(".report.json")])

    if route == "manual_stl":
        stl = input_dir / "rectangular_straight_diffuser_manual.stl"
        _clean([stl, stl.with_suffix(".geometry.json"),
                input_dir / "region_manifest.json", input_dir / "surface_patch_manifest.json"])
        _clean_stl_family(stl)
        command = [str(executable), "rectangular-diffuser",
                   "--config", str(config_path), "--output", str(stl)]
        if native_cpp_volume_mesh:
            with record_stage(
                "source_stl_generation", "cpp", "OneFLOW_Geometry_CLI"
            ):
                _run(command, label="C++ Manual STL geometry generation")
            from grid.stl_to_gmsh.native_cpp_stl_volume_mesh import (
                run_native_cpp_stl_volume_mesh,
            )

            native_report, native_summary = run_native_cpp_stl_volume_mesh(
                executable, stl, input_dir / "region_manifest.json", mesh, gmsh,
                float(effective_mesh_size),
                events_directory=events_directory,
                implementation_id=(
                    "stl_to_gmsh.variable_section_duct."
                    "rectangular_straight_diffuser.manual_stl"
                ),
                working_directory=workspace,
            )
            artifacts["native_volume_mesh_report"] = str(
                mesh.with_suffix(".volume-mesh.report.json")
            )
            artifacts["native_volume_mesh_status"] = native_report["status"]
        else:
            with record_stage(
                "source_stl_generation", "cpp", "OneFLOW_Geometry_CLI"
            ):
                _run(command, label="C++ Manual STL geometry generation")
            from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
            with record_stage(
                "volume_mesh_generation", "python",
                "grid.stl_to_gmsh.generate_volume_mesh",
            ):
                volume_report = generate_volume_mesh(
                    stl, mesh, gmsh, float(effective_mesh_size), float(effective_mesh_size)
                )
            if volume_report.get("validated") is not True:
                raise RuntimeError("Manual STL route failed the shared volume-mesh contract")
        artifacts["source_stl"] = str(stl)
        command_records["geometry"] = command

    elif route == "occ_native":
        geo = input_dir / "rectangular_straight_diffuser_occ_native.geo"
        command = [str(executable), "rectangular-diffuser-occ-geo",
                   "--config", str(runtime_config), "--output", str(geo)]
        with record_stage(
            "occ_geometry_generation", "cpp", "OneFLOW_Geometry_CLI"
        ):
            _run(command, label="C++ OCC Native GEO generation")
        artifacts["geometry_file"] = str(geo)
        command_records["geometry"] = command
        if native_cpp_volume_mesh:
            native_report_path = results_dir / "rectangular_straight_diffuser.volume-mesh.report.json"
            native_events_path = events_directory / "volume_mesh.events.jsonl"
            for stale in (native_report_path, native_events_path):
                stale.unlink(missing_ok=True)
            mesh_volume_command = [
                str(executable), "mesh-volume",
                "--geo", str(geo),
                "--msh", str(mesh),
                "--gmsh", gmsh,
                "--msh-version", "4.1",
                "--working-directory", str(workspace),
                "--report", str(native_report_path),
                "--events", str(native_events_path),
                "--implementation-id", implementation_id,
                "--stage-id", "volume_mesh_generation",
                "--exact-physical-groups",
                "--require-group", "wall:2",
                "--require-group", "inflow:2",
                "--require-group", "outflow:2",
                "--require-group", "fluid_domain:3",
            ]
            _run(mesh_volume_command, label="Native C++ OCC volume meshing and validation")
            native_report = json.loads(native_report_path.read_text(encoding="utf-8"))
            if native_report.get("validated") is not True or native_report.get("status") != "success":
                raise RuntimeError("Native C++ OCC volume pipeline did not validate")
            metrics = native_report["mesh_metrics"]
            native_summary = {
                "format_version": metrics.get("format_version"),
                "node_count": metrics.get("node_count", 0),
                "element_count": metrics.get("element_count", 0),
                "tetrahedron_elements": metrics.get("tetra_4_geometry", {}).get("count", 0),
                "physical_group_count": metrics.get("physical_group_count", 0),
                "physical_groups": native_report.get("physical_groups", []),
                "element_type_counts": metrics.get("element_type_counts", {}),
                "validated": True,
            }
            if native_summary["tetrahedron_elements"] <= 0:
                raise RuntimeError("Native C++ OCC volume pipeline produced no tetrahedra")
            artifacts.update(
                native_volume_mesh_report=str(native_report_path),
                native_volume_mesh_events=str(native_events_path),
                native_volume_mesh_status=native_report["status"],
            )
            command_records["volume_mesh"] = mesh_volume_command
        else:
            gmsh_command = [gmsh, str(geo), "-3", "-format", "msh4", "-o", str(mesh)]
            with record_stage("volume_mesh_generation", "python", "gmsh"):
                _run(gmsh_command, label="Gmsh OCC Native volume meshing")
            command_records["gmsh"] = gmsh_command

    elif route == "occ_to_stl":
        geo = input_dir / "rectangular_straight_diffuser_occ_to_stl.geo"
        surface_mesh = input_dir / "rectangular_straight_diffuser_occ_surface.msh"
        stl = input_dir / "rectangular_straight_diffuser_occ.stl"
        _clean([surface_mesh, stl, stl.with_suffix(".geometry.json"),
                input_dir / "region_manifest.json"])
        _clean_stl_family(stl)
        command = [str(executable), "rectangular-diffuser-occ-geo",
                   "--config", str(runtime_config), "--output", str(geo)]
        with record_stage(
            "occ_geometry_generation", "cpp", "OneFLOW_Geometry_CLI"
        ):
            _run(command, label="C++ OCC-to-STL geometry generation")
        gmsh_command = [gmsh, str(geo), "-2", "-format", "msh4", "-o", str(surface_mesh)]
        with record_stage("surface_mesh_generation", "cpp", "Gmsh"):
            _run(gmsh_command, label="Native Gmsh OCC surface meshing")

        if native_cpp_volume_mesh:
            export_command = [
                str(executable), "export-named-surface-msh",
                "--mesh", str(surface_mesh), "--output", str(stl),
                "--msh-version", "4.1",
                "--map-group", "wall=wall",
                "--map-group", "inflow=inflow",
                "--map-group", "outflow=outflow",
                "--implementation-events",
                str(events_directory / "surface_stl_export.events.jsonl"),
                "--implementation-id", implementation_id,
                "--stage-id", "surface_stl_export",
            ]
            _run(export_command, label="Native C++ named OCC surface STL export")
            from grid.stl_to_gmsh.native_cpp_stl_volume_mesh import (
                run_native_cpp_stl_volume_mesh,
            )
            native_report, native_summary = run_native_cpp_stl_volume_mesh(
                executable, stl, input_dir / "region_manifest.json", mesh, gmsh,
                float(effective_mesh_size),
                events_directory=events_directory,
                implementation_id=implementation_id,
                working_directory=workspace,
            )
            artifacts.update(
                native_volume_mesh_report=str(mesh.with_suffix(".volume-mesh.report.json")),
                native_volume_mesh_status=native_report["status"],
                surface_region_manifest=str(input_dir / "region_manifest.json"),
            )
            command_records["surface_export"] = export_command
        else:
            geometry_dir = CASE / "geometry/python"
            sys.path.insert(0, str(geometry_dir))
            from occ_surface_export import export_msh4_surface
            with record_stage(
                "surface_stl_export", "python", "grid.stl_to_gmsh.surface_mesh_export"
            ):
                export_report = export_msh4_surface(
                    surface_mesh, stl,
                    asset_id=f"geometry.variable_section_duct.{config['id']}",
                    geometry_name="straight_rectangular_diffuser",
                    configuration_sha256=hashlib.sha256(config_path.read_bytes()).hexdigest(),
                )
            from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
            with record_stage(
                "volume_mesh_generation", "python",
                "grid.stl_to_gmsh.generate_volume_mesh",
            ):
                volume_report = generate_volume_mesh(
                    stl, mesh, gmsh, float(effective_mesh_size), float(effective_mesh_size)
                )
            if volume_report.get("validated") is not True:
                raise RuntimeError("Hybrid OCC-to-STL route failed the shared volume-mesh contract")
            artifacts["surface_export"] = export_report
        artifacts.update(geometry_file=str(geo), surface_mesh=str(surface_mesh),
                         surface_stl=str(stl))
        command_records.update(geometry=command, surface_gmsh=gmsh_command)

    else:  # generic_planar_cut: C++ source generator + shared C++ blind-input cutter
        # Keep this intermediate path short for Windows runners that may
        # still enforce the legacy MAX_PATH limit. The C++ writer emits
        # sibling patch files whose names are derived from the STL stem.
        source_dir = input_dir / "source"
        cut_dir = input_dir / "generic_planar_cut"
        _clean([source_dir, cut_dir])
        source_dir.mkdir(parents=True, exist_ok=True)
        cut_dir.mkdir(parents=True, exist_ok=True)
        source_stl = source_dir / "source.stl"
        source_command = [str(executable), "rectangular-diffuser",
                          "--config", str(config_path), "--output", str(source_stl)]
        with record_stage(
            "source_stl_generation", "cpp", "OneFLOW_Geometry_CLI"
        ):
            _run(source_command, label="C++ untrimmed source STL generation")

        cut_command = [
            str(executable), "cut", "--input", str(source_stl),
            "--output-directory", str(cut_dir),
        ]
        if native_cpp_volume_mesh:
            # The CPP route derives the terminal planes from the configuration
            # inside the native C++ cutter; no Python geometry helper is used.
            cut_command.extend(["--config", str(config_path)])
        else:
            # Preserve the independent Hybrid adapter's existing Python
            # configuration path while the actual cutter remains native C++.
            geometry_dir = CASE / "geometry/python"
            sys.path.insert(0, str(geometry_dir))
            from cut_planes import build_cut_planes
            with record_stage(
                "cut_plane_configuration", "python",
                "rectangular_diffuser.cut_planes.build_cut_planes",
            ):
                planes = build_cut_planes(config)
            cut_command.extend([
                "--inlet-point", *(str(value) for value in planes["inlet"]["point"]),
                "--inlet-normal", *(str(value) for value in planes["inlet"]["normal"]),
                "--outlet-point", *(str(value) for value in planes["outlet"]["point"]),
                "--outlet-normal", *(str(value) for value in planes["outlet"]["normal"]),
                "--inlet-keep", "positive" if planes["inlet"]["keep_positive"] else "negative",
                "--outlet-keep", "positive" if planes["outlet"]["keep_positive"] else "negative",
                "--units", str(config.get("units", "m")),
            ])
        cut_command.extend([
            "--events", str(events_directory / "surface_cut.events.jsonl"),
            "--implementation-id", implementation_id,
            "--stage-id", "surface_cut",
        ])
        _run(cut_command, label="Shared C++ Generic Planar Cut")
        cut_stl = cut_dir / "closed_surface.stl"
        region_manifest = cut_dir / "region_manifest.json"
        surface_validation_report = cut_dir / "surface_validation.report.json"
        surface_validation_command = [
            str(executable), "inspect-stl",
            "--input", str(cut_stl),
            "--output", str(surface_validation_report),
            "--events", str(events_directory / "surface_validation.events.jsonl"),
            "--implementation-id", implementation_id,
            "--stage-id", "surface_validation",
            "--require-closed", "true",
        ]
        _run(surface_validation_command, label="Native C++ Generic Planar Cut surface validation")
        if native_cpp_volume_mesh:
            from grid.stl_to_gmsh.native_cpp_stl_volume_mesh import (
                run_native_cpp_stl_volume_mesh,
            )
            native_report, native_summary = run_native_cpp_stl_volume_mesh(
                executable, cut_stl, region_manifest, mesh, gmsh,
                float(effective_mesh_size),
                events_directory=events_directory,
                implementation_id=implementation_id,
                working_directory=workspace,
            )
            artifacts.update(
                native_volume_mesh_report=str(mesh.with_suffix(".volume-mesh.report.json")),
                native_volume_mesh_status=native_report["status"],
            )
        else:
            from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
            with record_stage(
                "volume_mesh_generation", "python",
                "grid.stl_to_gmsh.generate_volume_mesh",
            ):
                volume_report = generate_volume_mesh(
                    cut_stl, mesh, gmsh, float(effective_mesh_size), float(effective_mesh_size),
                    gmsh_num_threads=1, gmsh_algorithm_3d=4,
                    gmsh_random_factor_3d=0.0, gmsh_random_seed=1,
                )
            if volume_report.get("validated") is not True:
                raise RuntimeError("Hybrid Generic Planar Cut route failed the shared volume-mesh contract")
        artifacts.update(source_stl=str(source_stl), cut_surface_stl=str(cut_stl),
                         cut_report=str(cut_dir / "cut_report.json"),
                         surface_validation_report=str(surface_validation_report),
                         region_manifest=str(region_manifest))
        command_records.update(
            source_geometry=source_command,
            cutter=cut_command,
            surface_validation=surface_validation_command,
        )

    if native_cpp_volume_mesh and route in {"manual_stl", "occ_native", "occ_to_stl", "generic_planar_cut"}:
        if native_summary is None or native_summary.get("validated") is not True:
            raise RuntimeError(f"Native C++ {route} route has no validated native mesh summary")
        summary = native_summary
    else:
        summary = _validate_mesh(mesh)
    report = {
        "schema": "oneflow.straight-rectangular-diffuser.cpp-route-validation",
        "version": 1,
        "route": route,
        "implementation_mode": effective_mode,
        "implementation": (
            "native_cpp_occ_geometry_and_native_cpp_volume_pipeline"
            if native_cpp_volume_mesh and route == "occ_native"
            else "native_cpp_occ_surface_export_and_native_cpp_stl_volume_pipeline"
            if native_cpp_volume_mesh and route == "occ_to_stl"
            else "native_cpp_geometry_cut_and_native_cpp_stl_volume_pipeline"
            if native_cpp_volume_mesh and route == "generic_planar_cut"
            else "native_cpp_geometry_and_native_cpp_stl_volume_pipeline"
            if native_cpp_volume_mesh
            else "hybrid_cpp_geometry_and_python_volume_pipeline"
            if effective_mode == "HYBRID"
            else "cpp_geometry_and_python_volume_pipeline"
        ),
        "geometry_executable": str(executable),
        "case_directory": str(case_directory),
        "configuration_file": str(config_path),
        "configuration_id": config.get("id"),
        "configuration_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest(),
        "runtime_configuration_file": str(runtime_config),
        "runtime_configuration_sha256": hashlib.sha256(runtime_config.read_bytes()).hexdigest(),
        "mesh_size": float(effective_mesh_size),
        "commands": command_records,
        "artifacts": artifacts,
        "mesh_file": str(mesh),
        "mesh_summary": summary,
        "validated": True,
    }
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return mesh


def main(route: str | None = None, *, native_cpp_volume_mesh: bool = False,
         implementation_mode: str | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--route", choices=("manual_stl", "occ_native", "occ_to_stl", "generic_planar_cut"),
                        default=route or "manual_stl")
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--config", type=Path, default=CONFIG)
    parser.add_argument("--mesh-size", type=float)
    parser.add_argument("--executable", type=Path)
    parser.add_argument(
        "--implementation-mode", choices=("HYBRID", "CPP"),
        default=implementation_mode,
    )
    parser.add_argument(
        "--native-cpp-volume-mesh", action="store_true",
        default=native_cpp_volume_mesh,
    )
    args = parser.parse_args()
    try:
        mesh = run_case(args.case_directory, route=args.route, gmsh=args.gmsh,
                        config_path=args.config, mesh_size=args.mesh_size,
                        executable=args.executable,
                        native_cpp_volume_mesh=args.native_cpp_volume_mesh,
                        implementation_mode=args.implementation_mode)
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError,
            KeyError, TypeError, ImportError) as error:
        parser.exit(2, f"Native C++ Straight Rectangular Diffuser failed: {error}\n")
    print(f"PASS: Native C++ Straight Rectangular Diffuser ({args.route}): {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
