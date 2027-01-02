#!/usr/bin/env python3
"""Run all native C++ Variable-Section Pipe geometry routes with one prebuilt CLI."""
from __future__ import annotations

import argparse
import importlib.util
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

# Configure the external cache before loading sibling modules dynamically.
_previous_dont_write_bytecode = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    from oneflow_python_runtime import configure_python_runtime
    configure_python_runtime()
finally:
    sys.dont_write_bytecode = _previous_dont_write_bytecode
CASE = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/straight_circular_diffuser"
GEOMETRY = CASE / "geometry/python"

def _load_geometry_module(module_name: str, filename: str):
    spec = importlib.util.spec_from_file_location(module_name, GEOMETRY / filename)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load straight circular diffuser geometry module: {filename}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_geometry_module = _load_geometry_module(
    "oneflow_straight_circular_diffuser_generator", "generate_diffuser.py"
)
DEFAULT_PARAMETERS = _geometry_module.DEFAULT_PARAMETERS
analytic_volume = _geometry_module.analytic_volume
generate_python_reference = _geometry_module.generate
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from grid.stl_to_gmsh.native_cpp_stl_volume_mesh import run_native_cpp_stl_volume_mesh
from tools.oneflow_gui.executable_discovery import discover_geometry_executable as _discover_geometry_executable
from tools.verification.implementation_events import (
    ImplementationStageEvent, refresh_implementation_event_directory,
)

EXPECTED_GROUPS = {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")}
ROUTES = ("manual_stl", "occ_native", "occ_to_stl", "generic_planar_cut")


def discover_geometry_executable() -> Path:
    """Use the shared executable discovery contract."""
    return _discover_geometry_executable(ROOT)


def _run(command: list[str], *, label: str) -> subprocess.CompletedProcess:
    try:
        return subprocess.run(command, cwd=ROOT, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as error:
        detail = error.stderr or error.stdout or str(error)
        raise RuntimeError(f"{label} failed: {detail[-5000:]}") from error


def _clean(paths: list[Path]) -> None:
    for path in paths:
        if path.is_dir():
            shutil.rmtree(path)
        else:
            path.unlink(missing_ok=True)


def _clean_stl_family(stl: Path) -> None:
    for artifact in stl.parent.glob(f"{stl.stem}.*.stl"):
        artifact.unlink(missing_ok=True)


def _validate_mesh(mesh: Path) -> dict:
    if not mesh.is_file() or mesh.stat().st_size == 0:
        raise RuntimeError(f"Mesh was not created: {mesh}")
    summary = inspect_msh4(mesh)
    actual = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
    if actual != EXPECTED_GROUPS:
        raise RuntimeError(f"Invalid Physical Groups: {sorted(actual)}")
    counts = {(item["dimension"], item["name"]): item.get("element_count", 0)
              for item in summary["physical_groups"]}
    empty = sorted(f"{dim}:{name}" for dim, name in EXPECTED_GROUPS
                   if counts.get((dim, name), 0) <= 0)
    if empty:
        raise RuntimeError(f"Empty Physical Groups: {empty}")
    if summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
        raise RuntimeError(f"Mesh has no tetrahedra or boundary triangles: {summary}")
    return summary


def _geometry_arguments(parameters: dict) -> list[str]:
    arguments: list[str] = []
    for key in DEFAULT_PARAMETERS:
        arguments.extend(("--" + key.replace("_", "-"), str(parameters[key])))
    return arguments


def _compare_manual_cpp_with_python(manifest: dict, python_report: dict, parameters: dict) -> dict:
    cpp_surface, python_surface = manifest["surface"], python_report["surface"]
    expected = analytic_volume(parameters)
    if not math.isclose(cpp_surface["analytic_volume"], expected, rel_tol=1e-12):
        raise RuntimeError("C++ analytic volume differs from Python reference")
    cpp_counts, python_counts = manifest["region_triangle_counts"], python_report["region_triangle_counts"]
    if set(cpp_counts) != set(python_counts) or cpp_counts["wall"] != python_counts["wall"]:
        raise RuntimeError("C++ and Python wall or boundary-region tessellations differ")
    circum = parameters["circumferential_divisions"]
    if (cpp_counts["inflow"], cpp_counts["outflow"]) != (circum, circum):
        raise RuntimeError("Unexpected C++ centroid-fan cap triangulation")
    if (python_counts["inflow"], python_counts["outflow"]) != (circum - 2, circum - 2):
        raise RuntimeError("Unexpected Python polygon cap triangulation")
    if cpp_surface["triangle_count"] - python_surface["triangle_count"] != 4:
        raise RuntimeError("Unexpected total cap triangulation difference")
    if not math.isclose(cpp_surface["signed_volume"], python_surface["signed_volume"],
                        rel_tol=1e-8, abs_tol=1e-12):
        raise RuntimeError("C++ and Python signed volumes differ")
    if max(cpp_surface["relative_volume_error"], python_surface["relative_volume_error"]) > 0.01:
        raise RuntimeError("C++ or Python surface volume differs from analytic volume by more than 1%")
    return {
        "matched": True, "analytic_volume": expected,
        "cpp_signed_volume": cpp_surface["signed_volume"],
        "python_signed_volume": python_surface["signed_volume"],
        "cpp_region_triangle_counts": cpp_counts,
        "python_region_triangle_counts": python_counts,
        "cap_triangulation_difference": "C++ centroid fan N; Python polygon triangulation N-2 per end",
    }


def run_case(case_directory: Path, *, route: str = "manual_stl", gmsh: str, mesh_size: float = 0.15,
             parameters: dict | None = None, units: str = "m",
             executable: Path | None = None,
             native_cpp_volume_mesh: bool = False,
             implementation_mode: str | None = None) -> Path:
    if route not in ROUTES:
        raise ValueError(f"Unsupported route {route!r}; expected one of {ROUTES}")
    if not gmsh:
        raise ValueError("Gmsh executable is required")
    if not math.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("mesh_size must be finite and positive")
    if units not in {"m", "mm", "cm", "in"}:
        raise ValueError("units must be one of m, mm, cm, in")
    selected = {**DEFAULT_PARAMETERS, **(parameters or {})}
    workspace = case_directory.expanduser().resolve()
    input_dir, results_dir = workspace / "input", workspace / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    events_dir = refresh_implementation_event_directory(workspace / "events")
    effective_mode = implementation_mode or (
        "CPP" if native_cpp_volume_mesh else "HYBRID"
    )
    implementation_id = (
        f"stl_to_gmsh.variable_section_diffuser.{route}.{effective_mode.lower()}"
    )

    def record_stage(
        stage_id: str, language: str, module: str, role: str = "core"
    ):
        return ImplementationStageEvent(
            events_dir / f"{stage_id}.events.jsonl",
            stage_id,
            language=language,
            implementation_id=implementation_id,
            module=module,
            mode=effective_mode,
            role=role,
        )

    with record_stage(
        "implementation_preflight", "python",
        "variable_section_diffuser.cpp_runner", role="orchestration",
    ):
        executable = (executable or discover_geometry_executable()).expanduser().resolve()
        if not executable.is_file():
            raise FileNotFoundError(executable)
    if effective_mode != "CPP" and not native_cpp_volume_mesh:
        with record_stage(
            "python_geometry_reference_validation", "python",
            "variable_section_diffuser.geometry.build_stations",
        ):
            build_stations = _geometry_module.build_stations
            build_stations(**selected)
            analytic_volume(selected)
    gmsh_executable = shutil.which(gmsh) or gmsh

    mesh = results_dir / "diffuser.msh"
    report_path = results_dir / "diffuser.route-report.json"
    _clean([mesh, mesh.with_suffix(".geo"), mesh.with_suffix(".report.json"), report_path])
    artifacts: dict[str, str] = {}
    commands: dict[str, list[str]] = {}
    parity: dict | None = None
    cut_contract_evidence: dict | None = None
    volume_report: dict | None = None
    native_summary: dict | None = None

    if route == "manual_stl":
        stl = input_dir / "diffuser_manual_cpp.stl"
        _clean([stl, stl.with_suffix(".geometry.json"), input_dir / "region_manifest.json"])
        _clean_stl_family(stl)
        command = [str(executable), "variable-section-pipe", "--output", str(stl),
                   "--units", units, *_geometry_arguments(selected)]
        with record_stage(
            "source_stl_generation", "cpp", "OneFLOW_Geometry_CLI"
        ):
            _run(command, label="C++ Manual STL geometry generation")
        cpp_manifest = json.loads(stl.with_suffix(".geometry.json").read_text(encoding="utf-8"))
        if not native_cpp_volume_mesh:
            with tempfile.TemporaryDirectory(
                prefix="variable-section-pipe-python-reference-", dir=input_dir
            ) as temporary:
                reference = Path(temporary) / "reference.stl"
                python_report = generate_python_reference(reference, units=units, **selected)
                parity = _compare_manual_cpp_with_python(cpp_manifest, python_report, selected)
        if native_cpp_volume_mesh:
            volume_report, native_summary = run_native_cpp_stl_volume_mesh(
                executable, stl, input_dir / "region_manifest.json", mesh,
                gmsh_executable, mesh_size, events_directory=events_dir,
                implementation_id=implementation_id,
                working_directory=workspace, timeout_seconds=120.0,
            )
            artifacts.update(
                native_volume_mesh_report=str(mesh.with_suffix(".volume-mesh.report.json")),
                native_volume_mesh_status=volume_report["status"],
            )
        else:
            with record_stage(
                "volume_mesh_generation", "python", "grid.stl_to_gmsh.generate_volume_mesh"
            ):
                volume_report = generate_volume_mesh(
                    stl, mesh, gmsh_executable, mesh_size, mesh_size
                )
            if volume_report.get("validated") is not True:
                raise RuntimeError("C++ Manual STL failed the shared volume-mesh contract")
        artifacts.update(source_stl=str(stl), geometry_manifest=str(stl.with_suffix(".geometry.json")))
        commands["geometry"] = command

    elif route in {"occ_native", "occ_to_stl"}:
        geo = input_dir / f"diffuser_{route}.geo"
        msh_version = "4.1"
        command = [str(executable), "variable-section-pipe-occ-geo",
                   "--output", str(geo), "--mesh-size", str(mesh_size),
                   "--msh-version", msh_version, *_geometry_arguments(selected)]
        with record_stage(
            "occ_geometry_generation", "cpp", "OneFLOW_Geometry_CLI"
        ):
            _run(command, label=f"C++ {route} OCC GEO generation")
        mesh_format = "msh4"
        surface_mesh = input_dir / "diffuser_occ_surface.msh"
        if route == "occ_to_stl":
            stl = input_dir / "diffuser_occ.stl"
            _clean([surface_mesh, stl, stl.with_suffix(".geometry.json"),
                    input_dir / "region_manifest.json"])
            _clean_stl_family(stl)
        gmsh_command = [gmsh_executable, str(geo),
                        "-3" if route == "occ_native" else "-2",
                        "-format", mesh_format, "-o",
                        str(mesh if route == "occ_native" else surface_mesh)]
        with record_stage(
            "volume_mesh_generation" if route == "occ_native" else "surface_mesh_generation",
            "cpp", "gmsh",
        ):
            _run(gmsh_command, label=f"Gmsh {route} meshing")
        artifacts["geometry_file"] = str(geo)
        commands.update(geometry=command, gmsh=gmsh_command)
        if route == "occ_native":
            artifacts["mesh_file"] = str(mesh)
        else:
            stl = input_dir / "diffuser_occ.stl"
            if native_cpp_volume_mesh:
                export_command = [
                    str(executable), "export-named-surface-msh",
                    "--mesh", str(surface_mesh),
                    "--output", str(stl),
                    "--msh-version", "4.1",
                    "--map-group", "wall=wall",
                    "--map-group", "inflow=inflow",
                    "--map-group", "outflow=outflow",
                    "--implementation-events", str(events_dir / "surface_stl_export.events.jsonl"),
                    "--implementation-id", implementation_id,
                    "--stage-id", "surface_stl_export",
                ]
                _run(export_command, label="Native C++ OCC surface STL export")
                volume_report, native_summary = run_native_cpp_stl_volume_mesh(
                    executable, stl, input_dir / "region_manifest.json", mesh,
                    gmsh_executable, mesh_size, events_directory=events_dir,
                    implementation_id=implementation_id,
                    working_directory=workspace, timeout_seconds=120.0,
                )
                artifacts.update(
                    native_volume_mesh_report=str(mesh.with_suffix(".volume-mesh.report.json")),
                    native_volume_mesh_status=volume_report["status"],
                )
                commands["surface_export"] = export_command
            else:
                occ_to_stl_module = _load_geometry_module(
                    "oneflow_straight_circular_diffuser_occ_to_stl", "occ_to_stl.py"
                )
                export_msh4_surface = occ_to_stl_module.export_msh4_surface
                with record_stage(
                    "surface_stl_export", "python",
                    "grid.stl_to_gmsh.surface_mesh_export",
                ):
                    export_report = export_msh4_surface(surface_mesh, stl)
                with record_stage(
                    "volume_mesh_generation", "python",
                    "grid.stl_to_gmsh.generate_volume_mesh",
                ):
                    volume_report = generate_volume_mesh(
                        stl, mesh, gmsh_executable, mesh_size, mesh_size
                    )
                if volume_report.get("validated") is not True:
                    raise RuntimeError("Hybrid OCC-to-STL failed the shared volume-mesh contract")
                artifacts["surface_export_report"] = export_report
            artifacts.update(surface_mesh=str(surface_mesh), surface_stl=str(stl))
            commands["surface_gmsh"] = gmsh_command

    else:
        source_dir = input_dir / "source"
        cut_dir = input_dir / "generic_planar_cut"
        _clean([source_dir, cut_dir])
        source_dir.mkdir(parents=True, exist_ok=True)
        source_stl = source_dir / "source.stl"
        source_command = [str(executable), "variable-section-pipe", "--output", str(source_stl),
                          "--units", units, *_geometry_arguments(selected)]
        with record_stage(
            "source_stl_generation", "cpp", "OneFLOW_Geometry_CLI"
        ):
            _run(source_command, label="C++ untrimmed source surface generation")
        cut_command = [
            str(executable), "cut", "--input", str(source_stl),
            "--output-directory", str(cut_dir),
        ]
        if native_cpp_volume_mesh:
            cut_command.extend([
                "--inlet-length", str(selected["inlet_length"]),
                "--diffuser-length", str(selected["diffuser_length"]),
                "--outlet-length", str(selected["outlet_length"]),
                "--inlet-divisions", str(selected["inlet_divisions"]),
                "--outlet-divisions", str(selected["outlet_divisions"]),
                "--units", units,
            ])
        else:
            cut_spec = importlib.util.spec_from_file_location(
                "oneflow_straight_circular_diffuser_cut_planes",
                GEOMETRY / "cut_planes.py",
            )
            if cut_spec is None or cut_spec.loader is None:
                raise RuntimeError("Cannot load the straight circular diffuser cut-plane contract")
            cut_module = importlib.util.module_from_spec(cut_spec)
            cut_spec.loader.exec_module(cut_module)
            build_diffuser_cut_planes = cut_module.build_diffuser_cut_planes
            with record_stage(
                "cut_plane_configuration", "python",
                "straight_circular_diffuser.cut_planes.build_diffuser_cut_planes",
            ):
                planes = build_diffuser_cut_planes(selected)
            cut_command.extend([
                "--inlet-point", *(str(value) for value in planes["inlet"]["point"]),
                "--inlet-normal", *(str(value) for value in planes["inlet"]["normal"]),
                "--outlet-point", *(str(value) for value in planes["outlet"]["point"]),
                "--outlet-normal", *(str(value) for value in planes["outlet"]["normal"]),
                "--inlet-keep", "positive" if planes["inlet"]["keep_positive"] else "negative",
                "--outlet-keep", "positive" if planes["outlet"]["keep_positive"] else "negative",
                "--units", units,
            ])
        cut_command.extend([
            "--events", str(events_dir / "surface_cut.events.jsonl"),
            "--implementation-id", implementation_id,
            "--stage-id", "surface_cut",
        ])
        _run(cut_command, label="Shared C++ Generic Planar Cut")
        cut_report = json.loads((cut_dir / "cut_report.json").read_text(encoding="utf-8"))
        cut_stl = cut_dir / "closed_surface.stl"
        surface_validation_report = cut_dir / "surface_validation.report.json"
        surface_validation_command = [
            str(executable), "inspect-stl",
            "--input", str(cut_stl),
            "--output", str(surface_validation_report),
            "--events", str(events_dir / "surface_validation.events.jsonl"),
            "--implementation-id", implementation_id,
            "--stage-id", "surface_validation",
            "--require-closed", "true",
        ]
        _run(surface_validation_command, label="Native C++ diffuser surface validation")
        if native_cpp_volume_mesh:
            volume_report, native_summary = run_native_cpp_stl_volume_mesh(
                executable, cut_stl, cut_dir / "region_manifest.json", mesh,
                gmsh_executable, mesh_size, events_directory=events_dir,
                implementation_id=implementation_id,
                working_directory=workspace, timeout_seconds=120.0,
            )
            artifacts.update(
                native_volume_mesh_report=str(mesh.with_suffix(".volume-mesh.report.json")),
                native_volume_mesh_status=volume_report["status"],
            )
        else:
            topology = cut_report.get("topology")
            if not isinstance(topology, dict):
                raise RuntimeError("Generic C++ cutter report is missing its canonical topology record")
            required_topology = {
                "is_closed_two_manifold": True,
                "is_closed_genus_zero_shell": True,
                "has_consistent_outward_orientation": True,
            }
            failed_topology = {
                key: topology.get(key) for key, expected in required_topology.items()
                if topology.get(key) is not expected
            }
            if cut_report.get("closed_surface_is_closed") is not True or failed_topology:
                raise RuntimeError(
                    "Generic C++ cutter did not produce a closed outward-oriented shell; "
                    f"topology={topology}, failed={failed_topology}"
                )
            if topology.get("boundary_edge_count") != 0 or topology.get("non_manifold_edge_count") != 0:
                raise RuntimeError(
                    "Generic C++ cutter topology contains boundary or non-manifold edges; "
                    f"topology={topology}"
                )
            with record_stage(
                "volume_mesh_generation", "python",
                "grid.stl_to_gmsh.generate_volume_mesh",
            ):
                volume_report = generate_volume_mesh(
                    cut_stl, mesh, gmsh_executable, mesh_size, mesh_size,
                    gmsh_num_threads=1, gmsh_algorithm_3d=4,
                    gmsh_random_factor_3d=0.0, gmsh_random_seed=1,
                )
            if volume_report.get("validated") is not True:
                raise RuntimeError("Hybrid Generic Planar Cut failed the shared volume-mesh contract")
        artifacts.update(source_stl=str(source_stl), cut_surface_stl=str(cut_stl),
                         cut_report=str(cut_dir / "cut_report.json"),
                         surface_validation_report=str(surface_validation_report),
                         region_manifest=str(cut_dir / "region_manifest.json"))
        commands.update(
            source_geometry=source_command,
            cutter=cut_command,
            surface_validation=surface_validation_command,
        )
        cut_contract_evidence = {
            "blind_input_contract": True,
            "cut_planes": cut_report.get("cutting_planes"),
            "cut_counts": cut_report.get("counts"),
        }
        if effective_mode == "HYBRID":
            parity = cut_contract_evidence

    if native_summary is not None:
        summary = native_summary
    else:
        with record_stage(
            "mesh_validation", "python",
            "grid.stl_to_gmsh.converter.inspect_msh4",
            role="verification",
        ):
            summary = _validate_mesh(mesh)
    report = {
        "schema": "oneflow.variable-section-pipe.cpp-route-validation",
        "version": 1,
        "route": route,
        "implementation_mode": effective_mode,
        "implementation": (
            "hybrid_reference_with_native_cpp_stages"
            if effective_mode == "HYBRID"
            else "native_cpp_geometry_and_native_cpp_stl_volume_pipeline"
            if route == "manual_stl" and native_cpp_volume_mesh
            else "native_cpp_occ_geometry_and_gmsh_volume_pipeline"
            if route == "occ_native"
            else "native_cpp_occ_surface_export_and_native_cpp_stl_volume_pipeline"
            if route == "occ_to_stl" and native_cpp_volume_mesh
            else "native_cpp_geometry_cut_and_native_cpp_stl_volume_pipeline"
            if route == "generic_planar_cut" and native_cpp_volume_mesh
            else "cpp_geometry_with_python_core_stages"
        ),
        "geometry_executable": str(executable),
        "case_directory": str(workspace),
        "units": units,
        "parameters": selected,
        "mesh_size": mesh_size,
        "commands": commands,
        "artifacts": artifacts,
        "python_reference_parity": parity,
        "cut_contract_evidence": cut_contract_evidence,
        "volume_mesh_report": str(
            mesh.with_suffix(".volume-mesh.report.json")
            if native_summary is not None
            else mesh.with_suffix(".report.json")
        ) if volume_report else None,
        "mesh_file": str(mesh),
        "mesh_summary": summary,
        "validated": True,
    }
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"PASS: Native C++ Variable-Section Pipe ({route}) validated: {mesh}", flush=True)
    return mesh


def main(route: str | None = None, *, use_native_cpp_mesher: bool = False,
         implementation_mode: str | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--route", choices=ROUTES, default=route or "manual_stl")
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.15)
    parser.add_argument("--executable", type=Path)
    parser.add_argument("--units", default="m")
    for key, default in DEFAULT_PARAMETERS.items():
        parser.add_argument("--" + key.replace("_", "-"),
                            type=int if "divisions" in key else float, default=default)
    args = parser.parse_args()
    parameters = {key: getattr(args, key) for key in DEFAULT_PARAMETERS}
    try:
        run_case(args.case_directory, route=args.route, gmsh=args.gmsh,
                 mesh_size=args.mesh_size, parameters=parameters, units=args.units,
                 executable=args.executable,
                 native_cpp_volume_mesh=use_native_cpp_mesher,
                 implementation_mode=implementation_mode)
    except (OSError, RuntimeError, ValueError, KeyError, TypeError, ImportError) as error:
        parser.exit(2, f"Native C++ Variable-Section Pipe failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
