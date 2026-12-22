#!/usr/bin/env python3
"""Run the 90-degree pipe bend through the independent Generic Planar Cut route."""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[8]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from tools.verification.implementation_events import (
    ImplementationStageEvent, prepare_implementation_event_directory,\n    refresh_implementation_event_directory,
)

GEOMETRY_GENERATOR = (
    REPOSITORY_ROOT
    / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/geometry/python/generate_pipe_bend.py"
)
EXPECTED_GROUPS = {
    (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")
}
PORT_LENGTH = 1.5
IMPLEMENTATION_ID = "pipe_bend.90_degree.generic_planar_cut"


def prepare_cut_surface(
    input_directory: Path,
    *,
    implementation: str = "python",
    executable: Path | None = None,
) -> dict:
    """Generate the case source shell and apply its configured generic cut planes."""
    input_directory = Path(input_directory).expanduser().resolve()
    source_directory = input_directory / "source_surface"
    cut_directory = input_directory / "generic_planar_cut"
    for directory in (source_directory, cut_directory):
        if directory.exists():
            shutil.rmtree(directory)
        directory.mkdir(parents=True, exist_ok=True)

    source_stl = source_directory / "pipe_bend_90_degree_source.stl"
    planes_file = input_directory / "generic_planar_cut_planes.json"
    events_directory = input_directory.parent / "events"
    refresh_implementation_event_directory(events_directory)
    planes = [
        {
            "name": "inlet",
            "point": [-PORT_LENGTH, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "keep_positive": True,
            "subregion": "inlet_port",
            "parent_region": "inflow",
        },
        {
            "name": "outlet",
            "point": [1.0, 1.0 + PORT_LENGTH, 0.0],
            "normal": [0.0, 1.0, 0.0],
            "keep_positive": False,
            "subregion": "outlet_port",
            "parent_region": "outflow",
        },
    ]
    planes_file.write_text(
        json.dumps({
            "schema": "oneflow.generic-multi-plane-cut-request",
            "version": 1,
            "planes": planes,
            "tolerance": 1.0e-8,
            "generate_caps": True,
        }, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    if implementation == "python":
        source_command = [
            sys.executable, str(GEOMETRY_GENERATOR),
            "--output", str(source_stl),
            "--inlet-length", str(PORT_LENGTH),
            "--outlet-length", str(PORT_LENGTH),
        ]
        print("Generating Python source surface:", subprocess.list2cmdline(source_command), flush=True)
        with ImplementationStageEvent(
            events_directory / "source_stl_generation.events.jsonl",
            "source_stl_generation", implementation_id=IMPLEMENTATION_ID,
            module="grid.stl_to_gmsh.3d.pipe_bend.90_degree.geometry.python.generate_pipe_bend",
        ):
            subprocess.run(source_command, cwd=REPOSITORY_ROOT, check=True)
        cut_command = [
            sys.executable, "-B", "-m", "grid.stl_import.cut_surface_cli",
            "--input", str(source_stl),
            "--output-directory", str(cut_directory),
            "--planes-json", str(planes_file),
            "--events-file", str(events_directory / "surface_cut.events.jsonl"),
            "--implementation-id", IMPLEMENTATION_ID,
            "--stage-id", "surface_cut",
        ]
        print("Running generic Python surface cutter:", subprocess.list2cmdline(cut_command), flush=True)
        subprocess.run(cut_command, cwd=REPOSITORY_ROOT, check=True)
    elif implementation == "cpp":
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable

        executable = (executable or discover_geometry_executable()).expanduser().resolve()
        if not executable.is_file():
            raise FileNotFoundError(f"OneFLOWGeometry executable does not exist: {executable}")
        source_command = [
            str(executable), "pipe-bend", "--output", str(source_stl),
            "--inlet-length", str(PORT_LENGTH),
            "--outlet-length", str(PORT_LENGTH),
        ]
        print("Generating native C++ source surface:", subprocess.list2cmdline(source_command), flush=True)
        with ImplementationStageEvent(
            events_directory / "source_stl_generation.events.jsonl",
            "source_stl_generation", language="cpp",
            implementation_id=IMPLEMENTATION_ID,
            module="OneFLOW_Geometry_CLI",
        ):
            subprocess.run(source_command, cwd=REPOSITORY_ROOT, check=True)
        # The native C++ cutter currently exposes the two-port CLI. Its plane
        # values remain aligned with this case-owned generic plane definition.
        cut_command = [
            str(executable), "cut",
            "--input", str(source_stl),
            "--output-directory", str(cut_directory),
            "--inlet-point", "-1.5", "0", "0",
            "--inlet-normal", "1", "0", "0",
            "--outlet-point", "1.0", "2.5", "0",
            "--outlet-normal", "0", "1", "0",
            "--inlet-keep", "positive",
            "--outlet-keep", "negative",
        ]
        print("Running native C++ Generic Planar Cut:", subprocess.list2cmdline(cut_command), flush=True)
        with ImplementationStageEvent(
            events_directory / "surface_cut.events.jsonl",
            "surface_cut", language="cpp",
            implementation_id=IMPLEMENTATION_ID,
            module="OneFLOW_Geometry_CLI",
        ):
            subprocess.run(cut_command, cwd=REPOSITORY_ROOT, check=True)
    else:
        raise ValueError("implementation must be 'python' or 'cpp'")

    report_path = cut_directory / "cut_report.json"
    report = json.loads(report_path.read_text(encoding="utf-8"))
    if report.get("analytic_geometry_metadata_read") is not False:
        raise RuntimeError("Generic Planar Cut consumed analytic geometry metadata")
    if report.get("source_region_manifest_read") is not False:
        raise RuntimeError("Generic Planar Cut consumed the source region manifest")
    if report.get("closed_surface_is_closed") is not True:
        raise RuntimeError("Generic Planar Cut did not produce a closed fluid shell")
    for plane_name, cap_name in (("inlet", "inlet_port"), ("outlet", "outlet_port")):
        cap = report.get("caps", {}).get(cap_name, {})
        if not cap.get("generated") and not cap.get("reused_from_source"):
            raise RuntimeError(
                f"Generic Planar Cut did not create or reuse the {plane_name} cap "
                f"(report key: {cap_name})"
            )
    manifest = json.loads(
        (cut_directory / "region_manifest.json").read_text(encoding="utf-8")
    )
    if set(manifest.get("regions", {})) != {"wall", "inflow", "outflow"}:
        raise RuntimeError("Generic Planar Cut did not preserve all three boundary regions")
    return {
        "source_stl": source_stl,
        "cut_directory": cut_directory,
        "cut_report": report,
        "region_manifest": manifest,
        "planes_file": planes_file,
    }


def run_case(
    case_directory: Path,
    *,
    gmsh: str,
    mesh_size: float = 0.25,
    implementation: str = "python",
    executable: Path | None = None,
) -> Path:
    if not gmsh:
        raise ValueError("Gmsh executable must be specified")
    if mesh_size <= 0:
        raise ValueError("Mesh size must be greater than zero")

    case_directory = Path(case_directory).expanduser().resolve()
    input_directory = case_directory / "input"
    results_directory = case_directory / "results"
    input_directory.mkdir(parents=True, exist_ok=True)
    results_directory.mkdir(parents=True, exist_ok=True)

    mesh_path = results_directory / "pipe_bend_90_degree.msh"
    for stale in (
        mesh_path,
        mesh_path.with_suffix(".report.json"),
        results_directory / "generic_planar_cut.report.json",
    ):
        stale.unlink(missing_ok=True)

    events_directory = case_directory / "events"
    if events_directory.exists():
        shutil.rmtree(events_directory)
    prepared = prepare_cut_surface(
        input_directory, implementation=implementation, executable=executable
    )
    with ImplementationStageEvent(
        events_directory / "volume_mesh_generation.events.jsonl",
        "volume_mesh_generation", language="python",
        implementation_id=IMPLEMENTATION_ID,
        module="grid.stl_to_gmsh.generate_volume_mesh",
    ):
        mesh_report = generate_volume_mesh(
            prepared["cut_directory"] / "closed_surface.stl",
            mesh_path,
            gmsh,
            mesh_size,
            mesh_size,
        )
        failed_stages = [
            name for name, stage in mesh_report.get("stages", {}).items()
            if isinstance(stage, dict)
            and stage.get("status") in {"FAIL", "FAILED", "ERROR"}
        ]
        if failed_stages:
            raise RuntimeError(f"Generic Planar Cut volume-mesh stages failed: {failed_stages}")
        groups = {
            (item["dimension"], item["name"])
            for item in mesh_report["mesh_summary"]["physical_groups"]
        }
        if groups != EXPECTED_GROUPS:
            raise RuntimeError(
                f"Generic Planar Cut Physical Groups {sorted(groups)} != {sorted(EXPECTED_GROUPS)}"
            )
        if mesh_report["mesh_summary"]["tetrahedron_elements"] <= 0:
            raise RuntimeError("Generic Planar Cut produced no tetrahedra")

    route_report = {
        "schema": "oneflow.pipe-bend-route-report",
        "version": 1,
        "geometry_variant": "90_degree",
        "geometry_source": "generic_planar_cut",
        "implementation": implementation,
        "source_stl": str(prepared["source_stl"]),
        "planes_file": str(prepared["planes_file"]),
        "cut_report": prepared["cut_report"],
        "mesh_report": mesh_report,
        "mesh": str(mesh_path),
    }
    (results_directory / "generic_planar_cut.report.json").write_text(
        json.dumps(route_report, indent=2, sort_keys=True, default=str) + "\n",
        encoding="utf-8",
    )
    return mesh_path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.25)
    parser.add_argument("--implementation", choices=("python", "cpp"), default="python")
    parser.add_argument("--executable", type=Path, help="prebuilt OneFLOWGeometry executable")
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory, gmsh=args.gmsh, mesh_size=args.mesh_size,
            implementation=args.implementation, executable=args.executable,
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"90-degree Generic Planar Cut Case failed: {error}\n")
    print(f"PASS: 90-degree Generic Planar Cut generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
