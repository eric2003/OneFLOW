#!/usr/bin/env python3
"""Run the independent Python OCC-native Crawford Y-junction route."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

REPOSITORY_ROOT = next(
    (parent for parent in Path(__file__).resolve().parents
     if (parent / "grid/case_catalog.json").is_file()),
    None,
)
if REPOSITORY_ROOT is None:
    raise RuntimeError("Cannot locate the OneFLOW repository root.")
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

CASE_ROOT = Path(__file__).resolve().parents[3]
GEOMETRY_PYTHON = CASE_ROOT / "geometry" / "python"
if str(GEOMETRY_PYTHON) not in sys.path:
    sys.path.insert(0, str(GEOMETRY_PYTHON))

from y_junction_occ import (
    build_flow_boundary_mapping, build_flow_domain_model, build_geo_text,
    build_junction_geometry_model, load_benchmark,
)
from grid.stl_to_gmsh.converter import inspect_msh4
from tools.verification.implementation_events import (
    ImplementationStageEvent,
    refresh_implementation_event_directory,
)

IMPLEMENTATION_ID = "pipe_y_junction.crawford_2005.occ_native"
DEFAULT_TIMEOUT_SECONDS = 60.0


def _validate_mesh(mesh: Path, boundary_mapping: dict) -> dict:
    if not mesh.is_file() or mesh.stat().st_size <= 0:
        raise RuntimeError(f"Gmsh did not produce a non-empty MSH file: {mesh}")
    summary = inspect_msh4(mesh)
    if not str(summary.get("format", "")).startswith("4.1"):
        raise RuntimeError(f"Expected MSH 4.1 output, got {summary.get('format')!r}")
    expected_groups = {
        (2, "wall"), (3, "fluid_domain"),
        *((2, f"{port}_{role}") for port, role in boundary_mapping["port_boundary_roles"].items()),
    }
    actual = {
        (int(item["dimension"]), str(item["name"]))
        for item in summary.get("physical_groups", [])
    }
    if actual != expected_groups:
        raise RuntimeError(
            f"Y-junction Physical Groups {sorted(actual)} do not match "
            f"{sorted(expected_groups)}"
        )
    counts = {
        (int(item["dimension"]), str(item["name"])): int(item.get("element_count", 0))
        for item in summary.get("physical_groups", [])
    }
    empty = sorted(
        f"{dimension}:{name}" for dimension, name in expected_groups
        if counts.get((dimension, name), 0) <= 0
    )
    if empty:
        raise RuntimeError(f"Y-junction mesh has empty Physical Groups: {empty}")
    if int(summary.get("triangle_elements", 0)) <= 0:
        raise RuntimeError("Y-junction MSH has no TRI_3 boundary elements")
    if int(summary.get("tetrahedron_elements", 0)) <= 0:
        raise RuntimeError("Y-junction MSH has no TETRA_4 volume elements")
    return summary

def run_case(
    case_directory: Path,
    gmsh: str = "gmsh",
    mesh_size_mm: float = 5.08,
    flow_configuration: str = "dividing",
    timeout_seconds: float = DEFAULT_TIMEOUT_SECONDS,
    *,
    refresh_events: bool = True,
) -> Path:
    """Generate the selected flow-domain variant in an external user workspace."""
    if not math.isfinite(mesh_size_mm) or mesh_size_mm <= 0.0:
        raise ValueError("mesh_size_mm must be positive and finite")
    if not math.isfinite(timeout_seconds) or timeout_seconds <= 0.0:
        raise ValueError("timeout_seconds must be positive and finite")
    workspace = Path(case_directory).expanduser().resolve()
    if workspace == REPOSITORY_ROOT or REPOSITORY_ROOT in workspace.parents:
        raise ValueError("Generated Y-junction assets must stay outside the source tree.")

    benchmark = load_benchmark()
    junction_geometry = build_junction_geometry_model(benchmark)
    model = build_flow_domain_model(benchmark, flow_configuration, junction_geometry)
    boundary_mapping = build_flow_boundary_mapping(benchmark, flow_configuration, model)
    inputs = workspace / "input"
    results = workspace / "results"
    events = workspace / "events"
    inputs.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    events.mkdir(parents=True, exist_ok=True)
    if refresh_events:
        refresh_implementation_event_directory(events)

    geometry_file = inputs / f"crawford_2005_y_junction_{flow_configuration}.geo"
    mesh_file = results / f"crawford_2005_y_junction_{flow_configuration}.msh"
    report_file = results / f"crawford_2005_y_junction_{flow_configuration}.report.json"
    geometry_sidecar = results / f"crawford_2005_y_junction_{flow_configuration}.geometry.json"
    geometry_file.unlink(missing_ok=True)
    geometry_sidecar.unlink(missing_ok=True)
    mesh_file.unlink(missing_ok=True)
    report_file.unlink(missing_ok=True)

    with ImplementationStageEvent(
        events / f"source_geometry_generation.{flow_configuration}.events.jsonl",
        "source_geometry_generation",
        implementation_id=IMPLEMENTATION_ID,
        module="y_junction_occ",
    ):
        geometry_file.write_text(
            build_geo_text(benchmark, flow_configuration, mesh_size_mm),
            encoding="ascii",
        )
        geometry_sidecar.write_text(
            json.dumps({
                "schema": "oneflow.generated-geometry",
                "version": 1,
                "geometry": "crawford_2005_y_junction",
                "geometry_source": "occ_native",
                "parameters": {
                    "junction_geometry": junction_geometry,
                    "flow_domain": model,
                },
                "boundary_mapping": boundary_mapping,
                "mesh_size_mm": mesh_size_mm,
                "geometry_file": geometry_file.name,
            }, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )

    executable = shutil.which(gmsh) or gmsh
    with ImplementationStageEvent(
        events / f"volume_mesh_generation.{flow_configuration}.events.jsonl",
        "volume_mesh_generation",
        implementation_id=IMPLEMENTATION_ID,
        module="run_case",
    ):
        try:
            process = subprocess.run(
                [
                    executable, str(geometry_file), "-3", "-format", "msh4",
                    "-o", str(mesh_file),
                ],
                cwd=workspace,
                check=True,
                capture_output=True,
                text=True,
                timeout=timeout_seconds,
            )
        except subprocess.CalledProcessError as error:
            detail = error.stderr or error.stdout or str(error)
            raise RuntimeError(f"Gmsh volume meshing failed: {detail[-8000:]}") from error
        except subprocess.TimeoutExpired as error:
            detail = error.stderr or error.stdout or "no process output was captured"
            raise RuntimeError(
                f"Gmsh volume meshing timed out after {timeout_seconds:g} seconds: {detail[-8000:]}"
            ) from error
        summary = _validate_mesh(mesh_file, boundary_mapping)

    report = {
        "schema": "oneflow.y-junction.route-validation",
        "version": 1,
        "route": "occ_native",
        "implementation": "python",
        "implementation_id": IMPLEMENTATION_ID,
        "flow_configuration": flow_configuration,
        "domain_lengths_diameters": {
            leg_id: leg["length_diameters"]
            for leg_id, leg in model["legs"].items()
        },
        "domain_length_source": model["length_source"],
        "port_boundary_roles": boundary_mapping["port_boundary_roles"],
        "inflow_ports": boundary_mapping["inflow_ports"],
        "outflow_ports": boundary_mapping["outflow_ports"],
        "geometry_file": str(geometry_file),
        "geometry_manifest": str(geometry_sidecar),
        "mesh_file": str(mesh_file),
        "mesh_summary": summary,
        "gmsh": {
            "executable": executable,
            "stdout_tail": process.stdout[-4000:],
            "stderr_tail": process.stderr[-4000:],
        },
        "validated": True,
    }
    report_file.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(
        f"PASS: Crawford Y-junction {flow_configuration} MSH 4.1 validated: {mesh_file}",
        flush=True,
    )
    return mesh_file


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", default="gmsh")
    parser.add_argument("--mesh-size-mm", type=float, default=5.08)
    parser.add_argument(
        "--flow-configuration", choices=("dividing", "combining", "both"), default="both",
        help="Generate one flow configuration or both benchmark configurations (GUI default).",
    )
    parser.add_argument("--timeout-seconds", type=float, default=DEFAULT_TIMEOUT_SECONDS)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        configurations = (
            ("dividing", "combining")
            if args.flow_configuration == "both"
            else (args.flow_configuration,)
        )
        for index, configuration in enumerate(configurations):
            run_case(
                args.case_directory, args.gmsh, args.mesh_size_mm,
                configuration, args.timeout_seconds,
                refresh_events=(index == 0),
            )
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
        parser.exit(2, f"Y-junction occ_native failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
