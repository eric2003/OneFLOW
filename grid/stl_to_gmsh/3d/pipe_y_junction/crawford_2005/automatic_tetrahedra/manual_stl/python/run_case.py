#!/usr/bin/env python3
"""Run Crawford Y-junction using an independently generated Manual STL source."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import sys
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[8]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
CASE_ROOT = Path(__file__).resolve().parents[3]
GEOMETRY_PYTHON = CASE_ROOT / "geometry" / "python"
if str(GEOMETRY_PYTHON) not in sys.path:
    sys.path.insert(0, str(GEOMETRY_PYTHON))

from y_junction_occ import (  # noqa: E402
    LEG_IDS, build_flow_boundary_mapping, build_flow_domain_model,
    build_junction_geometry_model, load_benchmark,
)
from source_stl import generate_source_stl  # noqa: E402
from grid.stl_import.reader import read_stl  # noqa: E402
from grid.stl_import.validation import analyze_surface  # noqa: E402
from grid.stl_to_gmsh.converter import inspect_msh4  # noqa: E402
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh  # noqa: E402
from tools.verification.implementation_events import (  # noqa: E402
    ImplementationStageEvent, refresh_implementation_event_directory,
)

IMPLEMENTATION_ID = "pipe_y_junction.crawford_2005.manual_stl.python"
DEFAULT_SOURCE_GRID_MM = 2.54
DEFAULT_VOLUME_MESH_MM = 5.08
DEFAULT_TIMEOUT_SECONDS = 60.0


def _validate_source(path: Path) -> dict[str, Any]:
    if not path.is_file() or path.stat().st_size <= 84:
        raise RuntimeError(f"Manual STL source is missing or empty: {path}")
    topology = analyze_surface(read_stl(path))
    required = {
        "status": "valid", "closed": True, "edge_manifold": True,
        "consistently_oriented": True, "connected_component_count": 1,
        "volume_mesh_ready": True,
    }
    failures = {key: (topology.get(key), value) for key, value in required.items()
                if topology.get(key) != value}
    if failures:
        raise RuntimeError(f"Manual STL failed closed-shell topology validation: {failures}")
    return topology


def _validate_mesh(path: Path, mapping: dict[str, Any]) -> dict[str, Any]:
    if not path.is_file() or path.stat().st_size == 0:
        raise RuntimeError("Gmsh did not produce a non-empty MSH file")
    summary = inspect_msh4(path)
    if not str(summary.get("format", "")).startswith("4.1"):
        raise RuntimeError(f"Expected MSH 4.1, got {summary.get('format')!r}")
    expected = {
        (2, "wall"), (3, "fluid_domain"),
        *((2, f"{port}_{role}") for port, role in mapping["port_boundary_roles"].items()),
    }
    actual = {(int(item["dimension"]), str(item["name"]))
              for item in summary.get("physical_groups", [])}
    if actual != expected:
        raise RuntimeError(f"Physical Groups mismatch: actual={sorted(actual)}, expected={sorted(expected)}")
    counts = {(int(item["dimension"]), str(item["name"])): int(item.get("element_count", 0))
              for item in summary.get("physical_groups", [])}
    empty = [name for dim, name in expected if counts.get((dim, name), 0) <= 0]
    if empty:
        raise RuntimeError(f"MSH has empty Physical Groups: {sorted(empty)}")
    if int(summary.get("tetrahedron_elements", 0)) <= 0:
        raise RuntimeError("MSH 4.1 contains no tetrahedral volume elements")
    return summary


def run_case(
    case_directory: Path,
    gmsh: str = "gmsh",
    flow_configuration: str = "dividing",
    source_grid_mm: float = DEFAULT_SOURCE_GRID_MM,
    volume_mesh_mm: float = DEFAULT_VOLUME_MESH_MM,
    timeout_seconds: float = DEFAULT_TIMEOUT_SECONDS,
) -> Path:
    """Generate source STL directly from the analytic CSG model, then mesh it."""
    for name, value in (("source_grid_mm", source_grid_mm),
                        ("volume_mesh_mm", volume_mesh_mm),
                        ("timeout_seconds", timeout_seconds)):
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be positive and finite")
    workspace = Path(case_directory).expanduser().resolve()
    if workspace == ROOT or ROOT in workspace.parents:
        raise ValueError("Generated Manual STL data must stay outside the source tree")
    benchmark = load_benchmark()
    junction = build_junction_geometry_model(benchmark)
    domain = build_flow_domain_model(benchmark, flow_configuration, junction)
    mapping = build_flow_boundary_mapping(benchmark, flow_configuration, domain)
    region_names = [f"{port}_{mapping['port_boundary_roles'][port]}" for port in LEG_IDS]

    inputs, results, events = workspace/"input"/flow_configuration, workspace/"results", workspace/"events"
    inputs.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    events.mkdir(parents=True, exist_ok=True)
    refresh_implementation_event_directory(events)
    stem = f"crawford_2005_y_junction_{flow_configuration}"
    stl = inputs/f"{stem}.manual.stl"
    mesh = results/f"{stem}.manual_stl.msh"
    report_path = results/f"{stem}.manual_stl.report.json"
    for path in (stl, mesh, report_path, inputs/"region_manifest.json"):
        path.unlink(missing_ok=True)

    with ImplementationStageEvent(
        events/f"source_stl_generation.{flow_configuration}.events.jsonl",
        "source_stl_generation", implementation_id=IMPLEMENTATION_ID,
        module="manual_stl.python.source_stl",
    ):
        source_report = generate_source_stl(stl, junction, domain, mapping, source_grid_mm)

    with ImplementationStageEvent(
        events/f"source_stl_validation.{flow_configuration}.events.jsonl",
        "source_stl_validation", implementation_id=IMPLEMENTATION_ID,
        module="grid.stl_import.validation",
    ):
        topology = _validate_source(stl)

    executable = shutil.which(gmsh) or gmsh
    with ImplementationStageEvent(
        events/f"volume_mesh_generation.{flow_configuration}.events.jsonl",
        "volume_mesh_generation", implementation_id=IMPLEMENTATION_ID,
        module="grid.stl_to_gmsh.generate_volume_mesh",
    ):
        mesh_report = generate_volume_mesh(
            stl, mesh, executable, volume_mesh_mm, volume_mesh_mm,
            physical_subregions=region_names,
            gmsh_timeout_seconds=timeout_seconds,
            surface_organization="partitioned",
            # The independent source is voxel-polygonized: adjacent facets
            # meet at right angles. Keep those connected facets in one
            # discrete wall patch instead of creating thousands of tiny
            # Gmsh entities at the default 40-degree feature threshold.
            surface_angle_degrees=90.0,
            region_surface_topology="reparametrize_uniform",
            gmsh_algorithm_3d=10,
        )
        if mesh_report.get("validated") is not True:
            raise RuntimeError("Shared STL volume-mesh contract did not validate the Manual STL")

    with ImplementationStageEvent(
        events/f"volume_mesh_validation.{flow_configuration}.events.jsonl",
        "volume_mesh_validation", implementation_id=IMPLEMENTATION_ID,
        module="manual_stl.python.run_case",
    ):
        summary = _validate_mesh(mesh, mapping)

    report = {
        "schema":"oneflow.y-junction.route-validation", "version":1,
        "route":"manual_stl", "implementation":"python",
        "implementation_id":IMPLEMENTATION_ID, "flow_configuration":flow_configuration,
        "domain_lengths_diameters":{key:domain["legs"][key]["length_diameters"] for key in LEG_IDS},
        "port_boundary_roles":mapping["port_boundary_roles"],
        "inflow_ports":mapping["inflow_ports"], "outflow_ports":mapping["outflow_ports"],
        "source_stl":str(stl), "source_generation":source_report,
        "source_topology":topology, "mesh_file":str(mesh),
        "mesh_report":mesh_report, "mesh_summary":summary, "validated":True,
    }
    report_path.write_text(json.dumps(report,indent=2,sort_keys=True,default=str)+"\n",encoding="utf-8")
    print(f"PASS: Crawford Y-junction {flow_configuration} Manual STL MSH 4.1: {mesh}",flush=True)
    return mesh


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", default="gmsh")
    parser.add_argument("--flow-configuration", choices=("dividing","combining"), default="dividing")
    parser.add_argument("--source-grid-mm", type=float, default=DEFAULT_SOURCE_GRID_MM)
    parser.add_argument("--volume-mesh-mm", type=float, default=DEFAULT_VOLUME_MESH_MM)
    parser.add_argument("--timeout-seconds", type=float, default=DEFAULT_TIMEOUT_SECONDS)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    run_case(args.case_directory,args.gmsh,args.flow_configuration,args.source_grid_mm,
             args.volume_mesh_mm,args.timeout_seconds)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
