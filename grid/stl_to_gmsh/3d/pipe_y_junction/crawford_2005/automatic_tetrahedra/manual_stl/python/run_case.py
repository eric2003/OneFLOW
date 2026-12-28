#!/usr/bin/env python3
"""Temporary Manual STL alias using the validated Y-junction OCC-to-STL asset pipeline.

The Manual STL route deliberately exports the exact same OCC-derived surface
as OCC-to-STL. This avoids maintaining a second, independently polygonized
junction shell while preserving a distinct route entry point and report.
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

sys.dont_write_bytecode = True
ROOT = next(
    (parent for parent in Path(__file__).resolve().parents
     if (parent / "grid/case_catalog.json").is_file()),
    None,
)
if ROOT is None:
    raise RuntimeError("Cannot locate the OneFLOW repository root.")

OCC_PYTHON = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/"
    "automatic_tetrahedra/occ_to_stl/python"
)
if str(OCC_PYTHON) not in sys.path:
    sys.path.insert(0, str(OCC_PYTHON))

OCC_RUNNER = OCC_PYTHON / "run_case.py"
OCC_SPEC = importlib.util.spec_from_file_location(
    "oneflow_crawford_y_junction_occ_to_stl_runner", OCC_RUNNER
)
if OCC_SPEC is None or OCC_SPEC.loader is None:
    raise RuntimeError(f"Cannot load shared OCC-to-STL runner: {OCC_RUNNER}")
OCC_MODULE = importlib.util.module_from_spec(OCC_SPEC)
sys.modules[OCC_SPEC.name] = OCC_MODULE
OCC_SPEC.loader.exec_module(OCC_MODULE)
run_occ_to_stl = OCC_MODULE.run_case

DEFAULT_MESH_SIZE_MM = 5.08
DEFAULT_TIMEOUT_SECONDS = 60.0


def run_case(
    case_directory: Path,
    gmsh: str = "gmsh",
    flow_configuration: str = "dividing",
    source_grid_mm: float = 2.54,
    volume_mesh_mm: float = DEFAULT_MESH_SIZE_MM,
    timeout_seconds: float = DEFAULT_TIMEOUT_SECONDS,
    *,
    refresh_events: bool = True,
) -> Path:
    """Run the OCC-derived STL export under the temporary Manual STL route identity."""
    # The former Cartesian voxel source-grid parameter is retained for CLI
    # compatibility only; the alias intentionally uses the OCC route's mesh size.
    del source_grid_mm
    return run_occ_to_stl(
        case_directory,
        gmsh,
        volume_mesh_mm,
        flow_configuration,
        timeout_seconds,
        refresh_events=refresh_events,
        route="manual_stl",
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", default="gmsh")
    parser.add_argument("--flow-configuration",
                        choices=("dividing", "combining", "both"), default="both")
    parser.add_argument("--source-grid-mm", type=float, default=2.54,
                        help="Deprecated compatibility option; ignored by the OCC-to-STL alias.")
    parser.add_argument("--volume-mesh-mm", type=float, default=DEFAULT_MESH_SIZE_MM)
    parser.add_argument("--timeout-seconds", type=float, default=DEFAULT_TIMEOUT_SECONDS)
    args = parser.parse_args(argv)
    configurations = (
        ("dividing", "combining")
        if args.flow_configuration == "both"
        else (args.flow_configuration,)
    )
    try:
        for index, configuration in enumerate(configurations):
            run_case(
                args.case_directory, args.gmsh, configuration,
                args.source_grid_mm, args.volume_mesh_mm, args.timeout_seconds,
                refresh_events=(index == 0),
            )
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(2, f"Y-junction Manual STL alias failed: {error}\\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
