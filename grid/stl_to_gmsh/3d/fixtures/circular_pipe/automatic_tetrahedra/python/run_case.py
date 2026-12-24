#!/usr/bin/env python3
"""Run the independent Python reference implementation of a straight circular pipe."""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[7]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

from tools.verification.implementation_events import (
    ImplementationStageEvent,
    prepare_implementation_event_directory,
)

REPOSITORY_ROOT = Path(__file__).resolve().parents[7]
GENERATOR = REPOSITORY_ROOT / "grid/stl_to_gmsh/3d/fixtures/circular_pipe/geometry/python/generate_circular_pipe.py"
VOLUME_MESHER = REPOSITORY_ROOT / "grid/stl_to_gmsh/generate_volume_mesh.py"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.20)
    parser.add_argument("--radius", type=float, default=0.5)
    parser.add_argument("--length", type=float, default=3.0)
    parser.add_argument("--circumferential-divisions", type=int, default=48)
    parser.add_argument("--axial-divisions", type=int, default=24)
    args = parser.parse_args()
    if args.mesh_size <= 0:
        parser.error("--mesh-size must be greater than zero")

    case_directory = args.case_directory.expanduser().resolve()
    input_directory = case_directory / "input"
    results_directory = case_directory / "results"
    events_directory = prepare_implementation_event_directory(case_directory / "events")
    input_directory.mkdir(parents=True, exist_ok=True)
    results_directory.mkdir(parents=True, exist_ok=True)
    implementation_id = "stl_to_gmsh.circular_pipe.python_reference"
    stl = input_directory / "circular_pipe.stl"
    mesh = results_directory / "circular_pipe.msh"

    commands = (
        [
            sys.executable, str(GENERATOR), "--output", str(stl),
            "--radius", str(args.radius), "--length", str(args.length),
            "--circumferential-divisions", str(args.circumferential_divisions),
            "--axial-divisions", str(args.axial_divisions),
        ],
        [
            sys.executable, str(VOLUME_MESHER),
            "--stl", str(stl), "--output", str(mesh),
            "--gmsh", args.gmsh, "--mesh-size", str(args.mesh_size),
            "--boundary-name", "wall", "--volume-name", "fluid_domain",
        ],
    )
    stages = (
        ("source_stl_generation", "grid.stl_to_gmsh.circular_pipe.python_geometry"),
        ("volume_mesh_generation", "grid.stl_to_gmsh.generate_volume_mesh"),
    )
    for command, (stage_id, module) in zip(commands, stages):
        print("Running:", subprocess.list2cmdline(command), flush=True)
        with ImplementationStageEvent(
            events_directory / f"{stage_id}.events.jsonl",
            stage_id,
            language="python",
            implementation_id=implementation_id,
            module=module,
        ):
            subprocess.run(command, cwd=REPOSITORY_ROOT, check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
