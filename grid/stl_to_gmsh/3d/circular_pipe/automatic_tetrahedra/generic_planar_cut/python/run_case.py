#!/usr/bin/env python3
"""Python reference entry point for circular_pipe generic_planar_cut."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
RUNNER_PATH = (
    ROOT / "grid/stl_to_gmsh/3d/circular_pipe/automatic_tetrahedra/"
    "run_circular_pipe_python_route.py"
)
SPEC = spec_from_file_location("oneflow_circular_pipe_python_routes", RUNNER_PATH)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError(f"Cannot load circular-pipe route runner: {RUNNER_PATH}")
RUNNER = module_from_spec(SPEC)
SPEC.loader.exec_module(RUNNER)

if __name__ == "__main__":
    raise SystemExit(RUNNER.main("generic_planar_cut"))
