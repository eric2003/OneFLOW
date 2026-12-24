#!/usr/bin/env python3
"""Native C++ implementation entry point for Square Duct generic_planar_cut."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[8]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

# Configure the external cache before importing project modules or loading a local runner.
_oneflow_previous_dont_write_bytecode = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    from oneflow_python_runtime import configure_python_runtime
    configure_python_runtime()
finally:
    sys.dont_write_bytecode = _oneflow_previous_dont_write_bytecode

RUNNER_PATH = Path(__file__).resolve().parents[2] / "run_square_tee_cpp_case.py"
if not RUNNER_PATH.is_file():
    raise FileNotFoundError(f"Square Duct native C++ runner does not exist: {RUNNER_PATH}")

import runpy

if __name__ == "__main__":
    if "--route" not in sys.argv and "--geometry" not in sys.argv:
        sys.argv.extend(("--route", "generic_planar_cut"))
    sys.argv[0] = str(RUNNER_PATH)
    runpy.run_path(str(RUNNER_PATH), run_name="__main__")
