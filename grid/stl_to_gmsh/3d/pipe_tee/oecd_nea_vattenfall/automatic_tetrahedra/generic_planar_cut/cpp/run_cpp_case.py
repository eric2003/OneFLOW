#!/usr/bin/env python3
"""GUI C++ entry point delegating to the shared native OECD/NEA runner."""
from __future__ import annotations

import importlib.util
from pathlib import Path

SHARED_RUNNER = Path(__file__).resolve().parents[1] / "run_cpp_case.py"
SPEC = importlib.util.spec_from_file_location(
    "_oneflow_oecd_generic_planar_cut_native_cpp_runner", SHARED_RUNNER
)
if SPEC is None or SPEC.loader is None:
    raise ImportError(f"Cannot load shared OECD/NEA native C++ runner: {SHARED_RUNNER}")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)

main = MODULE.main
run_case = MODULE.run_case

if __name__ == "__main__":
    raise SystemExit(main())
