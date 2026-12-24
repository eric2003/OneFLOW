#!/usr/bin/env python3
"""Hybrid implementation launcher for Square Duct generic planar cut."""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[8]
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

RUNNER_PATH = Path(__file__).resolve().parents[2] / "run_square_tee_hybrid_case.py"
SPEC = importlib.util.spec_from_file_location("oneflow_square_tee_hybrid_runner", RUNNER_PATH)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError(f"Cannot load Square Duct hybrid runner: {RUNNER_PATH}")
RUNNER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(RUNNER)

if __name__ == "__main__":
    if "--route" not in sys.argv and "--geometry" not in sys.argv:
        sys.argv.extend(("--route", "generic_planar_cut"))
    raise SystemExit(RUNNER.main())
