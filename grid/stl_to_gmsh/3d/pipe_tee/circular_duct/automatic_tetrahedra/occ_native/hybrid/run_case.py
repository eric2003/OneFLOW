#!/usr/bin/env python3
"""Workspace entry point for the Circular T-junction OCC Native Hybrid route."""
from __future__ import annotations

import runpy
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

RUNNER = Path(__file__).resolve().parents[1] / "run_hybrid_case.py"

if __name__ == "__main__":
    if not RUNNER.is_file():
        raise FileNotFoundError(f"Shared Circular T-junction Hybrid runner does not exist: {RUNNER}")
    runpy.run_path(str(RUNNER), run_name="__main__")
