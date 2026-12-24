#!/usr/bin/env python3
"""Compatibility entry point for the oblique-cut cylinder Python reference case."""
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
_previous_dont_write_bytecode = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    from oneflow_python_runtime import configure_python_runtime
    configure_python_runtime()
finally:
    sys.dont_write_bytecode = _previous_dont_write_bytecode

if __name__ == "__main__":
    target = (
        Path(__file__).resolve().parent / "3d" / "fixtures" / "cylinder_internal_flow"
        / "oblique_cut" / "python" / "run_cylinder_oblique_cut.py"
    )
    runpy.run_path(str(target), run_name="__main__")
