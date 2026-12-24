#!/usr/bin/env python3
"""hybrid implementation launcher for the 90-degree Pipe Bend route."""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[7]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

# Configure the external cache before loading sibling modules dynamically.
_previous_dont_write_bytecode = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    from oneflow_python_runtime import configure_python_runtime
    configure_python_runtime()
finally:
    sys.dont_write_bytecode = _previous_dont_write_bytecode

RUNNER_PATH = Path(__file__).resolve().parents[1] / "run_pipe_bend_hybrid_case.py"
SPEC = importlib.util.spec_from_file_location("oneflow_pipe_bend_hybrid_runner", RUNNER_PATH)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError(f"Cannot load Pipe Bend hybrid runner: {RUNNER_PATH}")
RUNNER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(RUNNER)

if __name__ == "__main__":
    raise SystemExit(RUNNER.main())
