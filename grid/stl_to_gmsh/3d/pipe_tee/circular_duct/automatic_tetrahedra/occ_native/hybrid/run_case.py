#!/usr/bin/env python3
"""Workspace entry point for the Circular T-junction OCC Native Hybrid route."""
from __future__ import annotations

import runpy
from pathlib import Path

RUNNER = Path(__file__).resolve().parents[1] / "run_hybrid_case.py"

if __name__ == "__main__":
    if not RUNNER.is_file():
        raise FileNotFoundError(f"Shared Circular T-junction Hybrid runner does not exist: {RUNNER}")
    runpy.run_path(str(RUNNER), run_name="__main__")
