#!/usr/bin/env python3
"""Workspace entry point for the straight circular-pipe Hybrid implementation."""
from __future__ import annotations

import runpy
from pathlib import Path

RUNNER = Path(__file__).resolve().parents[1] / "run_circular_pipe_hybrid_case.py"

if __name__ == "__main__":
    if not RUNNER.is_file():
        raise FileNotFoundError(f"Shared circular-pipe Hybrid runner does not exist: {RUNNER}")
    runpy.run_path(str(RUNNER), run_name="__main__")
