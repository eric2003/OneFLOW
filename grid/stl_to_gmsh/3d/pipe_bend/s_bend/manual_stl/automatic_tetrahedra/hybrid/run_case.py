#!/usr/bin/env python3
"""Workspace entry point for the S-bend Manual STL Hybrid implementation."""
from __future__ import annotations

import runpy
import sys
from pathlib import Path

REPOSITORY_ROOT = next(
    (parent for parent in Path(__file__).resolve().parents
     if (parent / "grid/case_catalog.json").is_file()),
    None,
)
if REPOSITORY_ROOT is None:
    raise RuntimeError("Cannot locate the OneFLOW repository root.")

RUNNER = REPOSITORY_ROOT / "grid/stl_to_gmsh/run_pipe_geometry_hybrid_case.py"
if not RUNNER.is_file():
    raise FileNotFoundError(f"Shared pipe-geometry Hybrid runner does not exist: {RUNNER}")

if __name__ == "__main__":
    if "--geometry" not in sys.argv:
        sys.argv.extend(["--geometry", "s-bend"])
    runpy.run_path(str(RUNNER), run_name="__main__")
