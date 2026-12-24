#!/usr/bin/env python3
"""Python implementation entry point for stl_to_gmsh_rectangular_straight_diffuser_generic_planar_cut."""
from __future__ import annotations

import runpy
from pathlib import Path
import sys

REPOSITORY_ROOT = next(
    (parent for parent in Path(__file__).resolve().parents
     if (parent / "grid/case_catalog.json").is_file()),
    None,
)
if REPOSITORY_ROOT is None:
    raise RuntimeError("Cannot locate the OneFLOW repository root.")
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))
import grid  # noqa: F401 -- package initialization applies the shared runtime bootstrap
SOURCE_RUNNER = REPOSITORY_ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/generic_planar_cut/automatic_tetrahedra/run_case.py"
if not SOURCE_RUNNER.is_file():
    raise FileNotFoundError(f"Python route runner does not exist: {SOURCE_RUNNER}")

# Keep the established route runner as the single source of execution logic.
# This workspace-local entry point gives the Python implementation its own
# stable location without duplicating geometry or meshing behavior.
sys.argv[0] = str(SOURCE_RUNNER)
runpy.run_path(str(SOURCE_RUNNER), run_name="__main__")
