from __future__ import annotations

import importlib.util
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[4]
MANUAL_RUNNER = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/"
    "automatic_tetrahedra/manual_stl/python/run_case.py"
)
SPEC = importlib.util.spec_from_file_location("crawford_manual_stl_alias", MANUAL_RUNNER)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError("Cannot load Crawford Manual STL alias runner")
MANUAL = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MANUAL
SPEC.loader.exec_module(MANUAL)


class CrawfordManualStlAliasTests(unittest.TestCase):
    def test_manual_stl_delegates_to_shared_occ_to_stl_pipeline(self):
        workspace = Path("external-workspace")
        with patch.object(MANUAL, "run_occ_to_stl", return_value=workspace / "mesh.msh") as run:
            result = MANUAL.run_case(
                workspace, "gmsh-test", "dividing", 2.5, 4.0, 45.0
            )
        self.assertEqual(result, workspace / "mesh.msh")
        run.assert_called_once_with(
            workspace,
            "gmsh-test",
            4.0,
            "dividing",
            45.0,
            refresh_events=True,
            route="manual_stl",
        )

    def test_combining_uses_the_same_shared_pipeline(self):
        workspace = Path("external-workspace")
        with patch.object(MANUAL, "run_occ_to_stl", return_value=workspace / "mesh.msh") as run:
            MANUAL.run_case(workspace, "gmsh-test", "combining", 3.0, 6.0, 60.0)
        run.assert_called_once_with(
            workspace,
            "gmsh-test",
            6.0,
            "combining",
            60.0,
            refresh_events=True,
            route="manual_stl",
        )


if __name__ == "__main__":
    unittest.main()
