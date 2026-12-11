from __future__ import annotations

import importlib.util
import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[4]
SCRIPT = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
    "automatic_tetrahedra/run_pipe_tee_manual_stl_case.py"
)
SPEC = importlib.util.spec_from_file_location("run_pipe_tee_manual_stl_case", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


class OecdPipeTeeManualStlTest(unittest.TestCase):
    def test_manual_stl_alias_calls_the_python_occ_to_stl_route(self):
        case_directory = Path("temporary-case")
        with mock.patch.object(
            MODULE, "_run_python_case", return_value=Path("mesh.msh")
        ) as run_python:
            result = MODULE.run_case(
                case_directory,
                "gmsh",
                volume_mesh_size=0.04,
                source_surface_mesh_size=0.03,
                operating_mode="main_inlets",
            )
        self.assertEqual(result, Path("mesh.msh"))
        run_python.assert_called_once_with(
            case_directory,
            gmsh="gmsh",
            volume_mesh_size=0.04,
            source_surface_mesh_size=0.03,
            operating_mode="main_inlets",
            meshing_route="stl",
        )

    @unittest.skipUnless(
        shutil.which("gmsh") or shutil.which("gmsh.exe"),
        "Gmsh is required for the OCC-to-STL alias volume-mesh integration test",
    )
    def test_manual_stl_alias_generates_the_occ_to_stl_mesh(self):
        from grid.stl_to_gmsh.converter import inspect_msh4
        from grid.stl_import.reader import read_stl

        with tempfile.TemporaryDirectory() as temporary:
            mesh = MODULE.run_case(
                Path(temporary),
                shutil.which("gmsh") or shutil.which("gmsh.exe"),
                0.04,
                "main_inlets",
            )
            summary = inspect_msh4(mesh)
            source_stl = Path(temporary) / "input" / "pipe_tee_oecd_nea_vattenfall.stl"
            self.assertTrue(source_stl.is_file())
            self.assertGreater(len(read_stl(source_stl)), 0)
            self.assertGreater(summary["tetrahedron_elements"], 0)
            groups = {
                (item["dimension"], item["name"])
                for item in summary["physical_groups"]
            }
            self.assertEqual(groups, {
                (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain"),
            })
            geometry = json.loads(
                source_stl.with_suffix(".geometry.json").read_text(encoding="utf-8")
            )
            self.assertEqual(geometry["geometry"], "pipe_tee_oecd_nea_vattenfall")
            source_geo = source_stl.with_suffix(".geo").read_text(encoding="ascii")
            self.assertIn("BooleanUnion", source_geo)
            report = json.loads(
                mesh.with_suffix(".report.json").read_text(encoding="utf-8")
            )
            self.assertTrue(report["validated"], report)


if __name__ == "__main__":
    unittest.main()
