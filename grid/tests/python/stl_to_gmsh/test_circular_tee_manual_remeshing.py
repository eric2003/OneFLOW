from __future__ import annotations

import importlib.util
import json
import os
import shutil
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
RUNNER_PATH = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/"
    "automatic_tetrahedra/run_circular_tee_manual_stl_case.py"
)
SPEC = importlib.util.spec_from_file_location("circular_tee_manual_stl_runner", RUNNER_PATH)
RUNNER = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(RUNNER)


class CircularTeeManualAliasTest(unittest.TestCase):
    def test_manual_stl_entry_is_documented_as_temporary_occ_to_stl_alias(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        case = next(
            item for item in catalog["cases"]
            if item["id"] == "stl_to_gmsh_pipe_tee_circular_duct_manual_stl"
        )
        provenance = case["geometry_provenance"]
        self.assertEqual(provenance["generator"], "Temporary alias of the OCC → STL route")
        self.assertIn("independent analytic Manual STL generator is deferred", provenance["notes"])
        self.assertIn("temporary OCC → STL alias", case["title"])

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1",
        "Set ONEFLOW_RUN_GMSH_TESTS=1 to run the circular Manual STL alias integration test",
    )
    def test_manual_stl_alias_uses_the_same_occ_to_stl_pipeline(self):
        gmsh = shutil.which("gmsh") or shutil.which("gmsh.exe")
        if not gmsh:
            self.skipTest("Gmsh executable is unavailable")
        from grid.stl_to_gmsh.converter import inspect_msh4

        with tempfile.TemporaryDirectory() as temporary:
            mesh = RUNNER.run_case(
                Path(temporary), gmsh, mesh_size=3.0, operating_mode="main_inlets"
            )
            report = json.loads(
                (Path(temporary) / "results" / "circular_tee.route-report.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual(report["route"], "manual_stl")
            self.assertEqual(report["geometry_source"], "occ_to_stl")
            self.assertEqual(report["geometry_input_policy"], "temporary_occ_to_stl_alias")
            self.assertEqual(
                report["surface_remeshing"]["region_surface_topology"], "reparametrize"
            )
            self.assertEqual(
                report["surface_remeshing"]["wall_remeshing_strategy"], None
            )
            self.assertEqual(
                report["surface_remeshing"]["effective_volume_mesh_size_min"], 3.0
            )
            self.assertEqual(
                report["surface_remeshing"]["effective_volume_mesh_size"], 3.0
            )
            self.assertIn(
                "OCC surface discretization/export + shared region-aware STL remesher",
                report["surface_remeshing"]["method"],
            )
            exported_surface = Path(report["surface_file"])
            self.assertTrue(exported_surface.is_file(), exported_surface)
            self.assertEqual(
                Path(report["surface_export"]["stl"]).resolve(),
                exported_surface.resolve(),
            )
            self.assertGreater(inspect_msh4(mesh)["tetrahedron_elements"], 0)


if __name__ == "__main__":
    unittest.main()
