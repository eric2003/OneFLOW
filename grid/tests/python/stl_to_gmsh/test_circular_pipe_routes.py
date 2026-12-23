"""Structural tests for the four independent circular-pipe Python routes."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[4]
AUTO = ROOT / "grid/stl_to_gmsh/3d/circular_pipe/automatic_tetrahedra"
RUNNER_PATH = AUTO / "run_circular_pipe_python_route.py"
SPEC = importlib.util.spec_from_file_location("oneflow_circular_pipe_python_routes_test", RUNNER_PATH)
assert SPEC and SPEC.loader
RUNNER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(RUNNER)


class CircularPipePythonRoutesTest(unittest.TestCase):
    def test_four_python_routes_have_independent_entrypoints(self):
        self.assertEqual(
            set(RUNNER.ROUTES),
            {"manual_stl", "occ_native", "occ_to_stl", "generic_planar_cut"},
        )
        for route in RUNNER.ROUTES:
            entry = AUTO / route / "python" / "run_case.py"
            self.assertTrue(entry.is_file(), str(entry))
            self.assertTrue((AUTO / route / "expected.json").is_file(), route)
            self.assertTrue((AUTO / route / "README.md").is_file(), route)
            source = entry.read_text(encoding="utf-8")
            self.assertIn("spec_from_file_location", source)
            self.assertIn(f'RUNNER.main("{route}")', source)

    def test_occ_geometry_declares_all_required_physical_groups(self):
        geo = RUNNER._occ_geo(0.5, 3.0, 0.2, 4.1)
        for declaration in (
            'Physical Surface("wall", 1)',
            'Physical Surface("inflow", 2)',
            'Physical Surface("outflow", 3)',
            'Physical Volume("fluid_domain", 1)',
        ):
            self.assertIn(declaration, geo)
        self.assertIn("Cylinder(1)", geo)
        self.assertIn("Mesh.MshFileVersion = 4.1", geo)

    def test_catalog_registers_all_four_python_routes(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        ids = {case["id"] for case in catalog["cases"]}
        expected = {
            "stl_to_gmsh_circular_pipe",
            "stl_to_gmsh_circular_pipe_occ_native",
            "stl_to_gmsh_circular_pipe_occ_to_stl",
            "stl_to_gmsh_circular_pipe_generic_planar_cut",
        }
        self.assertTrue(expected <= ids)
        for case_id in expected:
            case = next(item for item in catalog["cases"] if item["id"] == case_id)
            self.assertEqual(case["execution"]["implementations"][0]["kind"], "python")

    def test_lifecycle_does_not_claim_unverified_or_cpp_complete(self):
        lifecycle = json.loads(
            (AUTO / "case-lifecycle.json").read_text(encoding="utf-8")
        )
        self.assertEqual(len(lifecycle["routes"]), 4)
        for route in lifecycle["routes"]:
            self.assertEqual(route["implementations"]["python"]["verification_status"], "not_run")
            self.assertEqual(route["implementations"]["hybrid"]["status"], "not_started")
            self.assertEqual(route["implementations"]["cpp"]["status"], "not_started")


if __name__ == "__main__":
    unittest.main()
