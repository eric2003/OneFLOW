"""Tests for the isolated horizontal-cylinder STL diagnostic fixture."""
from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
SCRIPT = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/parametrization"
    / "diagnose_horizontal_cylinder.py"
)
SPEC = importlib.util.spec_from_file_location("oneflow_horizontal_cylinder_diagnostic", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class HorizontalCylinderDiagnosticTest(unittest.TestCase):
    def test_engineering_scale_wall_is_one_manifold_surface_with_two_open_loops(self):
        with tempfile.TemporaryDirectory() as temporary:
            report = MODULE.generate_horizontal_cylinder_wall(
                Path(temporary), radius=70.0, half_length=1220.0,
                maximum_edge_length=30.0,
            )
            self.assertEqual(report["status"], "PASS", report)
            self.assertEqual(report["geometry"]["axis"], "X")
            self.assertEqual(report["geometry"]["radius"], 70.0)
            self.assertEqual(report["geometry"]["length"], 2440.0)
            self.assertEqual(report["topology"]["face_component_count"], 1)
            self.assertEqual(report["topology"]["boundary_component_count"], 2)
            self.assertTrue(report["topology"]["boundary_is_closed_loops"])
            self.assertEqual(report["topology"]["nonmanifold_edge_count"], 0)
            self.assertEqual(report["topology"]["duplicate_triangle_count"], 0)
            self.assertLessEqual(
                report["surface_statistics"]["edge_length"]["max"], 30.0 * (1.0 + 1.0e-6)
            )
            self.assertTrue(Path(report["stl"]).is_file())

    def test_invalid_discretization_is_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            with self.assertRaises(ValueError):
                MODULE.generate_horizontal_cylinder_wall(
                    Path(temporary), radius=70.0, half_length=1220.0,
                    maximum_edge_length=0.0,
                )


if __name__ == "__main__":
    unittest.main()
