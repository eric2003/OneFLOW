"""Tests for the same-scale circular T-junction comparison geometry."""
from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
GEOMETRY = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/geometry/python"
OCC_PATH = GEOMETRY / "circular_tee_occ.py"
MANUAL_PATH = GEOMETRY / "generate_circular_tee_manual.py"


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class CircularTeeComparisonGeometryTest(unittest.TestCase):
    def test_occ_geometry_matches_square_reference_envelope_and_uses_cylinders(self):
        module = load_module("oneflow_circular_tee_occ", OCC_PATH)
        geo = module.geo_text(0.75, "main_left_branch_inlets", preserve_ports=False)
        self.assertIn("Cylinder(1) = {-2.0, 0, 0, 4.0, 0, 0, 0.5};", geo)
        self.assertIn("Cylinder(2) = {0, 0, 0.0, 0, 0, 2.5, 0.5};", geo)
        self.assertIn('Physical Surface("main_left_inflow"', geo)
        self.assertIn('Physical Surface("branch_inflow"', geo)
        self.assertIn('Physical Surface("main_right_outflow"', geo)
        self.assertNotIn("Box(", geo)

    def test_manual_surface_uses_same_scale_dimensions_and_is_closed(self):
        module = load_module("oneflow_circular_tee_manual", MANUAL_PATH)
        with tempfile.TemporaryDirectory() as directory:
            result = module.generate_surface(
                Path(directory), 0.08, "main_left_branch_inlets"
            )
            manifest = json.loads(
                result["geometry_manifest"].read_text(encoding="utf-8")
            )
            self.assertEqual(manifest["geometry_variant"], "circular_duct")
            self.assertEqual(
                manifest["parameters"]["main_pipe_diameter"], 1.0
            )
            self.assertEqual(
                manifest["parameters"]["branch_pipe_diameter"], 1.0
            )
            self.assertEqual(manifest["parameters"]["main_length"], 4.0)
            self.assertEqual(
                manifest["parameters"]["branch_extension_above_main"], 2.0
            )
            self.assertEqual(manifest["generator"]["surface_topology"]["euler_characteristic"], 2)
            self.assertGreater(manifest["surface"]["triangle_count"], 0)
            self.assertTrue(result["region_manifest"].is_file())

    def test_three_circular_comparison_routes_use_coarse_volume_mesh_size(self):
        benchmark = json.loads(
            (ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra/benchmark.json")
            .read_text(encoding="utf-8")
        )
        self.assertEqual(benchmark["meshing"]["initial_volume_mesh_size"], 0.75)
        self.assertEqual(benchmark["geometry"]["main_duct"]["length"], 4.0)
        self.assertEqual(benchmark["geometry"]["main_duct"]["diameter"], 1.0)
        self.assertEqual(
            benchmark["geometry"]["branch_duct"]["extension_above_main"], 2.0
        )
        self.assertEqual(benchmark["geometry"]["branch_duct"]["diameter"], 1.0)


if __name__ == "__main__":
    unittest.main()
