"""Regression tests for the configuration-driven rectangular diffuser kernel."""
from __future__ import annotations

import copy
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MODULE_PATH = (
    ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/"
    "rectangular_straight_diffuser/geometry/python/rectangular_diffuser.py"
)
SPEC = importlib.util.spec_from_file_location("oneflow_rectangular_diffuser", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC is not None and SPEC.loader is not None
SPEC.loader.exec_module(MODULE)
CONFIG_DIR = MODULE_PATH.parents[1] / "configs"


class RectangularDiffuserGeometryTest(unittest.TestCase):
    def load(self, name="generic.json"):
        return MODULE.load_config(CONFIG_DIR / name)

    def test_both_configurations_use_the_same_station_contract(self):
        generic = self.load()
        literature = self.load("cherry_2008_diffuser_1.json")
        self.assertEqual(generic["geometry"]["kind"], literature["geometry"]["kind"])
        self.assertEqual(len(MODULE.sample_stations(generic)), 41)
        self.assertEqual(len(MODULE.sample_stations(literature)), 41)
        self.assertEqual(literature["provenance"]["kind"], "literature_geometry")

    def test_generic_profile_has_readable_inlet_and_outlet_dimensions(self):
        config = self.load()
        first, last = config["geometry"]["stations"][0], config["geometry"]["stations"][-1]
        self.assertAlmostEqual(first["y_max"] - first["y_min"], 0.04)
        self.assertAlmostEqual(first["z_max"] - first["z_min"], 0.02)
        self.assertAlmostEqual(last["y_max"] - last["y_min"], 0.08)
        self.assertAlmostEqual(last["z_max"] - last["z_min"], 0.04)

    def test_analytic_volume_is_positive_and_occ_uses_same_station_sampling(self):
        config = self.load()
        self.assertGreater(MODULE.analytic_volume(config), 0.0)
        geo = MODULE.build_occ_geo(config, 0.005)
        self.assertIn("ThruSections(1)", geo)
        for group in ('Physical Surface("wall"', 'Physical Surface("inflow"',
                      'Physical Surface("outflow"', 'Physical Volume("fluid_domain"'):
            self.assertIn(group, geo)

    def test_generated_stl_is_closed_and_has_named_boundary_regions(self):
        config_path = CONFIG_DIR / "generic.json"
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "generic" / "rectangular_diffuser.stl"
            report = MODULE.generate_stl(config_path, output)
            self.assertTrue(output.is_file())
            self.assertTrue(Path(report["manifest"]).is_file())
            self.assertTrue(Path(report["region_manifest"]).is_file())
            self.assertTrue(report["surface"]["watertight"])
            self.assertEqual(set(report["region_triangle_counts"]), {"wall", "inflow", "outflow"})
            self.assertTrue(all(count > 0 for count in report["region_triangle_counts"].values()))

    def test_invalid_station_order_and_collapsed_sections_are_rejected(self):
        config = copy.deepcopy(self.load())
        config["geometry"]["stations"][1]["x"] = config["geometry"]["stations"][0]["x"]
        with self.assertRaisesRegex(ValueError, "strictly increasing"):
            MODULE.validate_config(config)
        config = copy.deepcopy(self.load())
        config["geometry"]["stations"][0]["y_max"] = config["geometry"]["stations"][0]["y_min"]
        with self.assertRaisesRegex(ValueError, "positive width and height"):
            MODULE.validate_config(config)


if __name__ == "__main__":
    unittest.main()
