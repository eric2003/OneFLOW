"""Safety and geometry-contract tests for the isolated pipe-tee cross-over tool."""
from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[4]
SCRIPT = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/experiments/cross_over/run_cross_over.py"
)
SPEC = importlib.util.spec_from_file_location("pipe_tee_cross_over_experiment", SCRIPT)
if SPEC is None or SPEC.loader is None:
    raise ImportError(f"Cannot load cross-over experiment script: {SCRIPT}")
EXPERIMENT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(EXPERIMENT)


class PipeTeeCrossOverExperimentTest(unittest.TestCase):
    def test_target_geometry_dimensions_remain_distinct_and_unchanged(self):
        circular = EXPERIMENT._geometry("circular_duct")
        oecd = EXPERIMENT._geometry("oecd_nea_vattenfall")

        self.assertEqual(circular["main_diameter"], 1.0)
        self.assertEqual(circular["branch_diameter"], 1.0)
        self.assertEqual(circular["main_left"], 2.0)
        self.assertEqual(circular["main_right"], 2.0)
        self.assertEqual(circular["branch_end"], 2.5)

        self.assertEqual(oecd["main_diameter"], 0.14)
        self.assertEqual(oecd["branch_diameter"], 0.10)
        self.assertEqual(oecd["main_left"], 1.22)
        self.assertEqual(oecd["main_right"], 1.22)
        self.assertEqual(oecd["branch_end"], 0.693)

    def test_each_method_keeps_its_own_surface_group_contract(self):
        geometry = EXPERIMENT._geometry("oecd_nea_vattenfall")
        circular_geo = EXPERIMENT._geo_text(geometry, "circular")
        oecd_geo = EXPERIMENT._geo_text(geometry, "oecd")

        self.assertIn('Physical Surface("main_left", 2)', circular_geo)
        self.assertIn('Physical Surface("main_right", 3)', circular_geo)
        self.assertIn('Physical Surface("branch", 4)', circular_geo)

        self.assertIn('Physical Surface("main_inflow", 2)', oecd_geo)
        self.assertIn('Physical Surface("outflow", 3)', oecd_geo)
        self.assertIn('Physical Surface("branch_inflow", 4)', oecd_geo)

    def test_mesh_resolution_is_scaled_to_target_geometry_not_shared_as_absolute_value(self):
        circular = EXPERIMENT._geometry("circular_duct")
        oecd = EXPERIMENT._geometry("oecd_nea_vattenfall")

        self.assertAlmostEqual(circular["mesh_size"] / circular["main_diameter"], 0.35)
        self.assertAlmostEqual(oecd["mesh_size"] / oecd["main_diameter"], 0.35)
        self.assertEqual(EXPERIMENT._surface_mesh_size(circular, "circular"), 0.25)
        self.assertAlmostEqual(EXPERIMENT._surface_mesh_size(circular, "oecd"), 0.35)
        self.assertAlmostEqual(EXPERIMENT._surface_mesh_size(oecd, "circular"), 0.049)
        self.assertAlmostEqual(EXPERIMENT._surface_mesh_size(oecd, "oecd"), 0.049)

    def test_circular_method_selector_tolerance_scales_for_small_target_geometry(self):
        geometry = EXPERIMENT._geometry("oecd_nea_vattenfall")
        geo = EXPERIMENT._geo_text(geometry, "circular")
        expected_eps = max(1.0e-7, EXPERIMENT._surface_mesh_size(geometry, "circular") * 1.0e-3)
        self.assertIn(f"{-geometry['main_left'] - expected_eps:.12g}", geo)
        self.assertIn(f"{geometry['branch_end'] + expected_eps:.12g}", geo)
        self.assertGreater(expected_eps, 1.0e-7)

    def test_all_generated_geo_variants_preserve_target_cylinder_dimensions(self):
        for geometry_id in ("circular_duct", "oecd_nea_vattenfall"):
            geometry = EXPERIMENT._geometry(geometry_id)
            for strategy in ("circular", "oecd"):
                geo = EXPERIMENT._geo_text(geometry, strategy)
                self.assertIn(f'{geometry["main_diameter"] / 2.0:.12g}', geo)
                self.assertIn(f'{geometry["branch_diameter"] / 2.0:.12g}', geo)
                self.assertIn(f'{geometry["branch_end"]:.12g}', geo)
                self.assertIn('Physical Volume("fluid_domain", 1)', geo)


if __name__ == "__main__":
    unittest.main()
