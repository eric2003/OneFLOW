"""Tests for the canonical STL cut plane/region-assignment contract."""
import unittest

from grid.stl_import.surface_validation import _expected_subregion_mapping


class SurfaceValidationContractTest(unittest.TestCase):
    def test_canonical_plane_definitions_use_separate_region_assignments(self):
        planes = [
            {"name": "main_left", "point": [-1.0, 0.0, 0.0], "normal": [-1.0, 0.0, 0.0], "keep_positive": True},
            {"name": "main_right", "point": [1.0, 0.0, 0.0], "normal": [1.0, 0.0, 0.0], "keep_positive": True},
            {"name": "branch", "point": [0.0, 0.0, 1.0], "normal": [0.0, 0.0, 1.0], "keep_positive": True},
        ]
        assignments = [
            {"plane_name": "main_left", "subregion_name": "main_left_inflow", "parent_region": "inflow"},
            {"plane_name": "main_right", "subregion_name": "main_right_outflow", "parent_region": "outflow"},
            {"plane_name": "branch", "subregion_name": "branch_inflow", "parent_region": "inflow"},
        ]
        self.assertEqual(
            _expected_subregion_mapping(planes, assignments),
            {"main_left_inflow": "inflow", "main_right_outflow": "outflow", "branch_inflow": "inflow"},
        )
        self.assertTrue(all("subregion" not in plane and "parent_region" not in plane for plane in planes))

    def test_canonical_region_assignments_must_cover_each_plane_once(self):
        planes = [{"name": "left"}, {"name": "right"}]
        assignments = [{"plane_name": "left", "subregion_name": "left_in", "parent_region": "inflow"}]
        with self.assertRaisesRegex(RuntimeError, "incomplete"):
            _expected_subregion_mapping(planes, assignments)

    def test_legacy_combined_plane_records_remain_supported_by_adapter(self):
        planes = [
            {"name": "left", "subregion": "left_in", "parent_region": "inflow"},
            {"name": "right", "subregion": "right_out", "parent_region": "outflow"},
        ]
        self.assertEqual(
            _expected_subregion_mapping(planes, None),
            {"left_in": "inflow", "right_out": "outflow"},
        )


if __name__ == "__main__":
    unittest.main()
