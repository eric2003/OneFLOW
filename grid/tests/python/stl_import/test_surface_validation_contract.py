"""Tests for the canonical STL cut plane/region-assignment contract."""
import unittest

from grid.stl_import.surface_validation import _expected_subregion_mapping


class SurfaceValidationContractTest(unittest.TestCase):
    def test_canonical_plane_boundary_records_supply_region_identity(self):
        planes = [
            {"name": "main_left", "point": [-1.0, 0.0, 0.0], "normal": [-1.0, 0.0, 0.0],
             "keep_positive": True, "boundary": {"subregion_name": "main_left_inflow", "parent_region": "inflow"}},
            {"name": "main_right", "point": [1.0, 0.0, 0.0], "normal": [1.0, 0.0, 0.0],
             "keep_positive": True, "boundary": {"subregion_name": "main_right_outflow", "parent_region": "outflow"}},
            {"name": "branch", "point": [0.0, 0.0, 1.0], "normal": [0.0, 0.0, 1.0],
             "keep_positive": True, "boundary": {"subregion_name": "branch_inflow", "parent_region": "inflow"}},
        ]
        self.assertEqual(
            _expected_subregion_mapping(planes, None),
            {"main_left_inflow": "inflow", "main_right_outflow": "outflow", "branch_inflow": "inflow"},
        )

    def test_explicit_region_assignment_argument_remains_a_compatibility_adapter(self):
        planes = [{"name": "left"}, {"name": "right"}]
        assignments = [
            {"plane_name": "left", "subregion_name": "left_in", "parent_region": "inflow"},
            {"plane_name": "right", "subregion_name": "right_out", "parent_region": "outflow"},
        ]
        self.assertEqual(
            _expected_subregion_mapping(planes, assignments),
            {"left_in": "inflow", "right_out": "outflow"},
        )

    def test_nested_boundary_records_must_cover_each_plane_once(self):
        planes = [
            {"name": "left", "boundary": {"subregion_name": "left_in", "parent_region": "inflow"}},
            {"name": "right"},
        ]
        with self.assertRaisesRegex(RuntimeError, "incomplete"):
            _expected_subregion_mapping(planes, None)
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
