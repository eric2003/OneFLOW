from __future__ import annotations

import unittest

from grid.stl_to_gmsh.mesh_validation import validate_mesh_summary

GROUPS = {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")}


def valid_summary() -> dict:
    return {
        "physical_groups": [
            {"dimension": dimension, "name": name, "element_count": 12}
            for dimension, name in GROUPS
        ],
        "tetrahedron_elements": 24,
        "triangle_elements": 48,
    }


class MeshValidationTests(unittest.TestCase):
    def test_accepts_expected_groups_and_element_families(self):
        summary = valid_summary()
        self.assertIs(validate_mesh_summary(summary, GROUPS), summary)

    def test_rejects_missing_physical_group(self):
        summary = valid_summary()
        summary["physical_groups"].pop()
        with self.assertRaisesRegex(RuntimeError, "Physical Groups"):
            validate_mesh_summary(summary, GROUPS)

    def test_rejects_empty_physical_group(self):
        summary = valid_summary()
        summary["physical_groups"][0]["element_count"] = 0
        with self.assertRaisesRegex(RuntimeError, "contain no elements"):
            validate_mesh_summary(summary, GROUPS)

    def test_rejects_missing_tetrahedra(self):
        summary = valid_summary()
        summary["tetrahedron_elements"] = 0
        with self.assertRaisesRegex(RuntimeError, "TETRA_4"):
            validate_mesh_summary(summary, GROUPS)

    def test_rejects_missing_boundary_triangles(self):
        summary = valid_summary()
        summary["triangle_elements"] = 0
        with self.assertRaisesRegex(RuntimeError, "TRI_3"):
            validate_mesh_summary(summary, GROUPS)

    def test_can_disable_boundary_triangle_requirement_explicitly(self):
        summary = valid_summary()
        summary["triangle_elements"] = 0
        self.assertIs(
            validate_mesh_summary(
                summary, GROUPS, require_boundary_triangles=False
            ),
            summary,
        )


if __name__ == "__main__":
    unittest.main()
