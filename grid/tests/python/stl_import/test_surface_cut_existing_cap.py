"""Focused topology tests for reusing coincident source STL caps."""
from __future__ import annotations

import unittest

from grid.stl_import.surface_cut import _find_existing_cap
from grid.stl_import.surface import StlGeometryError


def _square_shell(*, include_both_cap_triangles: bool = True):
    a = (0.0, 0.0, 0.0)
    b = (1.0, 0.0, 0.0)
    c = (1.0, 1.0, 0.0)
    d = (0.0, 1.0, 0.0)
    upper = {
        "a": (0.0, 0.0, 1.0),
        "b": (1.0, 0.0, 1.0),
        "c": (1.0, 1.0, 1.0),
        "d": (0.0, 1.0, 1.0),
    }
    cap = [(a, b, c), (a, c, d)]
    if not include_both_cap_triangles:
        cap = cap[:1]
    side = [
        (a, upper["a"], upper["b"]), (a, upper["b"], b),
        (b, upper["b"], upper["c"]), (b, upper["c"], c),
        (c, upper["c"], upper["d"]), (c, upper["d"], d),
        (d, upper["d"], upper["a"]), (d, upper["a"], a),
    ]
    return [*cap, *side]


class ExistingSourceCapTest(unittest.TestCase):
    def test_reuses_complete_coplanar_cap_with_matching_sidewall_boundary(self):
        triangles = _square_shell()
        reused = _find_existing_cap(
            triangles,
            origin=(0.0, 0.0, 0.0),
            normal=(0.0, 0.0, 1.0),
            outward_normal=(0.0, 0.0, 1.0),
            tolerance=1.0e-9,
            label="test",
        )
        self.assertEqual(reused, {0, 1})

    def test_rejects_partial_coplanar_patch_and_reports_edge_differences(self):
        triangles = _square_shell(include_both_cap_triangles=False)
        with self.assertRaises(StlGeometryError) as caught:
            _find_existing_cap(
                triangles,
                origin=(0.0, 0.0, 0.0),
                normal=(0.0, 0.0, 1.0),
                outward_normal=(0.0, 0.0, 1.0),
                tolerance=1.0e-9,
                label="test",
            )

        message = str(caught.exception)
        self.assertIn("cap_boundary_edges=3", message)
        self.assertIn("shared_side_boundary_edges=4", message)
        self.assertIn("cap_only_edges=1", message)
        self.assertIn("side_only_edges=2", message)


if __name__ == "__main__":
    unittest.main()
