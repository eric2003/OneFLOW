"""Tests for geometry-neutral open-surface boundary and cap reconstruction."""
from __future__ import annotations

import unittest

from grid.stl_import.surface_remesh import (
    SurfaceRemeshError,
    extract_boundary_loops,
    match_boundary_loops_to_planes,
    validate_planar_loop,
)


def _open_square():
    a, b, c, d = (0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.)
    # Two triangles form a planar patch with a single closed boundary loop.
    return [(a, b, c), (a, c, d)]


class SurfaceRemeshTopologyTest(unittest.TestCase):
    def test_extracts_one_closed_boundary_loop(self):
        loops = extract_boundary_loops(_open_square(), 1.0e-9)
        self.assertEqual(len(loops), 1)
        self.assertEqual(len(loops[0]), 4)

    def test_matches_oblique_cut_plane_without_axis_aligned_bbox_assumptions(self):
        # A square in the plane x + y + z = 1.
        loop = [
            (1., 0., 0.), (0.5, 0.5, 0.), (0., 1., 0.),
            (0., 0.5, 0.5), (0., 0., 1.), (0.5, 0., 0.5),
        ]
        plane = {"name": "oblique_port", "point": [1., 0., 0.], "normal": [1., 1., 1.]}
        matched = match_boundary_loops_to_planes([loop], [plane], 1.0e-9)
        self.assertEqual(matched["oblique_port"], loop)
        report = validate_planar_loop(loop, plane, 1.0e-9)
        self.assertEqual(report["plane"], "oblique_port")
        self.assertGreater(report["projected_area"], 0.0)

    def test_rejects_boundary_loop_not_on_requested_plane(self):
        loop = [(0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.)]
        plane = {"name": "wrong", "point": [0., 0., 1.], "normal": [0., 0., 1.]}
        with self.assertRaisesRegex(SurfaceRemeshError, "matches 0 boundary loops"):
            match_boundary_loops_to_planes([loop], [plane], 1.0e-8)

    def test_rejects_branched_boundary(self):
        triangles = [
            ((0., 0., 0.), (1., 0., 0.), (0., 1., 0.)),
            ((0., 0., 0.), (0., 1., 0.), (-1., 0., 0.)),
            ((0., 0., 0.), (-1., 0., 0.), (0., -1., 0.)),
        ]
        with self.assertRaisesRegex(SurfaceRemeshError, "branched"):
            extract_boundary_loops(triangles, 1.0e-9)

    def test_rejects_duplicate_plane_assignment_ambiguity(self):
        loop = [(0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.)]
        planes = [
            {"name": "first", "point": [0., 0., 0.], "normal": [0., 0., 1.]},
            {"name": "second", "point": [0., 0., 0.], "normal": [0., 0., 2.]},
        ]
        with self.assertRaisesRegex(SurfaceRemeshError, "matches 1 boundary loops"):
            match_boundary_loops_to_planes([loop], planes, 1.0e-8)


if __name__ == "__main__":
    unittest.main()
