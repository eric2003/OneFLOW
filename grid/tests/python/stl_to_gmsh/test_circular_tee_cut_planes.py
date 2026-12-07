"""Regression tests for circular T-junction Generic Planar Cut placement."""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
GEOMETRY = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/geometry/python"
ROUTE_RUNNER = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra"
for entry in (GEOMETRY, ROUTE_RUNNER):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from cut_planes import build_circular_tee_cut_planes
from run_routes import GENERIC_SOURCE_SURFACE_SIZE_CAP, build_parser


class CircularTeeCutPlanePlacementTest(unittest.TestCase):
    def test_generic_route_uses_comparable_source_and_volume_mesh_scales(self):
        self.assertEqual(GENERIC_SOURCE_SURFACE_SIZE_CAP, 0.75)
        args = build_parser("generic_planar_cut").parse_args([
            "--case-directory", "case",
            "--gmsh", "gmsh",
        ])
        self.assertEqual(args.mesh_size, 0.75)

    def test_planes_trim_only_the_extended_terminal_sections(self):
        planes = build_circular_tee_cut_planes()
        by_name = {plane["name"]: plane for plane in planes}

        self.assertEqual(set(by_name), {"main_left", "main_right", "branch"})
        self.assertEqual(by_name["main_left"]["point"], [-30.0, 0.0, 0.0])
        self.assertEqual(by_name["main_right"]["point"], [30.0, 0.0, 0.0])
        self.assertEqual(by_name["branch"]["point"], [0.0, 0.0, 40.0])

        self.assertEqual(by_name["main_left"]["normal"], [1.0, 0.0, 0.0])
        self.assertEqual(by_name["main_right"]["normal"], [1.0, 0.0, 0.0])
        self.assertEqual(by_name["branch"]["normal"], [0.0, 0.0, 1.0])

        self.assertTrue(by_name["main_left"]["keep_positive"])
        self.assertFalse(by_name["main_right"]["keep_positive"])
        self.assertFalse(by_name["branch"]["keep_positive"])


if __name__ == "__main__":
    unittest.main()
