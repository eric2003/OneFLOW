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
from circular_tee_occ import OPERATING_MODES
from grid.stl_import.cut_request import build_multi_plane_cut_request
from run_routes import (
    DEFAULT_MESH_SIZE, GENERIC_SOURCE_SURFACE_SIZE_CAP,
    GENERIC_SOURCE_TERMINAL_EXTENSION, build_parser,
)


class CircularTeeCutPlanePlacementTest(unittest.TestCase):
    def test_generic_route_uses_comparable_source_and_volume_mesh_scales(self):
        self.assertEqual(GENERIC_SOURCE_SURFACE_SIZE_CAP, 3.0)
        args = build_parser("generic_planar_cut").parse_args([
            "--case-directory", "case",
            "--gmsh", "gmsh",
        ])
        self.assertEqual(args.mesh_size, DEFAULT_MESH_SIZE)
        self.assertEqual(args.mesh_size, 3.0)
        self.assertEqual(GENERIC_SOURCE_TERMINAL_EXTENSION, 0.0)

    def test_planes_match_original_terminal_caps_without_extension(self):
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
        for mode, mapping in OPERATING_MODES.items():
            request = build_multi_plane_cut_request(
                planes,
                {name: (mapping[name][1], mapping[name][0])
                 for name in ("main_left", "main_right", "branch")},
                1.0e-8,
            )
            self.assertEqual(request["schema"], "oneflow.generic-multi-plane-cut-request")
            self.assertEqual(
                set(request["planes"][0]),
                {"name", "point", "normal", "keep_positive", "boundary"},
            )
            self.assertEqual(
                {plane["name"]: (
                    plane["boundary"]["subregion_name"],
                    plane["boundary"]["parent_region"],
                ) for plane in request["planes"]},
                {name: (mapping[name][1], mapping[name][0])
                 for name in ("main_left", "main_right", "branch")},
            )


if __name__ == "__main__":
    unittest.main()
