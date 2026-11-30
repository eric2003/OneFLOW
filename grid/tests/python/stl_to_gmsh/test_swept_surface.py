from __future__ import annotations

import math
import tempfile
import unittest
from pathlib import Path

from grid.stl_to_gmsh.swept_surface import build_swept_surface, inspect_swept_surface, write_binary_stl


class SweptSurfaceTest(unittest.TestCase):
    def _straight_stations(self, radii):
        return [((float(i),0.0,0.0),(1.0,0.0,0.0),(0.0,1.0,0.0),r)
                for i,r in enumerate(radii)]

    def test_constant_radius_straight_duct_is_closed_and_oriented(self):
        vertices,faces,labels = build_swept_surface(self._straight_stations([0.5,0.5,0.5]))
        report = inspect_swept_surface(vertices,faces)
        self.assertTrue(report["watertight"],report)
        self.assertEqual(report["connected_component_count"],1)
        self.assertEqual(report["boundary_or_nonmanifold_edge_count"],0)
        self.assertEqual(report["inconsistently_oriented_edge_count"],0)
        self.assertEqual(report["degenerate_triangle_count"],0)
        self.assertGreater(report["signed_volume"],0.0)
        self.assertEqual(labels.count("inflow"),48)
        self.assertEqual(labels.count("outflow"),48)
        self.assertEqual(labels.count("wall"),2*2*48)

    def test_variable_radius_straight_diffuser_has_expected_end_sections(self):
        length = 4.0
        stations = []
        for i in range(9):
            x = length*i/8
            radius = 0.5+0.5*(1.0-math.cos(math.pi*x/length))/2.0
            stations.append(((x,0.0,0.0),(1.0,0.0,0.0),(0.0,1.0,0.0),radius))
        vertices,faces,_ = build_swept_surface(stations,64)
        report = inspect_swept_surface(vertices,faces)
        self.assertTrue(report["watertight"],report)
        self.assertGreater(report["signed_volume"],math.pi*0.5**2*length)
        self.assertAlmostEqual(math.hypot(vertices[0][1],vertices[0][2]),0.5,places=12)
        last = (len(stations)-1)*64
        self.assertAlmostEqual(math.hypot(vertices[last][1],vertices[last][2]),1.0,places=12)

    def test_curved_centerline_frames_are_supported(self):
        stations = [
            ((0.0,0.0,0.0),(1.0,0.0,0.0),(0.0,1.0,0.0),0.4),
            ((1.0,0.2,0.0),(0.8,0.6,0.0),(-0.6,0.8,0.0),0.5),
            ((1.5,0.8,0.0),(0.0,1.0,0.0),(-1.0,0.0,0.0),0.6),
        ]
        vertices,faces,_ = build_swept_surface(stations)
        self.assertTrue(inspect_swept_surface(vertices,faces)["watertight"])

    def test_invalid_radius_and_nonorthogonal_frame_are_rejected(self):
        with self.assertRaisesRegex(ValueError,"radius"):
            build_swept_surface(self._straight_stations([0.5,0.0]))
        bad = [((0,0,0),(1,0,0),(1,0,0),0.5),((1,0,0),(1,0,0),(0,1,0),0.5)]
        with self.assertRaisesRegex(ValueError,"orthogonal"):
            build_swept_surface(bad)

    def test_binary_stl_writer_emits_expected_triangle_count(self):
        vertices,faces,_ = build_swept_surface(self._straight_stations([0.5,0.5]))
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/"swept.stl"
            write_binary_stl(path,vertices,faces)
            self.assertEqual(path.stat().st_size,84+50*len(faces))


if __name__ == "__main__":
    unittest.main()
