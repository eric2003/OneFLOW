from __future__ import annotations

import math
import tempfile
import unittest
from pathlib import Path

from grid.stl_to_gmsh.swept_surface import (
    build_swept_section_surface,
    build_swept_surface,
    inspect_swept_surface,
    write_binary_stl,
)


class SweptSurfaceTest(unittest.TestCase):
    def _straight_stations(self, radii):
        return [((float(i),0.0,0.0),(1.0,0.0,0.0),(0.0,1.0,0.0),r)
                for i,r in enumerate(radii)]

    def _curved_rectangular_stations(self):
        radius = 2.0
        height = 0.5
        stations = []
        for angle, width in ((0.0, 1.0), (math.pi / 4.0, 1.5), (math.pi / 2.0, 2.0)):
            center = (
                radius * math.sin(angle),
                radius * (1.0 - math.cos(angle)),
                0.0,
            )
            tangent = (math.cos(angle), math.sin(angle), 0.0)
            normal = (0.0, 0.0, 1.0)
            half_h, half_w = height / 2.0, width / 2.0
            perimeter = (
                (-half_h, -half_w),
                (half_h, -half_w),
                (half_h, half_w),
                (-half_h, half_w),
            )
            stations.append((center, tangent, normal, perimeter))
        return stations

    def test_constant_radius_straight_duct_is_closed_and_oriented(self):
        vertices,faces,labels = build_swept_surface(self._straight_stations([0.5,0.5,0.5]))
        report = inspect_swept_surface(vertices,faces)
        self.assertTrue(report["watertight"],report)
        self.assertEqual(report["connected_component_count"],1)
        self.assertEqual(report["boundary_or_nonmanifold_edge_count"],0)
        self.assertEqual(report["inconsistently_oriented_edge_count"],0)
        self.assertEqual(report["degenerate_triangle_count"],0)
        self.assertGreater(report["signed_volume"],0.0)
        self.assertEqual(labels.count("inflow"),46)  # 48 perimeter vertices triangulate to 46 cap faces
        self.assertEqual(labels.count("outflow"),46)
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

    def test_curved_variable_width_rectangle_reuses_sweep_topology(self):
        stations = self._curved_rectangular_stations()
        vertices, faces, labels = build_swept_section_surface(stations)
        report = inspect_swept_surface(vertices, faces)
        self.assertTrue(report["watertight"], report)
        self.assertEqual(report["connected_component_count"], 1)
        self.assertEqual(report["boundary_or_nonmanifold_edge_count"], 0)
        self.assertEqual(report["inconsistently_oriented_edge_count"], 0)
        self.assertEqual(report["degenerate_triangle_count"], 0)
        self.assertGreater(report["signed_volume"], 0.0)
        self.assertEqual(labels.count("wall"), (len(stations) - 1) * 4 * 2)
        self.assertEqual(labels.count("inflow"), 2)  # A four-vertex cap has two triangles
        self.assertEqual(labels.count("outflow"), 2)

        # The local height stays fixed while the width expands from 1 to 2.
        for station_index, expected_width in ((0, 1.0), (2, 2.0)):
            center, _tangent, normal, _section = stations[station_index]
            tangent = stations[station_index][1]
            binormal = (
                tangent[1] * normal[2] - tangent[2] * normal[1],
                tangent[2] * normal[0] - tangent[0] * normal[2],
                tangent[0] * normal[1] - tangent[1] * normal[0],
            )
            ring = vertices[station_index * 4:(station_index + 1) * 4]
            local_height = []
            local_width = []
            for point in ring:
                delta = tuple(point[i] - center[i] for i in range(3))
                local_height.append(abs(sum(delta[i] * normal[i] for i in range(3))))
                local_width.append(abs(sum(delta[i] * binormal[i] for i in range(3))))
            self.assertTrue(all(math.isclose(value, 0.25, abs_tol=1.0e-12)
                                for value in local_height))
            self.assertTrue(all(math.isclose(value, expected_width / 2.0, abs_tol=1.0e-12)
                                for value in local_width))

    def test_hexagonal_section_uses_the_same_polygon_sweep_kernel(self):
        section = tuple(
            (math.cos(2.0 * math.pi * index / 6),
             math.sin(2.0 * math.pi * index / 6))
            for index in range(6)
        )
        stations = [
            ((float(x), 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0), section)
            for x in (0.0, 1.0)
        ]
        vertices, faces, labels = build_swept_section_surface(stations)
        report = inspect_swept_surface(vertices, faces)
        self.assertTrue(report["watertight"], report)
        self.assertEqual(report["boundary_or_nonmanifold_edge_count"], 0)
        self.assertGreater(report["signed_volume"], 0.0)
        self.assertEqual(labels.count("wall"), 12)
        self.assertEqual(labels.count("inflow"), 4)
        self.assertEqual(labels.count("outflow"), 4)

    def test_polygon_sweep_rejects_inconsistent_section_topology(self):
        stations = self._curved_rectangular_stations()
        stations[1] = (*stations[1][:3], stations[1][3][:-1])
        with self.assertRaisesRegex(ValueError, "same section vertex count"):
            build_swept_section_surface(stations)

    def test_polygon_sweep_rejects_zero_area_section(self):
        stations = [
            ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0),
             ((0.0, 0.0), (0.0, 1.0), (0.0, 2.0))),
            ((1.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0),
             ((0.0, 0.0), (0.0, 1.0), (0.0, 2.0))),
        ]
        with self.assertRaisesRegex(ValueError, "non-zero area"):
            build_swept_section_surface(stations)

    def test_invalid_radius_and_nonorthogonal_frame_are_rejected(self):
        with self.assertRaisesRegex(ValueError,"radius"):
            build_swept_surface(self._straight_stations([0.5,0.0]))
        bad = [((0,0,0),(1,0,0),(1,0,0),0.5),((1,0,0),(1,0,0),(0,1,0),0.5)]
        with self.assertRaisesRegex(ValueError,"orthogonal"):
            build_swept_surface(bad)

    def test_polygon_sweep_rejects_collapsed_intermediate_section(self):
        stations = self._curved_rectangular_stations()
        stations[1] = (
            stations[1][0], stations[1][1], stations[1][2],
            ((0.0, 0.0), (0.0, 0.0), (0.0, 0.0), (0.0, 0.0)),
        )
        with self.assertRaisesRegex(ValueError, "Station 1 section perimeter"):
            build_swept_section_surface(stations)

    def test_polygon_sweep_supports_concave_section_without_an_interior_vertex_mean(self):
        # The arithmetic mean of these six vertices is (4/3, 4/3), which lies
        # in the missing upper-right quadrant, outside this L-shaped section.
        section = ((0.0, 0.0), (3.0, 0.0), (3.0, 1.0),
                   (1.0, 1.0), (1.0, 3.0), (0.0, 3.0))
        stations = [
            ((float(x), 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0), section)
            for x in (0.0, 1.0, 2.0)
        ]
        vertices, faces, labels = build_swept_section_surface(stations)
        report = inspect_swept_surface(vertices, faces)
        self.assertTrue(report["watertight"], report)
        self.assertEqual(report["connected_component_count"], 1)
        self.assertEqual(report["boundary_or_nonmanifold_edge_count"], 0)
        self.assertEqual(report["degenerate_triangle_count"], 0)
        self.assertGreater(report["signed_volume"], 0.0)
        self.assertEqual(labels.count("inflow"), len(section) - 2)
        self.assertEqual(labels.count("outflow"), len(section) - 2)
        self.assertEqual(labels.count("wall"), 2 * len(section) * 2)

    def test_polygon_sweep_rejects_self_intersecting_section(self):
        section = ((0.0, 0.0), (2.0, 2.0), (0.0, 2.0),
                   (2.0, 0.0), (3.0, 1.0))
        stations = [
            ((float(x), 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0), section)
            for x in (0.0, 1.0)
        ]
        with self.assertRaisesRegex(ValueError, "simple non-self-intersecting"):
            build_swept_section_surface(stations)

    def test_polygon_sweep_rejects_section_winding_flip(self):
        stations = self._curved_rectangular_stations()
        stations[1] = (*stations[1][:3], tuple(reversed(stations[1][3])))
        with self.assertRaisesRegex(ValueError, "consistent perimeter winding"):
            build_swept_section_surface(stations)

    def test_binary_stl_writer_emits_expected_triangle_count(self):
        vertices,faces,_ = build_swept_surface(self._straight_stations([0.5,0.5]))
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/"swept.stl"
            write_binary_stl(path,vertices,faces)
            self.assertEqual(path.stat().st_size,84+50*len(faces))


if __name__ == "__main__":
    unittest.main()
