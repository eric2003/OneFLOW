"""Behavioral checks for exact Y-junction port perimeter preservation."""
from __future__ import annotations

import math
import unittest

from grid.stl_import.port_topology import compare_port_boundary_topology


def _fan(count: int = 16, radius: float = 1.0):
    points = [
        (radius * math.cos(2.0 * math.pi * i / count),
         radius * math.sin(2.0 * math.pi * i / count), 0.0)
        for i in range(count)
    ]
    center = (0.0, 0.0, 0.0)
    return [
        (center, points[i], points[(i + 1) % count])
        for i in range(count)
    ]


class PortBoundaryTopologyTest(unittest.TestCase):
    def test_accepts_same_sixteen_vertex_boundary_with_different_fan_center(self):
        source = _fan()
        cut = [
            ((0.0, 0.0, 1.0e-8), triangle[1], triangle[2])
            for triangle in source
        ]
        report = compare_port_boundary_topology(
            source, cut, expected_vertex_count=16,
            relative_tolerance=1.0e-6,
        )
        self.assertTrue(report["passed"], report)
        self.assertEqual(report["cut_boundary_vertex_count"], 16)
        self.assertEqual(report["cut_boundary_edge_count"], 16)
        self.assertEqual(report["new_cut_boundary_edges"], [])
        self.assertEqual(report["missing_source_boundary_edges"], [])

    def test_rejects_a_new_perimeter_diagonal_even_when_vertex_count_is_sixteen(self):
        source = _fan()
        cut = list(source)
        # Split one perimeter edge with a new node. This creates two perimeter
        # edges that cannot be explained by the original 16-edge boundary.
        a = source[0][1]
        b = source[0][2]
        midpoint = tuple((a[i] + b[i]) * 0.5 for i in range(3))
        cut[0] = (source[0][0], a, midpoint)
        cut.append((source[0][0], midpoint, b))
        report = compare_port_boundary_topology(
            source, cut, expected_vertex_count=16,
            relative_tolerance=1.0e-6,
        )
        self.assertFalse(report["passed"])
        self.assertTrue(report["unmatched_cut_vertices"])
        self.assertTrue(report["missing_source_boundary_edges"])

    def test_rejects_non_sixteen_vertex_port(self):
        report = compare_port_boundary_topology(
            _fan(15), _fan(15), expected_vertex_count=16
        )
        self.assertFalse(report["passed"])
        self.assertEqual(report["cut_boundary_vertex_count"], 15)


if __name__ == "__main__":
    unittest.main()
