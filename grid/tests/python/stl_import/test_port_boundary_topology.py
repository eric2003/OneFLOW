"""Behavioral checks for preserving the geometric Y-junction port perimeter."""
from __future__ import annotations

import math
import unittest

from grid.stl_import.port_topology import (
    compare_port_boundary_topology,
    validate_cut_boundary_provenance,
)


def _boundary(count: int = 16, radius: float = 1.0):
    return [
        (radius * math.cos(2.0 * math.pi * i / count),
         radius * math.sin(2.0 * math.pi * i / count), 0.0)
        for i in range(count)
    ]


def _fan(points, center=(0.0, 0.0, 0.0)):
    return [
        (center, points[i], points[(i + 1) % len(points)])
        for i in range(len(points))
    ]


def _subdivided_boundary(points, *, offset=None):
    output = []
    for index, start in enumerate(points):
        end = points[(index + 1) % len(points)]
        midpoint = tuple((start[axis] + end[axis]) * 0.5 for axis in range(3))
        if offset is not None and index == 0:
            midpoint = tuple(midpoint[axis] + offset[axis] for axis in range(3))
        output.extend((start, midpoint))
    return output


class PortBoundaryTopologyTest(unittest.TestCase):
    def test_rejects_and_classifies_edge_subdivision_vertices(self):
        source_boundary = _boundary()
        source = _fan(source_boundary)
        cut_boundary = _subdivided_boundary(source_boundary)
        cut = _fan(cut_boundary, center=(0.0, 0.0, 1.0e-8))

        report = compare_port_boundary_topology(
            source, cut, expected_vertex_count=16, relative_tolerance=1.0e-6,
        )
        self.assertFalse(report["passed"], report)
        self.assertEqual(report["source_feature_vertex_count"], 16)
        self.assertEqual(report["cut_preserved_feature_vertex_count"], 16)
        self.assertEqual(report["cut_boundary_vertex_count"], 32)
        self.assertEqual(report["additional_boundary_vertex_count"], 16)
        self.assertEqual(report["edge_subdivision_vertex_count"], 16)
        self.assertEqual(report["off_perimeter_vertex_count"], 0)
        self.assertEqual(
            report["additional_boundary_vertices"],
            report["edge_subdivision_vertices"],
        )
        self.assertEqual(report["off_perimeter_vertices"], [])
        self.assertEqual(
            report["additional_boundary_vertex_count"],
            len(report["additional_boundary_vertices"]),
        )
        self.assertEqual(
            report["edge_subdivision_vertex_count"],
            len(report["edge_subdivision_vertices"]),
        )
        self.assertEqual(
            report["off_perimeter_vertex_count"],
            len(report["off_perimeter_vertices"]),
        )
        self.assertEqual(len(report["split_source_boundary_segments"]), 16)
        self.assertEqual(report["unexplained_cut_boundary_edges"], [])

    def test_rejects_boundary_point_off_original_segment(self):
        source_boundary = _boundary()
        source = _fan(source_boundary)
        cut_boundary = _subdivided_boundary(
            source_boundary, offset=(0.0, 0.0, 1.0e-3)
        )
        cut = _fan(cut_boundary)
        report = compare_port_boundary_topology(
            source, cut, expected_vertex_count=16, relative_tolerance=1.0e-6,
        )
        self.assertFalse(report["passed"])
        self.assertTrue(report["unmatched_cut_boundary_vertices"])
        self.assertTrue(report["unexplained_cut_boundary_edges"])

    def test_rejects_removed_original_feature_vertex(self):
        source_boundary = _boundary()
        source = _fan(source_boundary)
        changed_boundary = source_boundary[1:]
        cut = _fan(changed_boundary)
        report = compare_port_boundary_topology(
            source, cut, expected_vertex_count=16, relative_tolerance=1.0e-6,
        )
        self.assertFalse(report["passed"])
        self.assertEqual(len(report["missing_feature_vertices"]), 1)
        self.assertTrue(report["unexplained_cut_boundary_edges"])

    def test_rejects_source_port_with_fifteen_features(self):
        points = _boundary(15)
        report = compare_port_boundary_topology(
            _fan(points), _fan(points), expected_vertex_count=16,
        )
        self.assertFalse(report["passed"])
        self.assertEqual(report["source_feature_vertex_count"], 15)


    def test_accepts_additional_inset_vertices_with_source_edge_provenance(self):
        points=_boundary(20); boundary=[]
        source_edge_records = []
        for i,point in enumerate(points):
            following=points[(i+1)%len(points)]
            first_vertex_id = i * 2
            second_vertex_id = i * 2 + 1
            source_edge_records.append({
                "edge_id": i,
                "vertex_ids": [first_vertex_id, second_vertex_id],
            })
            boundary.append({"vertex_id":i+100,"point":[point[0],point[1],0.0],"origins":[{
                "kind":"edge_plane_intersection","intersected_edge_id":i,
                "source_edge_id":i,"plane_name":"leg_1",
                "parents":[
                    {"vertex_id":first_vertex_id,"point":list(point),"origins":[{"kind":"source_vertex","source_occurrence":[i,0]}]},
                    {"vertex_id":second_vertex_id,"point":list(following),"origins":[{"kind":"source_vertex","source_occurrence":[i,1]}]},
                ]}]})
        report=validate_cut_boundary_provenance(
            boundary,plane_name="leg_1",plane_point=(0,0,0),
            plane_normal=(0,0,1),tolerance=1.0e-6,
            source_edge_records=source_edge_records,
            source_edge_count=len(source_edge_records),
        )
        self.assertTrue(report["passed"],report); self.assertEqual(report["boundary_vertex_count"],20)
        self.assertEqual(report["root_provenance_kind_counts"],{"edge_plane_intersection":20})
        self.assertEqual(report["recursive_provenance_kind_counts"]["source_vertex"],40)

    def test_rejects_inset_boundary_vertex_without_source_edge_lineage(self):
        report=validate_cut_boundary_provenance([{"vertex_id":1,"point":[0,0,0],
            "origins":[{"kind":"triangle_interior_intersection","plane_name":"leg_1"}]}],
            plane_name="leg_1",plane_point=(0,0,0),plane_normal=(0,0,1),tolerance=1.0e-6)
        self.assertFalse(report["passed"])
        self.assertTrue(any("unsupported provenance kind" in error for error in report["errors"]))

    def test_rejects_inset_boundary_vertex_off_its_cut_plane(self):
        report=validate_cut_boundary_provenance([{"vertex_id":1,"point":[0,0,1.0e-3],"origins":[{
            "kind":"edge_plane_intersection","intersected_edge_id":7,"plane_name":"leg_1","parents":[
                {"vertex_id":2,"point":[0,0,-1],"origins":[{"kind":"source_vertex","source_occurrence":[0,0]}]},
                {"vertex_id":3,"point":[1,0,1],"origins":[{"kind":"source_vertex","source_occurrence":[0,1]}]}]}]}],
            plane_name="leg_1",plane_point=(0,0,0),plane_normal=(0,0,1),tolerance=1.0e-6)
        self.assertFalse(report["passed"])
        self.assertTrue(any("distance to leg_1" in error for error in report["errors"]))


if __name__ == "__main__":
    unittest.main()
