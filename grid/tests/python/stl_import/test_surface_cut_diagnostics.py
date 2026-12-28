"""Tests for scale-aware, non-mutating source/cut surface diagnostics."""
from __future__ import annotations

import unittest

from grid.stl_import.surface_cut_diagnostics import (
    build_cut_surface_diagnostics,
    build_surface_quality_report,
)


class SurfaceCutDiagnosticsTest(unittest.TestCase):
    def test_near_nodes_retain_ids_coordinates_and_adjacent_triangle_ids(self):
        triangles = [
            ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
            ((0.0, 1.0e-8, 0.0), (1.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
        ]
        report = build_surface_quality_report(
            triangles, relative_near_tolerance=1.0e-6
        )
        self.assertEqual(report["triangle_count"], 2)
        self.assertEqual(report["unique_exact_node_count"], 6)
        pair = report["near_coincident_node_pairs"][0]
        self.assertEqual(pair["node_ids"], [0, 3])
        self.assertEqual(pair["coordinates"], [
            [0.0, 0.0, 0.0], [0.0, 1.0e-8, 0.0]
        ])
        self.assertEqual(
            [node["adjacent_triangle_ids"] for node in pair["nodes"]],
            [[0], [1]],
        )

    def test_near_threshold_scales_with_surface_bbox_not_absolute_units(self):
        base = [
            ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
            ((0.0, 1.0e-7, 0.0), (1.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
        ]
        scaled = [
            tuple(tuple(value * 1000.0 for value in point) for point in triangle)
            for triangle in base
        ]
        first = build_surface_quality_report(base, relative_near_tolerance=1.0e-6)
        second = build_surface_quality_report(scaled, relative_near_tolerance=1.0e-6)
        self.assertAlmostEqual(
            second["near_coincident_threshold"],
            first["near_coincident_threshold"] * 1000.0,
        )
        self.assertEqual(
            len(first["near_coincident_node_pairs"]),
            len(second["near_coincident_node_pairs"]),
        )

    def test_cut_report_detects_pre_existing_pairs_whose_spacing_changed(self):
        source = [
            ((0.0, 0.0, 0.0), (0.0, 1.0e-5, 0.0), (1.0, 0.0, 0.0)),
            ((0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (0.0, 1.0, 1.0)),
        ]
        cut = [
            ((0.0, 1.0e-7, 0.0), (0.0, 1.03e-5, 0.0), (0.0, 0.0, 1.0)),
        ]
        planes = [{
            "name": "existing_port_plane",
            "point": (0.0, 0.0, 0.0),
            "normal": (1.0, 0.0, 0.0),
            "keep_positive": True,
        }]
        report = build_cut_surface_diagnostics(
            source, cut, planes,
            relative_near_tolerance=1.0e-4,
            intersection_tolerance=1.0e-6,
        )
        pair = report["near_coincident_pair_classification"][0]
        self.assertEqual(
            pair["classification"], "pre_existing_but_changed_by_cut"
        )
        self.assertIsNotNone(pair["source_pair_distance"])
        self.assertGreater(
            abs(pair["distance"] - pair["source_pair_distance"]), 1.0e-8
        )

    def test_exact_source_vertices_remain_authoritative_provenance(self):
        source = [
            ((0.0, 0.0, 0.0), (0.0, 1.0e-5, 0.0), (1.0, 0.0, 0.0)),
            ((0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (0.0, 1.0, 1.0)),
        ]
        cut = [source[0]]
        report = build_cut_surface_diagnostics(
            source, cut, [],
            relative_near_tolerance=1.0e-4,
            intersection_tolerance=1.0e-6,
        )

        pair = report["near_coincident_pair_classification"][0]
        self.assertEqual(pair["classification"], "pre_existing_source_pair")
        self.assertEqual(pair["source_provenance"]["status"], "resolved")
        self.assertEqual(
            set(pair["source_provenance"]["node_statuses"].values()),
            {"exact_source_vertex"},
        )
        self.assertEqual(pair["source_node_ids"], pair["node_ids"])

    def test_ambiguous_source_vertex_provenance_is_not_used_for_pair_classification(self):
        source = [
            ((0.0, 0.0, 0.0), (0.0, 1.0e-7, 0.0), (1.0, 0.0, 0.0)),
            ((0.0, 1.0e-5, 0.0), (1.0, 1.0e-5, 0.0), (0.0, 1.0, 0.0)),
        ]
        cut = [
            ((0.0, 5.0e-8, 0.0), (0.0, 1.0e-5, 0.0), (0.0, 0.0, 1.0)),
        ]
        planes = [{
            "name": "test_port",
            "point": (0.0, 0.0, 0.0),
            "normal": (1.0, 0.0, 0.0),
            "keep_positive": True,
        }]
        report = build_cut_surface_diagnostics(
            source, cut, planes,
            relative_near_tolerance=1.0e-4,
            intersection_tolerance=1.0e-6,
        )

        pair = report["near_coincident_pair_classification"][0]
        self.assertEqual(pair["classification"], "introduced_or_changed_by_cut")
        self.assertEqual(pair["source_provenance"]["status"], "unresolved")
        self.assertEqual(
            pair["source_provenance"]["node_statuses"]["0"],
            "ambiguous_source_vertex",
        )
        self.assertIsNone(pair["source_node_ids"])
        first_node = next(
            node for node in report["suspicious_cut_nodes_with_provenance"]
            if node["xyz"] == [0.0, 5.0e-8, 0.0]
        )
        self.assertEqual(
            len(first_node["provenance"]["near_source_vertex_candidates"]), 2
        )

    def test_two_cut_nodes_cannot_claim_the_same_source_vertex(self):
        source = [
            ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
            ((0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (0.0, 1.0, 1.0)),
        ]
        cut = [
            ((0.0, 1.0e-7, 0.0), (0.0, 2.0e-7, 0.0), (0.0, 0.0, 1.0)),
        ]
        planes = [{
            "name": "test_port",
            "point": (0.0, 0.0, 0.0),
            "normal": (1.0, 0.0, 0.0),
            "keep_positive": True,
        }]
        report = build_cut_surface_diagnostics(
            source, cut, planes,
            relative_near_tolerance=1.0e-4,
            intersection_tolerance=1.0e-6,
        )

        pair = report["near_coincident_pair_classification"][0]
        self.assertEqual(pair["classification"], "introduced_or_changed_by_cut")
        self.assertEqual(pair["source_provenance"]["status"], "unresolved")
        self.assertEqual(
            pair["source_provenance"]["reason"],
            "source references must resolve to two distinct original vertices",
        )
        self.assertIsNone(pair["source_node_ids"])
        self.assertIsNone(pair["source_pair_distance"])

    def test_cut_report_classifies_new_pairs_and_traces_intersection_edges(self):
        source = [
            ((-1.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, -1.0, 0.0)),
            ((-1.0, 1.0e-8, 0.0), (1.0, 1.0e-8, 0.0), (0.0, 1.0, 0.0)),
        ]
        cut = [
            ((0.0, 0.0, 0.0), (0.0, 1.0e-8, 0.0), (0.0, 0.0, 1.0)),
        ]
        planes = [{
            "name": "test_port",
            "point": (0.0, 0.0, 0.0),
            "normal": (1.0, 0.0, 0.0),
            "keep_positive": True,
        }]
        report = build_cut_surface_diagnostics(
            source, cut, planes,
            relative_near_tolerance=1.0e-6,
            intersection_tolerance=1.0e-7,
        )
        pair = report["near_coincident_pair_classification"][0]
        self.assertEqual(pair["classification"], "introduced_or_changed_by_cut")
        self.assertEqual(len(report["suspicious_cut_nodes_with_provenance"]), 2)
        for node in report["suspicious_cut_nodes_with_provenance"]:
            self.assertEqual(node["provenance"]["kind"], "generated_or_modified")
            self.assertTrue(
                any(
                    item["plane_name"] == "test_port"
                    and item["source_triangle_ids"]
                    for item in node["provenance"]["candidate_plane_intersections"]
                )
            )


    def test_source_vertex_claimed_by_nodes_in_different_pairs_is_globally_ambiguous(self):
        source = [
            (
                (0.0, 0.0, 0.0),
                (0.0, 5.0e-5, 0.0),
                (1.0, 0.0, 0.0),
            ),
            (
                (0.0, -5.0e-5, 0.0),
                (1.0, 1.0, 0.0),
                (0.0, 1.0, 1.0),
            ),
        ]
        first_near = (2.0e-7, 0.0, 0.0)
        second_near = (-2.0e-7, 0.0, 0.0)
        first_exact = (0.0, 5.0e-5, 0.0)
        second_exact = (0.0, -5.0e-5, 0.0)
        cut = [
            (first_near, first_exact, (0.0, 0.0, 1.0)),
            (second_near, second_exact, (0.0, 0.0, -1.0)),
        ]
        report = build_cut_surface_diagnostics(
            source, cut, [],
            relative_near_tolerance=1.0e-4,
            intersection_tolerance=1.0e-6,
        )

        nodes = {
            tuple(node["xyz"]): node
            for node in report["suspicious_cut_nodes_with_provenance"]
        }
        for point in (first_near, second_near):
            provenance = nodes[point]["provenance"]
            self.assertEqual(
                provenance["source_vertex_matches"][0]["source_node_id"],
                0,
            )
        pair_reports = report["near_coincident_pair_classification"]
        self.assertTrue(pair_reports)
        for point in (first_near, second_near):
            node_id = nodes[point]["node_id"]
            self.assertTrue(any(
                pair["source_provenance"]["node_statuses"].get(str(node_id))
                == "ambiguous_shared_source_vertex"
                for pair in pair_reports
            ))
        for pair in pair_reports:
            if (
                nodes[first_near]["node_id"] in pair["node_ids"]
                or nodes[second_near]["node_id"] in pair["node_ids"]
            ):
                self.assertIsNone(pair["source_pair_distance"])


if __name__ == "__main__":
    unittest.main()
