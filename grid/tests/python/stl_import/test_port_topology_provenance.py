"""Strict geometric and structural checks for cut-boundary provenance."""
import unittest

from grid.stl_import.port_topology import validate_cut_boundary_provenance


def _parent(vertex_id, point, occurrence):
    return {
        "vertex_id": vertex_id,
        "point": list(point),
        "origins": [{
            "kind": "source_vertex",
            "source_occurrence": list(occurrence),
        }],
    }


def _boundary(point=(0.5, 0.0, 0.0), *, edge_id=7, source_edge_id=7,
              parent_points=((0.0, 0.0, 0.0), (1.0, 0.0, 0.0)),
              plane_name="port"):
    return [{
        "vertex_id": 12,
        "point": list(point),
        "origins": [{
            "kind": "edge_plane_intersection",
            "intersected_edge_id": edge_id,
            "source_edge_id": source_edge_id,
            "plane_name": plane_name,
            "parents": [
                _parent(2, parent_points[0], (0, 0)),
                _parent(9, parent_points[1], (3, 1)),
            ],
        }],
    }]


class CutBoundaryProvenanceTest(unittest.TestCase):
    def _validate(self, boundary):
        return validate_cut_boundary_provenance(
            boundary, plane_name="port",
            plane_point=(0.5, 0.0, 0.0),
            plane_normal=(1.0, 0.0, 0.0),
            tolerance=1.0e-8,
            source_edge_records=[{"edge_id": 7, "vertex_ids": [2, 9]}],
            source_edge_count=8,
        )

    def test_accepts_intersection_on_recorded_parent_edge_and_plane(self):
        report = self._validate(_boundary())
        self.assertTrue(report["passed"], report["errors"])

    def test_rejects_source_edge_id_that_disagrees_with_indexed_edge(self):
        report = self._validate(_boundary(source_edge_id=8))
        self.assertFalse(report["passed"])
        self.assertTrue(any("source edge ID" in error for error in report["errors"]))

    def test_accepts_generated_edge_with_source_edge_ancestor_chain(self):
        report = self._validate(_boundary(edge_id=8, source_edge_id=None))
        self.assertTrue(report["passed"], report["errors"])

    def test_rejects_source_edge_record_with_wrong_endpoint_pair(self):
        report = validate_cut_boundary_provenance(
            _boundary(), plane_name="port", plane_point=(0.5, 0.0, 0.0),
            plane_normal=(1.0, 0.0, 0.0), tolerance=1.0e-8,
            source_edge_records=[{"edge_id": 7, "vertex_ids": [2, 10]}],
            source_edge_count=8,
        )
        self.assertFalse(report["passed"])
        self.assertTrue(any("do not match source edge" in error for error in report["errors"]))

    def test_rejects_missing_source_edge_record(self):
        report = validate_cut_boundary_provenance(
            _boundary(), plane_name="port", plane_point=(0.5, 0.0, 0.0),
            plane_normal=(1.0, 0.0, 0.0), tolerance=1.0e-8,
            source_edge_records=[], source_edge_count=8,
        )
        self.assertFalse(report["passed"])
        self.assertTrue(any("record 7 is missing" in error for error in report["errors"]))

    def test_rejects_source_edge_id_outside_source_edge_table(self):
        report = validate_cut_boundary_provenance(
            _boundary(edge_id=8, source_edge_id=8), plane_name="port",
            plane_point=(0.5, 0.0, 0.0), plane_normal=(1.0, 0.0, 0.0),
            tolerance=1.0e-8, source_edge_records=[],
            source_edge_count=8,
        )
        self.assertFalse(report["passed"])
        self.assertTrue(any("outside the original source edge table" in error for error in report["errors"]))

    def test_rejects_intersection_not_on_recorded_parent_edge(self):
        report = self._validate(_boundary(point=(0.5, 0.2, 0.0)))
        self.assertFalse(report["passed"])
        self.assertTrue(any("not on its recorded parent edge" in error for error in report["errors"]))

    def test_rejects_intersection_from_another_cut_plane(self):
        report = self._validate(_boundary(plane_name="another_port"))
        self.assertFalse(report["passed"])
        self.assertTrue(any("belongs to plane" in error for error in report["errors"]))

    def test_rejects_degenerate_parent_edge(self):
        report = self._validate(_boundary(parent_points=((0.0, 0.0, 0.0), (0.0, 0.0, 0.0))))
        self.assertFalse(report["passed"])
        self.assertTrue(any("nonzero edge" in error for error in report["errors"]))


if __name__ == "__main__":
    unittest.main()
