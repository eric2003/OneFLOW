"""Behavioral tests for exact STL vertex identity reconstruction."""
from __future__ import annotations

import unittest

from grid.stl_import.indexed_surface import IndexedSurface


class IndexedSurfaceTest(unittest.TestCase):
    def test_exactly_shared_facet_vertices_receive_one_id(self):
        shared = (1.0, 2.0, 3.0)
        triangles = [
            ((0.0, 0.0, 0.0), shared, (0.0, 1.0, 0.0)),
            (shared, (2.0, 2.0, 3.0), (0.0, 1.0, 0.0)),
        ]

        surface = IndexedSurface.from_triangles(triangles)

        self.assertEqual(len(surface.vertices), 4)
        self.assertEqual(surface.faces[0][1], surface.faces[1][0])
        self.assertEqual(surface.faces[0][2], surface.faces[1][2])

    def test_nearby_but_distinct_coordinates_are_not_welded(self):
        point_a = (1.0, 2.0, 3.0)
        point_b = (1.0 + 1.0e-12, 2.0, 3.0)
        common = (0.0, 1.0, 0.0)
        other = (2.0, 2.0, 3.0)
        surface = IndexedSurface.from_triangles([
            (point_a, common, other),
            (common, point_b, other),
        ])

        self.assertNotEqual(surface.faces[0][0], surface.faces[1][1])
        self.assertEqual(len(surface.vertices), 4)

    def test_coordinate_update_preserves_vertex_identity_and_face_indices(self):
        shared = (1.0, 2.0, 3.0)
        surface = IndexedSurface.from_triangles([
            ((0.0, 0.0, 0.0), shared, (0.0, 1.0, 0.0)),
            (shared, (2.0, 2.0, 3.0), (0.0, 1.0, 0.0)),
        ])
        original_faces = list(surface.faces)
        shared_id = surface.faces[0][1]

        surface.set_vertex(shared_id, (1.0, 2.0, 3.25))
        triangles = surface.to_triangles()

        self.assertEqual(surface.faces, original_faces)
        self.assertEqual(triangles[0][1], (1.0, 2.0, 3.25))
        self.assertEqual(triangles[1][0], (1.0, 2.0, 3.25))
        self.assertEqual(triangles[0][1], triangles[1][0])

    def test_signed_zero_has_one_exact_vertex_identity(self):
        surface = IndexedSurface.from_triangles([
            ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
            ((-0.0, 0.0, -0.0), (0.0, -1.0, 0.0), (1.0, 0.0, 0.0)),
        ])

        self.assertEqual(surface.faces[0][0], surface.faces[1][0])
        self.assertEqual(len(surface.vertices), 4)


    def test_disconnected_face_fans_touching_at_one_point_get_distinct_ids(self):
        contact = (0.0, 0.0, 0.0)
        surface = IndexedSurface.from_triangles([
            (contact, (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
            (contact, (-1.0, 0.0, 0.0), (0.0, -1.0, 0.0)),
        ])

        self.assertNotEqual(surface.faces[0][0], surface.faces[1][0])
        self.assertEqual(surface.vertices[surface.faces[0][0]], contact)
        self.assertEqual(surface.vertices[surface.faces[1][0]], contact)

    def test_non_finite_coordinates_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "finite"):
            IndexedSurface.from_triangles([
                ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (float("nan"), 1.0, 0.0)),
            ])


if __name__ == "__main__":
    unittest.main()
