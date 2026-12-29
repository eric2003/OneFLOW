"""Tests for identity-preserving indexed STL surface primitives."""
from __future__ import annotations
import unittest
from grid.stl_import.indexed_surface import (
    EdgeIntersectionCache, IndexedSurface, VertexProvenance, VertexRegistry,
)
from grid.stl_import.surface_cut import (
    _clip_polygon_ids, _extract_cap_loop_ids, _triangulate_cap_ids,
)
from grid.stl_import.surface import StlGeometryError


class VertexRegistryTest(unittest.TestCase):
    def test_distance_within_tolerance_merges_and_outside_stays_distinct(self):
        registry = VertexRegistry(1.0e-3)
        first = registry.add((0.0, 0.0, 0.0))
        self.assertEqual(first, registry.add((1.0e-3, 0.0, 0.0)))
        self.assertNotEqual(first, registry.add((2.000001e-3, 0.0, 0.0)))
        self.assertEqual(len(registry), 2)

    def test_projection_moves_coordinates_without_changing_vertex_identity(self):
        registry = VertexRegistry(1.0e-3)
        vertex_id = registry.add(
            (0.0, 0.0, 0.0),
            VertexProvenance(kind="source_vertex", source_occurrence=(0, 0)),
        )
        projected_id = registry.project(
            vertex_id,
            (0.0, 0.0, 5.0e-4),
            VertexProvenance(kind="plane_projection", plane_name="z_half"),
        )
        self.assertEqual(projected_id, vertex_id)
        self.assertEqual(registry.point(vertex_id), (0.0, 0.0, 5.0e-4))
        self.assertEqual(
            {item.kind for item in registry.provenance(vertex_id)},
            {"source_vertex", "plane_projection"},
        )

    def test_tolerance_chain_is_rejected_instead_of_transitively_welded(self):
        registry = VertexRegistry(1.0)
        registry.add((0.0, 0.0, 0.0))
        registry.add((0.9, 0.0, 0.0))
        with self.assertRaisesRegex(StlGeometryError, "tolerance chain"):
            registry.add((1.8, 0.0, 0.0))

    def test_invalid_tolerance_and_non_finite_points_are_rejected(self):
        for tolerance in (0.0, -1.0, float("inf"), float("nan")):
            with self.subTest(tolerance=tolerance):
                with self.assertRaises(StlGeometryError):
                    VertexRegistry(tolerance)
        with self.assertRaisesRegex(StlGeometryError, "finite"):
            VertexRegistry(1.0e-6).add((0.0, float("nan"), 0.0))


class IndexedSurfaceTest(unittest.TestCase):
    def setUp(self):
        self.triangles = (
            ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
            ((1.0, 0.0, 0.0), (0.0, 0.0, 0.0), (1.0, -1.0, 0.0)),
        )

    def test_reversed_shared_facet_edge_has_one_edge_id(self):
        surface = IndexedSurface.from_triangles(self.triangles, 1.0e-9)
        first, second = surface.triangles
        self.assertEqual(surface.edge_id(first[0], first[1]), surface.edge_id(second[0], second[1]))

    def test_initial_vertex_ids_are_independent_of_facet_iteration_order(self):
        forward = IndexedSurface.from_triangles(self.triangles, 1.0e-9)
        reverse = IndexedSurface.from_triangles(tuple(reversed(self.triangles)), 1.0e-9)
        self.assertEqual(forward.registry.points, reverse.registry.points)
        self.assertEqual(set(forward.edge_vertices), set(reverse.edge_vertices))

    def test_source_vertex_provenance_is_retained_after_welding(self):
        surface = IndexedSurface.from_triangles(self.triangles, 1.0e-9)
        shared_id = surface.triangles[0][0]
        sources = surface.registry.provenance(shared_id)
        self.assertEqual(len(sources), 2)
        self.assertTrue(all(source.kind == "source_vertex" for source in sources))


class EdgeIntersectionCacheTest(unittest.TestCase):
    def test_adjacent_facets_reuse_one_edge_plane_intersection_id(self):
        triangles = (
            ((-1.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
            ((1.0, 0.0, 0.0), (-1.0, 0.0, 0.0), (0.0, -1.0, 0.0)),
        )
        surface = IndexedSurface.from_triangles(triangles, 1.0e-9)
        first, second = surface.triangles
        edge_id = surface.edge_id(first[0], first[1])
        self.assertEqual(edge_id, surface.edge_id(second[0], second[1]))
        cache = EdgeIntersectionCache()
        first_id = cache.get_or_add(surface, edge_id, "x_zero", (0.0, 0.0, 0.0))
        second_id = cache.get_or_add(surface, edge_id, "x_zero", (0.0, 0.0, 0.0))
        self.assertEqual(first_id, second_id)
        source = surface.registry.provenance(first_id)
        self.assertEqual(source[0].kind, "edge_plane_intersection")
        self.assertEqual(source[0].source_edge_id, edge_id)
        self.assertEqual(source[0].plane_name, "x_zero")
        self.assertEqual(source[0].parent_vertex_ids, surface.edge_vertices[edge_id])

    def test_generated_edges_receive_stable_ids_and_keep_generated_provenance(self):
        surface = IndexedSurface.from_triangles((
            ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
        ), 1.0e-9)
        source_edge_count = surface.source_edge_count
        first, second = surface.triangles[0][:2]
        generated = surface.registry.add((0.5, 0.0, 0.0))
        generated_edge = surface.edge_id(first, generated)
        self.assertGreaterEqual(generated_edge, source_edge_count)
        self.assertEqual(generated_edge, surface.edge_id(generated, first))
        cache = EdgeIntersectionCache()
        point_id = cache.get_or_add(surface, generated_edge, "second_plane", (0.5, 0.0, 0.0))
        provenance = surface.registry.provenance(point_id)[0]
        self.assertIsNone(provenance.source_edge_id)
        self.assertEqual(provenance.intersected_edge_id, generated_edge)
        self.assertEqual(provenance.parent_vertex_ids, tuple(sorted((first, generated))))
        self.assertEqual(second, surface.triangles[0][1])

    def test_same_edge_cut_by_different_planes_has_distinct_cache_entries(self):
        surface = IndexedSurface.from_triangles((
            ((-1.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
        ), 1.0e-9)
        edge_id = surface.edge_id(*surface.triangles[0][:2])
        cache = EdgeIntersectionCache()
        first = cache.get_or_add(surface, edge_id, "plane_a", (-0.5, 0.0, 0.0))
        second = cache.get_or_add(surface, edge_id, "plane_b", (0.5, 0.0, 0.0))
        self.assertNotEqual(first, second)


class IndexedPolygonClipTest(unittest.TestCase):
    def test_adjacent_facets_reuse_identical_intersection_vertex_id(self):
        triangles = (
            ((-1.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
            ((1.0, 0.0, 0.0), (-1.0, 0.0, 0.0), (0.0, -1.0, 0.0)),
        )
        surface = IndexedSurface.from_triangles(triangles, 1.0e-9)
        cache = EdgeIntersectionCache()
        first, second = surface.triangles
        first_result = _clip_polygon_ids(
            list(first), surface, (0.0, 0.0, 0.0), (1.0, 0.0, 0.0),
            "x_zero", True, 1.0e-9, cache,
        )
        second_result = _clip_polygon_ids(
            list(second), surface, (0.0, 0.0, 0.0), (1.0, 0.0, 0.0),
            "x_zero", True, 1.0e-9, cache,
        )
        intersections = [
            vertex_id for vertex_id in first_result + second_result
            if abs(surface.registry.point(vertex_id)[0]) <= 1.0e-12
            and abs(surface.registry.point(vertex_id)[1]) <= 1.0e-12
        ]
        self.assertTrue(intersections)
        self.assertEqual(len(set(intersections)), 1)

    def test_generated_edge_can_be_intersected_by_a_later_plane(self):
        surface = IndexedSurface.from_triangles((
            ((-1.0, -1.0, 0.0), (1.0, -1.0, 0.0), (0.0, 1.0, 0.0)),
        ), 1.0e-9)
        cache = EdgeIntersectionCache()
        first = _clip_polygon_ids(
            list(surface.triangles[0]), surface, (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0), "x_zero", True, 1.0e-9, cache,
        )
        # The clipped polygon contains newly registered edge pairs. A second
        # plane must be able to allocate/cache intersections on those edges.
        second = _clip_polygon_ids(
            first, surface, (0.0, 0.0, 0.0), (0.0, 1.0, 0.0),
            "y_zero", True, 1.0e-9, cache,
        )
        self.assertGreaterEqual(len(second), 3)
        self.assertTrue(all(0 <= vertex_id < len(surface.registry) for vertex_id in second))


class IndexedCapTopologyTest(unittest.TestCase):
    def test_triangulated_cap_reuses_exact_boundary_vertex_ids(self):
        triangles = (
            ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0)),
            ((0.0, 0.0, 0.0), (1.0, 1.0, 0.0), (0.0, 1.0, 0.0)),
        )
        surface = IndexedSurface.from_triangles(triangles, 1.0e-9)
        loop_ids = _extract_cap_loop_ids(list(surface.triangles), "square")
        cap_ids = _triangulate_cap_ids(
            loop_ids, surface, (0.0, 0.0, 1.0), (0.0, 0.0, 1.0), 1.0e-9
        )
        cap_edges = {
            tuple(sorted((triangle[index], triangle[(index + 1) % 3])))
            for triangle in cap_ids
            for index in range(3)
        }
        cap_edge_counts = {}
        for triangle in cap_ids:
            for index in range(3):
                edge = tuple(sorted((triangle[index], triangle[(index + 1) % 3])))
                cap_edge_counts[edge] = cap_edge_counts.get(edge, 0) + 1
        cap_boundary = {edge for edge, count in cap_edge_counts.items() if count == 1}
        expected_boundary = {
            tuple(sorted((loop_ids[index], loop_ids[(index + 1) % len(loop_ids)])))
            for index in range(len(loop_ids))
        }
        self.assertEqual(cap_boundary, expected_boundary)
        self.assertEqual(
            {vertex_id for edge in cap_edges for vertex_id in edge},
            set(loop_ids),
        )


if __name__ == "__main__":
    unittest.main()
