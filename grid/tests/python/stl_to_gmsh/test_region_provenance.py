"""Contract tests for shared STL-to-Gmsh region provenance mapping."""
import unittest

from grid.stl_to_gmsh.region_provenance import (
    build_source_region_index, map_gmsh_surface_regions,
)


class _Mesh:
    def __init__(self, surface_triangles):
        self.surface_triangles = surface_triangles
        self.nodes = {tag: point for triangles in surface_triangles.values()
                      for triangle in triangles for tag, point in triangle}

    def getElements(self, dimension, tag):
        triangles = self.surface_triangles[tag]
        return [2], [list(range(len(triangles)))], [[node for triangle in triangles for node, _ in triangle]]

    def getNode(self, tag):
        return self.nodes[tag], [], []


class _Gmsh:
    def __init__(self, surfaces):
        self.model = type("Model", (), {"mesh": _Mesh(surfaces)})()


class RegionProvenanceTest(unittest.TestCase):
    def setUp(self):
        self.triangles = [
            ((0, 0, 0), (1, 0, 0), (0, 1, 0)),
            ((2, 0, 0), (3, 0, 0), (2, 1, 0)),
        ]
        self.regions = ("inlet_cap", "curved_wall")
        self.manifest = {"schema": "oneflow.stl-surface-regions", "regions": {
            "inlet_cap": {"triangle_indices": [0]},
            "curved_wall": {"triangle_indices": [1]},
        }}

    def _gmsh(self, indexes):
        surfaces = {}
        for surface_tag, index in enumerate(indexes, 1):
            tags = (surface_tag * 10, surface_tag * 10 + 1, surface_tag * 10 + 2)
            surfaces[surface_tag] = [tuple(zip(tags, self.triangles[index]))]
        return _Gmsh(surfaces)

    def test_supports_arbitrary_region_names_and_maps_complete_partition(self):
        source = build_source_region_index(self.triangles, self.manifest, self.regions)
        mapped, report = map_gmsh_surface_regions(self._gmsh((0, 1)), (1, 2), source, self.regions)
        self.assertEqual(mapped, {"inlet_cap": [1], "curved_wall": [2]})
        self.assertEqual(report["mapped_triangles"], 2)

    def test_rejects_manifest_overlap(self):
        self.manifest["regions"]["curved_wall"]["triangle_indices"] = [0, 1]
        with self.assertRaisesRegex(ValueError, "multiple regions"):
            build_source_region_index(self.triangles, self.manifest, self.regions)

    def test_rejects_manifest_gap(self):
        self.manifest["regions"]["curved_wall"]["triangle_indices"] = []
        with self.assertRaisesRegex(ValueError, "does not cover"):
            build_source_region_index(self.triangles, self.manifest, self.regions)


if __name__ == "__main__":
    unittest.main()
