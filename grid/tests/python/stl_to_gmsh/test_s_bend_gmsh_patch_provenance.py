"""Unit tests for Gmsh S-bend triangle provenance bookkeeping."""
from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[4]
MODULE_PATH = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/parametrization/run_gmsh_patch_experiment.py"
SPEC = importlib.util.spec_from_file_location("s_bend_gmsh_patch_experiment", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class FakeMesh:
    def __init__(self, surfaces):
        self.surfaces = surfaces
        self.nodes = {
            node_tag: point
            for elements in surfaces.values()
            for node_tag, point in elements["nodes"].items()
        }

    def getElements(self, dimension, surface_tag):
        elements = self.surfaces[surface_tag]
        return [2], [list(range(1, len(elements["triangles"]) + 1))], [
            [node for triangle in elements["triangles"] for node in triangle]
        ]

    def getNode(self, node_tag):
        return self.nodes[node_tag], [], []


class FakeGmsh:
    def __init__(self, surfaces):
        self.model = type("Model", (), {})()
        self.model.mesh = FakeMesh(surfaces)


def fixture():
    triangles = [
        ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
        ((2.0, 0.0, 0.0), (3.0, 0.0, 0.0), (2.0, 1.0, 0.0)),
        ((4.0, 0.0, 0.0), (5.0, 0.0, 0.0), (4.0, 1.0, 0.0)),
    ]
    manifest = {
        "schema": "oneflow.stl-surface-regions",
        "regions": {
            "wall": {"triangle_indices": [0]},
            "inflow": {"triangle_indices": [1]},
            "outflow": {"triangle_indices": [2]},
        },
    }
    return triangles, manifest


def gmsh_surface(tag, triangle, node_start):
    node_tags = (node_start, node_start + 1, node_start + 2)
    nodes = dict(zip(node_tags, triangle))
    return tag, {"nodes": nodes, "triangles": [node_tags]}


class TriangleProvenanceTests(unittest.TestCase):
    def test_maps_each_classified_patch_to_its_source_region(self):
        triangles, manifest = fixture()
        source = MODULE.build_source_region_index(triangles, manifest)
        surfaces = dict(
            gmsh_surface(tag, triangles[index], tag * 10)
            for tag, index in enumerate((0, 1, 2), start=1)
        )
        regions, report = MODULE.map_gmsh_surface_regions(
            FakeGmsh(surfaces), [1, 2, 3], source
        )
        self.assertEqual(regions, {"wall": [1], "inflow": [2], "outflow": [3]})
        self.assertEqual(report["mapped_triangles"], 3)

    def test_rejects_surface_mixing_semantic_regions(self):
        triangles, manifest = fixture()
        source = MODULE.build_source_region_index(triangles, manifest)
        node_data = {}
        tri_nodes = []
        next_tag = 1
        for index in (0, 1):
            tags = (next_tag, next_tag + 1, next_tag + 2)
            node_data.update(dict(zip(tags, triangles[index])))
            tri_nodes.append(tags)
            next_tag += 3
        surface = {7: {"nodes": node_data, "triangles": tri_nodes}}
        with self.assertRaisesRegex(ValueError, "mixes semantic regions"):
            MODULE.map_gmsh_surface_regions(FakeGmsh(surface), [7], source)

    def test_rejects_incomplete_manifest_partition(self):
        triangles, manifest = fixture()
        manifest["regions"]["outflow"]["triangle_indices"] = []
        with self.assertRaisesRegex(ValueError, "does not cover"):
            MODULE.build_source_region_index(triangles, manifest)

    def test_rejects_overlapping_manifest_partition(self):
        triangles, manifest = fixture()
        manifest["regions"]["wall"]["triangle_indices"] = [0, 1]
        with self.assertRaisesRegex(ValueError, "multiple regions"):
            MODULE.build_source_region_index(triangles, manifest)


if __name__ == "__main__":
    unittest.main()
