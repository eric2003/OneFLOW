"""Tests for the independent Python straight circular-pipe reference geometry."""
from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
GENERATOR = ROOT / "grid/stl_to_gmsh/3d/fixtures/circular_pipe/geometry/python/generate_circular_pipe.py"
SPEC = importlib.util.spec_from_file_location("oneflow_circular_pipe_python_generator", GENERATOR)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class CircularPipePythonGeometryTest(unittest.TestCase):
    def test_reference_generator_writes_watertight_surface_and_three_regions(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "circular_pipe.stl"
            result = MODULE.generate(output)
            surface = result["surface"]
            self.assertTrue(surface["watertight"])
            self.assertEqual(surface["connected_component_count"], 1)
            self.assertEqual(surface["boundary_or_nonmanifold_edge_count"], 0)
            self.assertEqual(surface["inconsistently_oriented_edge_count"], 0)
            self.assertGreater(surface["signed_volume"], 0.0)
            self.assertLess(surface["relative_volume_error"], 0.02)
            self.assertEqual(surface["triangle_count"], 2 * 48 * 24 + 2 * 48)
            manifest = json.loads(result["manifest"].read_text(encoding="utf-8"))
            self.assertEqual(manifest["asset_id"], "geometry.pipe.circular_pipe")
            self.assertEqual(manifest["generator"]["name"], "oneflow_circular_pipe_python_geometry")
            self.assertEqual(set(manifest["region_triangle_counts"]), {"wall", "inflow", "outflow"})
            self.assertEqual(manifest["region_triangle_counts"]["wall"], 2 * 48 * 24)
            self.assertEqual(manifest["region_triangle_counts"]["inflow"], 48)
            self.assertEqual(manifest["region_triangle_counts"]["outflow"], 48)
            region_manifest = json.loads(
                (Path(temporary) / "region_manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(set(region_manifest["regions"]), {"wall", "inflow", "outflow"})
            for record in region_manifest["regions"].values():
                self.assertTrue((Path(temporary) / record["file"]).is_file())

    def test_generator_rejects_invalid_dimensions(self):
        with self.assertRaisesRegex(ValueError, "positive"):
            MODULE.build_surface(radius=0.0)
        with self.assertRaisesRegex(ValueError, "positive"):
            MODULE.build_surface(length=-1.0)


if __name__ == "__main__":
    unittest.main()
