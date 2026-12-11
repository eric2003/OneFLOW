from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from grid.stl_to_gmsh.pipe_tee_surface_regions import (
    OPERATING_MODES,
    export_pipe_tee_surface_regions,
    sha256_file,
)


def triangle(z: float):
    return ((0.0, 0.0, z), (1.0, 0.0, z), (0.0, 1.0, z))


class PipeTeeSurfaceRegionsTest(unittest.TestCase):
    def setUp(self):
        self.wall = [triangle(0.0), ((0.0, 0.0, 1.0), (0.0, 1.0, 1.0), (1.0, 0.0, 1.0))]
        self.ports = {
            "main_left": [triangle(2.0)],
            "main_right": [triangle(3.0)],
            "branch": [triangle(4.0)],
        }

    def test_all_operating_modes_preserve_stable_port_identity(self):
        expected = {
            "main_left_branch_inlets": {
                "main_left_inflow", "branch_inflow", "main_right_outflow",
            },
            "main_inlets": {
                "main_left_inflow", "main_right_inflow", "branch_outflow",
            },
            "branch_inlet": {
                "main_left_outflow", "main_right_outflow", "branch_inflow",
            },
        }
        self.assertEqual(set(OPERATING_MODES), set(expected))
        with tempfile.TemporaryDirectory() as temporary:
            for mode, names in expected.items():
                output = Path(temporary) / f"{mode}.stl"
                result = export_pipe_tee_surface_regions(
                    output, self.wall, self.ports, mode,
                )
                manifest = json.loads(result["region_manifest"].read_text(encoding="utf-8"))
                self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
                self.assertEqual(set(manifest["subregions"]), names)
                self.assertEqual(
                    manifest["closed_surface_sha256"], sha256_file(output),
                )
                for record in (*manifest["regions"].values(), *manifest["subregions"].values()):
                    patch = output.parent / record["file"]
                    self.assertTrue(patch.is_file())
                    self.assertEqual(record["sha256"], sha256_file(patch))

    def test_square_style_wall_subregions_are_additive_annotations(self):
        with tempfile.TemporaryDirectory() as temporary:
            result = export_pipe_tee_surface_regions(
                Path(temporary) / "square.stl",
                self.wall,
                self.ports,
                "main_left_branch_inlets",
                additional_subregions={"wall_planar_000": [triangle(5.0)]},
            )
            manifest = json.loads(result["region_manifest"].read_text(encoding="utf-8"))
            self.assertEqual(manifest["subregions"]["wall_planar_000"]["parent_region"], "wall")
            self.assertEqual(
                manifest["regions"]["wall"]["triangle_count"],
                len(self.wall),
            )

    def test_rejects_missing_port_and_degenerate_triangles(self):
        with tempfile.TemporaryDirectory() as temporary:
            with self.assertRaisesRegex(ValueError, "Port identities"):
                export_pipe_tee_surface_regions(
                    Path(temporary) / "bad.stl", self.wall,
                    {"main_left": self.ports["main_left"], "main_right": self.ports["main_right"]},
                    "main_left_branch_inlets",
                )
            with self.assertRaisesRegex(ValueError, "degenerate"):
                export_pipe_tee_surface_regions(
                    Path(temporary) / "bad.stl", self.wall,
                    {**self.ports, "branch": [((0, 0, 0), (1, 1, 1), (2, 2, 2))]},
                    "main_left_branch_inlets",
                )


if __name__ == "__main__":
    unittest.main()
