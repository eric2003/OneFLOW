from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from grid.stl_to_gmsh.pipe_tee_surface_export_contract import (
    REQUEST_SCHEMA,
    RESULT_SCHEMA,
    export_request,
)


def triangle(x: float, y: float, z: float):
    return [[x, y, z], [x + 1.0, y, z], [x, y + 1.0, z]]


class PipeTeeSurfaceExportContractTest(unittest.TestCase):
    def request(self, output: Path) -> dict:
        return {
            "schema": REQUEST_SCHEMA,
            "version": 1,
            "output": str(output),
            "operating_mode": "main_left_branch_inlets",
            "wall_faces": [triangle(0.0, 0.0, 0.0)],
            "port_faces": {
                "main_left": [triangle(0.0, 0.0, 1.0)],
                "main_right": [triangle(0.0, 0.0, 2.0)],
                "branch": [triangle(0.0, 0.0, 3.0)],
            },
            "additional_subregions": {
                "wall_planar_000": [triangle(0.0, 0.0, 0.0)],
            },
        }

    def test_request_produces_versioned_result_and_manifest(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "tee.stl"
            result = export_request(self.request(output))
            self.assertEqual(result["schema"], RESULT_SCHEMA)
            self.assertEqual(result["version"], 1)
            self.assertEqual(result["status"], "success")
            self.assertTrue(output.is_file())
            self.assertTrue(Path(result["region_manifest"]).is_file())
            self.assertEqual(set(result["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(
                set(result["subregions"]),
                {
                    "main_left_inflow",
                    "branch_inflow",
                    "main_right_outflow",
                    "wall_planar_000",
                },
            )
            self.assertEqual(
                result["subregions"]["wall_planar_000"]["parent_region"], "wall"
            )
            manifest = json.loads(Path(result["region_manifest"]).read_text(encoding="utf-8"))
            self.assertEqual(manifest["closed_surface_sha256"], result["closed_surface_sha256"])

    def test_rejects_unknown_contract_version_before_writing(self):
        with tempfile.TemporaryDirectory() as temporary:
            request = self.request(Path(temporary) / "tee.stl")
            request["version"] = 99
            with self.assertRaisesRegex(ValueError, "unsupported request contract version"):
                export_request(request)
            self.assertFalse((Path(temporary) / "tee.stl").exists())

    def test_rejects_missing_port_identity(self):
        with tempfile.TemporaryDirectory() as temporary:
            request = self.request(Path(temporary) / "tee.stl")
            del request["port_faces"]["branch"]
            with self.assertRaisesRegex(ValueError, "port_faces keys"):
                export_request(request)

    def test_rejects_non_finite_coordinates(self):
        with tempfile.TemporaryDirectory() as temporary:
            request = self.request(Path(temporary) / "tee.stl")
            request["wall_faces"][0][0][0] = float("nan")
            with self.assertRaisesRegex(ValueError, "non-finite"):
                export_request(request)


if __name__ == "__main__":
    unittest.main()
