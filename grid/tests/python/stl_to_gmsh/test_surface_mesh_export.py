"""Tests for shared MSH2 named-surface and binary-STL export primitives."""
from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from grid.stl_to_gmsh.surface_mesh_export import (
    export_msh2_surface_regions,
    read_msh2_surface_regions,
    sha256_file,
)


class SurfaceMeshExportTest(unittest.TestCase):
    def _write_mesh(self, path: Path, *, omit_outflow: bool = False) -> None:
        elements = [
            "1 2 2 11 1 1 2 3",
            "2 2 2 12 1 1 3 4",
        ]
        if not omit_outflow:
            elements.append("3 2 2 13 1 2 3 4")
        path.write_text(
            "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
            "$PhysicalNames\n3\n"
            '2 11 "wall"\n2 12 "inflow"\n2 13 "outflow"\n'
            "$EndPhysicalNames\n"
            "$Nodes\n4\n"
            "1 0 0 0\n2 1 0 0\n3 1 1 0\n4 0 1 0\n"
            "$EndNodes\n"
            f"$Elements\n{len(elements)}\n" + "\n".join(elements) +
            "\n$EndElements\n",
            encoding="ascii",
        )

    def test_reads_physical_triangles_by_region_name(self):
        with tempfile.TemporaryDirectory() as temporary:
            mesh = Path(temporary) / "surface.msh"
            self._write_mesh(mesh)
            nodes, regions = read_msh2_surface_regions(mesh, ("wall", "inflow", "outflow"))
            self.assertEqual(set(nodes), {1, 2, 3, 4})
            self.assertEqual({name: len(faces) for name, faces in regions.items()},
                             {"wall": 1, "inflow": 1, "outflow": 1})

    def test_exports_closed_surface_region_patches_and_hash_manifest(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            mesh, output = root / "surface.msh", root / "closed.stl"
            self._write_mesh(mesh)
            artifacts = export_msh2_surface_regions(
                mesh, output, ("wall", "inflow", "outflow"), header_prefix="OneFLOW test"
            )
            self.assertEqual(output.stat().st_size, 84 + 3 * 50)
            manifest = json.loads(artifacts["region_manifest_path"].read_text())
            self.assertEqual(manifest["closed_surface_sha256"], sha256_file(output))
            self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
            for record in manifest["regions"].values():
                patch = root / record["file"]
                self.assertEqual(patch.stat().st_size, 84 + 50)
                self.assertEqual(record["triangle_count"], 1)
                self.assertEqual(record["sha256"], sha256_file(patch))
            self.assertEqual(artifacts["region_triangle_counts"],
                             {"wall": 1, "inflow": 1, "outflow": 1})

    def test_rejects_missing_named_region_and_duplicate_names(self):
        with tempfile.TemporaryDirectory() as temporary:
            mesh = Path(temporary) / "surface.msh"
            self._write_mesh(mesh, omit_outflow=True)
            with self.assertRaisesRegex(ValueError, "missing named regions"):
                read_msh2_surface_regions(mesh, ("wall", "inflow", "outflow"))
            with self.assertRaisesRegex(ValueError, "unique"):
                read_msh2_surface_regions(mesh, ("wall", "wall"))


if __name__ == "__main__":
    unittest.main()
