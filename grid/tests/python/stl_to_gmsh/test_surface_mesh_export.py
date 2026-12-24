"""Tests for shared MSH physical-region parsing and binary-STL export."""
from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from grid.stl_to_gmsh.surface_mesh_export import (
    export_msh_surface_regions,
    read_msh_surface_regions,
    sha256_file,
)


class SurfaceMeshExportTest(unittest.TestCase):
    def _write_msh22(self, path: Path, *, omit_outflow: bool = False) -> None:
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

    def _write_msh41(self, path: Path) -> None:
        # Sparse node/entity/element tags deliberately exercise MSH4 block
        # parsing and the Entities -> PhysicalNames mapping.
        path.write_text(
            "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n"
            "$PhysicalNames\n3\n"
            '2 11 "wall"\n2 12 "inflow"\n2 13 "outflow"\n'
            "$EndPhysicalNames\n"
            "$Entities\n0 0 3 0\n"
            "101 0 0 0 1 1 0 1 11 0\n"
            "102 0 0 0 1 1 0 1 12 0\n"
            "103 0 0 0 1 1 0 1 13 0\n"
            "$EndEntities\n"
            "$Nodes\n3 9 1001 1099\n"
            "2 101 0 3\n1001 1005 1011\n"
            "0 0 0 1 0 0 1 1 0\n"
            "2 102 0 3\n1033 1047 1051\n"
            "0 0 0 1 1 0 0 1 0\n"
            "2 103 0 3\n1077 1089 1099\n"
            "1 0 0 1 1 0 0 1 0\n"
            "$EndNodes\n"
            "$Elements\n3 3 2001 2077\n"
            "2 101 2 1\n2001 1001 1005 1011\n"
            "2 102 2 1\n2033 1033 1047 1051\n"
            "2 103 2 1\n2077 1077 1089 1099\n"
            "$EndElements\n",
            encoding="ascii",
        )

    def _assert_regions(self, mesh: Path) -> None:
        nodes, regions = read_msh_surface_regions(mesh, ("wall", "inflow", "outflow"))
        self.assertEqual(set(nodes), {1001, 1005, 1011, 1033, 1047, 1051, 1077, 1089, 1099} if "4.1" in mesh.read_text() else {1, 2, 3, 4})
        self.assertEqual(
            {name: len(faces) for name, faces in regions.items()},
            {"wall": 1, "inflow": 1, "outflow": 1},
        )

    def test_reads_msh41_physical_triangles_with_sparse_tags(self):
        with tempfile.TemporaryDirectory() as temporary:
            mesh = Path(temporary) / "surface.msh"
            self._write_msh41(mesh)
            self._assert_regions(mesh)

    def test_reads_legacy_msh22_physical_triangles(self):
        with tempfile.TemporaryDirectory() as temporary:
            mesh = Path(temporary) / "surface.msh"
            self._write_msh22(mesh)
            self._assert_regions(mesh)


    def test_rejects_high_order_triangle_in_requested_msh41_region(self):
        with tempfile.TemporaryDirectory() as temporary:
            mesh = Path(temporary) / "high_order_surface.msh"
            self._write_msh41(mesh)
            content = mesh.read_text(encoding="ascii").replace(
                "2 101 2 1", "2 101 9 1"
            )
            mesh.write_text(content, encoding="ascii")
            with self.assertRaisesRegex(ValueError, "unsupported MSH4 surface element type 9"):
                read_msh_surface_regions(mesh, ("wall", "inflow", "outflow"))


    def test_exports_msh41_closed_surface_region_patches_and_manifest(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            mesh, output = root / "surface.msh", root / "closed.stl"
            self._write_msh41(mesh)
            artifacts = export_msh_surface_regions(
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
            self._write_msh22(mesh, omit_outflow=True)
            with self.assertRaisesRegex(ValueError, "missing named regions"):
                read_msh_surface_regions(mesh, ("wall", "inflow", "outflow"))
            with self.assertRaisesRegex(ValueError, "unique"):
                read_msh_surface_regions(mesh, ("wall", "wall"))


if __name__ == "__main__":
    unittest.main()
