from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from grid.stl_to_gmsh.gmsh_mesh_reader import read_msh2_surface


MSH2 = """$MeshFormat
2.2 0 8
$EndMeshFormat
$PhysicalNames
2
2 1 "wall"
2 2 "main_left"
$EndPhysicalNames
$Nodes
4
10 0 0 0
20 1 0 0
30 0 1 0
40 0 0 1
$EndNodes
$Elements
4
1 1 2 1 1 10 20
2 2 2 1 1 10 20 30
3 2 2 2 2 10 30 40
4 4 2 1 1 10 20 30 40
$EndElements
"""


class GmshMeshReaderTest(unittest.TestCase):
    def read_fixture(self, content: str = MSH2):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        path = Path(temporary.name) / "surface.msh"
        path.write_text(content, encoding="utf-8")
        return read_msh2_surface(path, ("wall", "main_left"))

    def test_reads_nodes_triangles_and_physical_surface_groups(self):
        nodes, groups = self.read_fixture()
        self.assertEqual(set(nodes), {10, 20, 30, 40})
        self.assertEqual(groups["wall"], [(10, 20, 30)])
        self.assertEqual(groups["main_left"], [(10, 30, 40)])

    def test_ignores_line_volume_and_unrequested_elements(self):
        _nodes, groups = self.read_fixture()
        self.assertEqual(sum(map(len, groups.values())), 2)

    def test_rejects_msh4_and_binary_formats(self):
        with self.assertRaisesRegex(ValueError, "Only ASCII Gmsh MSH 2.2"):
            self.read_fixture(MSH2.replace("2.2 0 8", "4.1 0 8"))
        with self.assertRaisesRegex(ValueError, "Only ASCII Gmsh MSH 2.2"):
            self.read_fixture(MSH2.replace("2.2 0 8", "2.2 1 8"))

    def test_rejects_missing_required_physical_group(self):
        content = MSH2.replace("$PhysicalNames\n2\n", "$PhysicalNames\n1\n").replace('2 2 "main_left"\n', "")
        with self.assertRaisesRegex(ValueError, "required MSH2 Physical Surface groups are empty"):
            self.read_fixture(content)

    def test_rejects_quadrilateral_in_requested_surface_group(self):
        content = MSH2.replace(
            "3 2 2 2 2 10 30 40",
            "3 3 2 2 2 10 30 40 20",
        )
        with self.assertRaisesRegex(ValueError, "unsupported MSH2 surface element type 3"):
            self.read_fixture(content)

    def test_rejects_inconsistent_section_count(self):
        with self.assertRaisesRegex(ValueError, "Nodes count"):
            self.read_fixture(MSH2.replace("$Nodes\n4\n", "$Nodes\n5\n"))


if __name__ == "__main__":
    unittest.main()
