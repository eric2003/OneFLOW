"""Contract tests for Gmsh-driven sparse STL surface remeshing."""
from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication, QPushButton
from grid.stl_to_gmsh.remesh_sparse_surface import write_geo, write_two_triangle_rectangle
from tools.oneflow_gui.mesh_generation_dialog import MeshGenerationDialog
from tools.oneflow_gui.stl_surface_remesh_dialog import StlSurfaceRemeshDialog

_APP = QApplication.instance() or QApplication([])


class SparseSurfaceRemeshTest(unittest.TestCase):
    def test_demo_is_exactly_two_triangles_and_geo_delegates_remeshing_to_gmsh(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / "rectangle.stl"
            write_two_triangle_rectangle(source, 10.0, 4.0)
            text = source.read_text(encoding="ascii")
            self.assertEqual(text.count("facet normal"), 2)
            mesh = root / "rectangle.msh"
            geo = root / "rectangle.geo"
            write_geo(source, mesh, geo, 0.25)
            geo_text = geo.read_text(encoding="utf-8")
            self.assertIn("ClassifySurfaces", geo_text)
            self.assertIn("CreateGeometry", geo_text)
            self.assertIn("Mesh 2", geo_text)
            self.assertIn("Mesh.MeshSizeMax = 0.25", geo_text)
            self.assertNotIn("For ", geo_text)

    def test_gui_exposes_demo_and_gmsh_remeshing_controls(self):
        root = Path(__file__).resolve().parents[2]
        hub = MeshGenerationDialog(root)
        dialog = StlSurfaceRemeshDialog(root, hub)
        try:
            button = next(
                item for item in hub.findChildren(QPushButton)
                if item.objectName() == "stlSurfaceRemeshingButton"
            )
            self.assertIn("Reparameterization", button.text())
            self.assertIsNotNone(dialog.findChild(QPushButton, "surfaceRemeshCreateDemo"))
            self.assertIsNotNone(dialog.findChild(QPushButton, "surfaceRemeshRun"))
            self.assertIn("--create-demo", " ".join(dialog._arguments(demo=True)))
        finally:
            dialog.close()
            hub.close()


if __name__ == "__main__":
    unittest.main()
