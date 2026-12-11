"""GUI entry and command-contract tests for native STL inspection."""

from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication, QPushButton

from tools.oneflow_gui.mesh_generation_dialog import MeshGenerationDialog
from tools.oneflow_gui.stl_inspection_dialog import (
    StlInspectionDialog,
    build_stl_inspection_arguments,
)

_APP = QApplication.instance() or QApplication([])


class NativeStlInspectionDialogTest(unittest.TestCase):
    def test_mesh_generation_hub_opens_native_inspection_dialog(self) -> None:
        root = Path(__file__).resolve().parents[2]
        hub = MeshGenerationDialog(root)
        try:
            button = next(
                item for item in hub.findChildren(QPushButton)
                if item.objectName() == "stlInspectionButton"
            )
            self.assertIn("Native C++", button.text())
            with patch(
                "tools.oneflow_gui.mesh_generation_dialog.StlInspectionDialog"
            ) as dialog_type:
                button.click()
            dialog_type.assert_called_once_with(root.resolve(), hub)
            dialog_type.return_value.exec.assert_called_once()
        finally:
            hub.close()

    def test_dialog_builds_native_inspection_command_and_optional_report(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "sample.stl"
            report = root / "sample_inspection.json"
            dialog = StlInspectionDialog(root)
            try:
                dialog.input_path.setText(str(source))
                dialog.report_path.setText(str(report))
                arguments = build_stl_inspection_arguments(source, report, 1.0e-8)
                self.assertEqual(
                    arguments[:6],
                    [
                        "inspect-stl", "--input", str(source),
                        "--output", str(report),
                    ],
                )
                self.assertEqual(arguments[6], "--topology-weld-tolerance")
                self.assertAlmostEqual(float(arguments[7]), 1.0e-8)
                defaults = build_stl_inspection_arguments(source)
                self.assertEqual(defaults[:3], ["inspect-stl", "--input", str(source)])
                self.assertAlmostEqual(float(defaults[-1]), 1.0e-9)
            finally:
                dialog.close()

    def test_command_builder_rejects_invalid_tolerance(self) -> None:
        for tolerance in (0.0, -1.0, float("inf"), float("nan")):
            with self.subTest(tolerance=tolerance):
                with self.assertRaises(ValueError):
                    build_stl_inspection_arguments(Path("input.stl"), None, tolerance)


if __name__ == "__main__":
    unittest.main()
