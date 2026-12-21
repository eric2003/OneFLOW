"""GUI entry and command-contract tests for native STL conversion."""

from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication, QPushButton

from tools.oneflow_gui.mesh_generation_dialog import MeshGenerationDialog
from tools.oneflow_gui.stl_format_conversion_dialog import (
    StlFormatConversionDialog,
    build_stl_conversion_arguments,
)

_APP = QApplication.instance() or QApplication([])


class NativeStlConversionDialogTest(unittest.TestCase):
    def test_mesh_generation_hub_opens_native_stl_conversion_dialog(self) -> None:
        root = Path(__file__).resolve().parents[2]
        hub = MeshGenerationDialog(root)
        try:
            button = next(
                item for item in hub.findChildren(QPushButton)
                if item.objectName() == "stlFormatConversionButton"
            )
            self.assertIn("Native C++", button.text())
            with patch(
                "tools.oneflow_gui.mesh_generation_dialog.StlFormatConversionDialog"
            ) as dialog_type:
                button.click()
            dialog_type.assert_called_once_with(root.resolve(), hub)
            dialog_type.return_value.exec.assert_called_once()
        finally:
            hub.close()

    def test_dialog_suggests_separate_output_and_native_cli_arguments(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "sample.stl"
            dialog = StlFormatConversionDialog(root)
            try:
                dialog.input_path.setText(str(source))
                dialog._update_suggested_output()
                self.assertEqual(
                    Path(dialog.output_path.text()),
                    root / "sample_binary.stl",
                )
                self.assertEqual(
                    build_stl_conversion_arguments(
                        source, root / "sample_binary.stl", "binary"
                    ),
                    [
                        "convert-stl", "--input", str(source),
                        "--output", str(root / "sample_binary.stl"),
                        "--format", "binary",
                    ],
                )
                dialog.output_format.setCurrentIndex(
                    dialog.output_format.findData("ascii")
                )
                self.assertEqual(
                    Path(dialog.output_path.text()),
                    root / "sample_ascii.stl",
                )
            finally:
                dialog.close()

    def test_command_builder_rejects_unsupported_format(self) -> None:
        with self.assertRaises(ValueError):
            build_stl_conversion_arguments(
                Path("input.stl"), Path("output.stl"), "auto"
            )


if __name__ == "__main__":
    unittest.main()
