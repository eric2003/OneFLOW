"""Cross-platform smoke test for constructing the Qt Workbench without probing tools."""

from __future__ import annotations

import os
import tempfile
import unittest
from unittest.mock import patch

from PySide6.QtWidgets import QApplication

from tools.oneflow_gui.home_window import WorkbenchHomeWindow


class WorkbenchStartupTest(unittest.TestCase):
    def test_workbench_starts_without_probing_native_tools(self) -> None:
        with tempfile.TemporaryDirectory(prefix="oneflow-workbench-") as user_data:
            with patch.dict(
                os.environ,
                {
                    "ONEFLOW_HOME": user_data,
                    "QT_QPA_PLATFORM": "offscreen",
                },
            ):
                # Qt reads its platform plugin setting when QApplication is
                # created, so the headless environment must be active first.
                app = QApplication.instance() or QApplication([])
                window = WorkbenchHomeWindow()
                try:
                    self.assertEqual(window.windowTitle(), "OneFLOW Workbench")
                    self.assertTrue(
                        any(
                            button.text() == "Engineering Compliance..."
                            for button in window.findChildren(__import__(
                                "PySide6.QtWidgets", fromlist=["QPushButton"]
                            ).QPushButton)
                        )
                    )
                    self.assertFalse(
                        window._runtime_capability_service.has_snapshot,
                        "Workbench construction must not probe native tools",
                    )
                finally:
                    window.close()
                    app.processEvents()


if __name__ == "__main__":
    unittest.main()
