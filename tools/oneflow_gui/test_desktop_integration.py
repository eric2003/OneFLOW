"""Tests for native desktop folder opening across supported platforms."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock

from tools.oneflow_gui.desktop_integration import open_directory


class DesktopIntegrationTest(unittest.TestCase):
    def test_windows_uses_registered_shell_association(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            startfile = Mock()
            result = open_directory(
                directory,
                platform_name="win32",
                startfile=startfile,
            )

        self.assertIsNone(result)
        startfile.assert_called_once_with(str(Path(directory).resolve()))

    def test_macos_uses_open_and_detaches(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            launcher = Mock()
            open_directory(
                directory,
                platform_name="darwin",
                process_launcher=launcher,
            )

        args, kwargs = launcher.call_args
        self.assertEqual(args[0], ["open", str(Path(directory).resolve())])
        self.assertTrue(kwargs["start_new_session"])

    def test_linux_uses_xdg_open_and_detaches(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            launcher = Mock()
            open_directory(
                directory,
                platform_name="linux",
                process_launcher=launcher,
            )

        args, kwargs = launcher.call_args
        self.assertEqual(args[0], ["xdg-open", str(Path(directory).resolve())])
        self.assertTrue(kwargs["start_new_session"])


if __name__ == "__main__":
    unittest.main()
