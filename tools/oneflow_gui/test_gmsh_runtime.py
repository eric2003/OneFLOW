"""Tests for the shared Gmsh discovery and version contract."""

from __future__ import annotations

import subprocess
import tempfile
import unittest
from pathlib import Path

from tools.oneflow_gui.gmsh_runtime import REQUIRED_GMSH_VERSION, probe_gmsh


class GmshRuntimeTest(unittest.TestCase):
    def test_required_version_is_pinned(self) -> None:
        self.assertEqual(REQUIRED_GMSH_VERSION, "4.15.2")

    def test_missing_executable_is_unavailable_not_failure(self) -> None:
        result = probe_gmsh(discoverer=lambda *args, **kwargs: None)
        self.assertEqual(result.status, "UNAVAILABLE")

    def test_exact_version_is_available(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            executable = Path(directory) / "gmsh"
            executable.touch()
            result = probe_gmsh(
                discoverer=lambda *args, **kwargs: executable,
                process_runner=lambda command, **kwargs: subprocess.CompletedProcess(
                    command, 0, stdout="Gmsh 4.15.2", stderr=""
                ),
            )
            self.assertEqual(result.status, "AVAILABLE")
            self.assertEqual(result.version, "4.15.2")
            self.assertEqual(result.path, executable.resolve())

    def test_version_format_is_canonical_across_supported_platforms(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            executable = Path(directory) / "gmsh"
            executable.touch()
            for platform_name in ("windows", "linux", "darwin"):
                for output in ("Gmsh 4.15.2", "4.15.2"):
                    with self.subTest(platform=platform_name, output=output):
                        result = probe_gmsh(
                            platform_name=platform_name,
                            discoverer=lambda *args, **kwargs: executable,
                            process_runner=lambda command, **kwargs: subprocess.CompletedProcess(
                                command, 0, stdout=output, stderr=""
                            ),
                        )
                        self.assertEqual(result.status, "AVAILABLE")
                        self.assertEqual(result.version, "4.15.2")

    def test_wrong_version_is_failure_not_optional_skip(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            executable = Path(directory) / "gmsh"
            executable.touch()
            result = probe_gmsh(
                discoverer=lambda *args, **kwargs: executable,
                process_runner=lambda command, **kwargs: subprocess.CompletedProcess(
                    command, 0, stdout="4.15.3", stderr=""
                ),
            )
            self.assertEqual(result.status, "FAIL")
            self.assertIn("expected 4.15.2", result.detail)

    def test_nonzero_probe_is_failure(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            executable = Path(directory) / "gmsh"
            executable.touch()
            result = probe_gmsh(
                discoverer=lambda *args, **kwargs: executable,
                process_runner=lambda command, **kwargs: subprocess.CompletedProcess(
                    command, 9, stdout="", stderr="broken runtime"
                ),
            )
            self.assertEqual(result.status, "FAIL")
            self.assertIn("broken runtime", result.detail)


if __name__ == "__main__":
    unittest.main()
