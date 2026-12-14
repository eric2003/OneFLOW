"""Platform-specific executable discovery tests."""

from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from tools.oneflow_gui.executable_discovery import (
    ExecutableNotFoundError,
    discover_gmsh_executable,
    default_executable_path,
    discover_geometry_executable,
    executable_candidates,
)


class ExecutableDiscoveryTest(unittest.TestCase):
    def test_gmsh_explicit_override_is_shared_and_host_independent(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            executable = Path(directory) / "gmsh-custom"
            executable.write_text("", encoding="utf-8")
            self.assertEqual(
                discover_gmsh_executable({"GMSH_EXECUTABLE": str(executable)}),
                executable.resolve(),
            )

    def test_gmsh_path_lookup_uses_host_profile_names(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            executable = Path(directory) / "gmsh"
            executable.write_text("", encoding="utf-8")
            calls = []
            def lookup(name, search_path):
                calls.append(name)
                return str(executable) if name == "gmsh" else None
            found = discover_gmsh_executable({"PATH": directory}, platform_name="posix", path_lookup=lookup)
            self.assertEqual(found, executable.resolve())
            self.assertEqual(calls, ["gmsh", "gmsh.exe"])

    def test_foreign_explicit_tool_paths_are_ignored(self) -> None:
        if os.name == "nt":
            foreign = "/home/runner/OneFLOW"
            expected = "OneFLOW.exe"
        else:
            foreign = r"C:\Users\runner\OneFLOW"
            expected = "OneFLOW"
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            expected_path = (
                root / "build" / "bin" / "Debug" / expected
                if os.name == "nt"
                else root / "build" / "bin" / expected
            )
            self.assertEqual(
                default_executable_path(root, "Debug", environ={"ONEFLOW_EXECUTABLE": foreign}),
                expected_path.resolve(),
            )
            gmsh = discover_gmsh_executable(
                {"GMSH_EXECUTABLE": foreign, "PATH": ""},
                path_lookup=lambda name, path: None,
            )
            self.assertNotEqual(gmsh, Path(foreign).resolve())
            with self.assertRaises(ExecutableNotFoundError) as context:
                discover_geometry_executable(
                    root, {"ONEFLOW_GEOMETRY_EXECUTABLE": foreign, "PATH": ""},
                    path_lookup=lambda name, path: None,
                )
            message = str(context.exception)
            self.assertIn("Rejected configured override", message)
            searched = message.split("Searched:\\n", 1)[1]
            self.assertNotIn(foreign, searched)

    def test_platform_profile_owns_platform_specific_candidates(self) -> None:
        from tools.oneflow_gui.runtime_platform import platform_profile
        windows = platform_profile("windows")
        posix = platform_profile("linux")
        self.assertTrue(windows.is_windows)
        self.assertEqual(windows.executable_suffixes[0], ".exe")
        self.assertFalse(posix.is_windows)
        self.assertEqual(posix.executable_suffixes[0], "")

    def test_missing_geometry_cli_uses_compatible_domain_exception(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            with patch("tools.oneflow_gui.executable_discovery.shutil.which", return_value=None):
                with self.assertRaises(ExecutableNotFoundError):
                    discover_geometry_executable(Path(directory), {"PATH": ""}, platform_name="posix")
            error = ExecutableNotFoundError("missing")
            self.assertIsInstance(error, FileNotFoundError)
            self.assertIsInstance(error, RuntimeError)

    def test_default_solver_path_uses_single_configuration_posix_output(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            executable = root / "build" / "bin" / "OneFLOW"
            executable.parent.mkdir(parents=True)
            executable.write_text("", encoding="utf-8")
            executable.chmod(0o755)

            self.assertEqual(
                default_executable_path(root, "Debug", platform_name="posix"),
                executable.resolve(),
            )

    def test_default_solver_path_prefers_existing_posix_configuration_output(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            executable = root / "build" / "bin" / "Release" / "OneFLOW"
            executable.parent.mkdir(parents=True)
            executable.write_text("", encoding="utf-8")
            executable.chmod(0o755)

            self.assertEqual(
                default_executable_path(root, "Release", platform_name="posix"),
                executable.resolve(),
            )

    def test_default_solver_path_prefers_valid_environment_override(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "repo"
            configured = Path(directory) / "custom" / (
                "OneFLOW.exe" if os.name == "nt" else "OneFLOW"
            )
            configured.parent.mkdir(parents=True)
            configured.write_text("", encoding="utf-8")

            self.assertEqual(
                default_executable_path(
                    root,
                    "Debug",
                    environ={"ONEFLOW_EXECUTABLE": str(configured)},
                ),
                configured.resolve(),
            )

    def test_default_solver_path_ignores_missing_environment_override(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            build = (
                root / "build" / "bin" / "Debug" / "OneFLOW.exe"
                if os.name == "nt"
                else root / "build" / "bin" / "OneFLOW"
            )
            build.parent.mkdir(parents=True)
            build.write_text("", encoding="utf-8")

            self.assertEqual(
                default_executable_path(
                    root,
                    "Debug",
                    environ={"ONEFLOW_EXECUTABLE": str(root / "missing")},
                ),
                build.resolve(),
            )

    def test_default_solver_path_uses_windows_configuration_and_suffix(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            expected = root / "build" / "bin" / "Debug" / "OneFLOW.exe"

            self.assertEqual(
                default_executable_path(root, "Debug", platform_name="nt"),
                expected.resolve(),
            )

    def test_posix_candidates_use_unsuffixed_build_output_and_path_fallback(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "repo"
            executable = Path(directory) / "bin" / "OneFLOW"
            executable.parent.mkdir(parents=True)
            executable.write_text("", encoding="utf-8")
            executable.chmod(0o755)

            lookup_calls: list[tuple[str, str | None]] = []

            def find_on_path(name: str, search_path: str | None) -> str:
                lookup_calls.append((name, search_path))
                return str(executable)

            candidates = executable_candidates(
                root,
                {"PATH": str(executable.parent)},
                platform_name="posix",
                path_lookup=find_on_path,
            )

            self.assertEqual(candidates[0], (root / "build" / "bin" / "OneFLOW").resolve())
            self.assertEqual(candidates[1], (root / "build" / "bin" / "Debug" / "OneFLOW").resolve())
            self.assertEqual(candidates[2], (root / "build" / "bin" / "Release" / "OneFLOW").resolve())
            self.assertIn(executable.resolve(), candidates)
            self.assertEqual(lookup_calls, [("OneFLOW", str(executable.parent))])
            self.assertFalse(any(path.name.endswith(".exe") for path in candidates))

    def test_explicit_solver_executable_is_preferred(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "repo"
            configured = Path(directory) / "custom" / ("OneFLOW.exe" if os.name == "nt" else "OneFLOW")
            configured.parent.mkdir(parents=True)
            configured.write_text("", encoding="utf-8")
            if os.name != "nt":
                configured.chmod(0o755)
            candidates = executable_candidates(
                root, {"ONEFLOW_EXECUTABLE": str(configured), "PATH": ""}
            )
            self.assertEqual(candidates[0], configured.resolve())

    def test_missing_explicit_solver_executable_does_not_mask_build_candidates(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            build = (
                root / "build" / "bin" / "Debug" / "OneFLOW.exe"
                if os.name == "nt"
                else root / "build" / "bin" / "OneFLOW"
            )
            build.parent.mkdir(parents=True)
            build.write_text("", encoding="utf-8")
            candidates = executable_candidates(
                root, {"ONEFLOW_EXECUTABLE": str(root / "missing"), "PATH": ""}
            )
            self.assertEqual(candidates[0], build.resolve())

    def test_native_path_lookup_finds_host_executable(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "repo"
            binary_directory = Path(directory) / "bin"
            binary_directory.mkdir()
            executable_name = "OneFLOW.exe" if os.name == "nt" else "OneFLOW"
            executable = binary_directory / executable_name
            executable.write_text("", encoding="utf-8")
            if os.name != "nt":
                executable.chmod(0o755)

            candidates = executable_candidates(
                root,
                {"PATH": str(binary_directory)},
            )

            self.assertIn(executable.resolve(), candidates)

    def test_windows_path_fallback_uses_native_executable_name(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "repo"
            executable = Path(directory) / "bin" / "OneFLOW.exe"
            executable.parent.mkdir(parents=True)
            executable.write_text("", encoding="utf-8")
            lookup_calls: list[tuple[str, str | None]] = []

            def find_on_path(name: str, search_path: str | None) -> str:
                lookup_calls.append((name, search_path))
                return str(executable)

            candidates = executable_candidates(
                root,
                {"PATH": str(executable.parent)},
                platform_name="nt",
                path_lookup=find_on_path,
            )

            self.assertIn(executable.resolve(), candidates)
            self.assertEqual(
                lookup_calls,
                [("OneFLOW.exe", str(executable.parent))],
            )

    def test_geometry_executable_path_fallback_passes_path_by_keyword(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "repo"
            binary_directory = Path(directory) / "bin"
            binary_directory.mkdir()
            executable = binary_directory / "OneFLOW_Geometry_CLI"
            executable.write_text("", encoding="utf-8")
            executable.chmod(0o755)

            with patch(
                "tools.oneflow_gui.executable_discovery.shutil.which",
                return_value=str(executable),
            ) as which:
                found = discover_geometry_executable(
                    root,
                    {"PATH": str(binary_directory)},
                    platform_name="posix",
                )

            self.assertEqual(found, executable.resolve())
            which.assert_called_once_with(
                "OneFLOW_Geometry_CLI",
                path=str(binary_directory),
            )

    def test_windows_candidates_use_configuration_specific_executable(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            candidates = executable_candidates(
                root,
                {"ProgramFiles": str(root / "Program Files")},
                platform_name="nt",
            )

            self.assertEqual(
                candidates[:2],
                [
                    (root / "build" / "bin" / "Debug" / "OneFLOW.exe").resolve(),
                    (root / "build" / "bin" / "Release" / "OneFLOW.exe").resolve(),
                ],
            )
            self.assertFalse(any(path.name == "OneFLOW" for path in candidates))


if __name__ == "__main__":
    unittest.main()
