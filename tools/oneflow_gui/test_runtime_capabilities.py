"""Tests for lazy runtime capability snapshots and injected probes."""

from __future__ import annotations

import subprocess
import tempfile
import unittest
from pathlib import Path

from tools.oneflow_gui.runtime_capabilities import RuntimeCapabilityService


class RuntimeCapabilityServiceTest(unittest.TestCase):
    def _document(self):
        return {"schema_version": 1, "oneflow": {"version": "1.0"}, "build": {"compiler": "test"}, "dependencies": []}

    def test_snapshot_is_lazy_cached_and_explicitly_refreshable(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            solver, geometry, gmsh = (root / name for name in ("OneFLOW", "GeometryCLI", "gmsh"))
            for path in (solver, geometry, gmsh):
                path.write_text("placeholder", encoding="utf-8")
            calls = {"runtime": 0, "process": 0}
            def runtime_query(path):
                calls["runtime"] += 1
                return self._document()
            def process_runner(command, **kwargs):
                calls["process"] += 1
                output = "Gmsh 4.15.2" if command[-1] == "-version" else "pipe-bend\\ns-bend"
                return subprocess.CompletedProcess(command, 0, stdout=output, stderr="")
            service = RuntimeCapabilityService(
                root, executable_provider=lambda: solver,
                environ={"ONEFLOW_HOME": str(root / "user-data")},
                runtime_query=runtime_query,
                geometry_discoverer=lambda repo, env, platform_name=None: geometry,
                gmsh_discoverer=lambda env, platform_name=None: gmsh,
                process_runner=process_runner,
            )
            self.assertFalse(service.has_snapshot)
            first = service.snapshot()
            self.assertTrue(service.has_snapshot)
            self.assertEqual(first.oneflow.status, "available")
            self.assertEqual(first.geometry_cli.status, "available")
            self.assertEqual(first.gmsh.status, "available")
            self.assertEqual(first.gmsh.version, "4.15.2")
            self.assertEqual(first.user_data_root, (root / "user-data").resolve())
            self.assertIs(service.snapshot(), first)
            with self.assertRaises(TypeError):
                first.environment_document["schema_version"] = 9
            self.assertEqual(calls, {"runtime": 1, "process": 2})
            second = service.refresh()
            self.assertIsNot(second, first)
            self.assertEqual(calls, {"runtime": 2, "process": 4})

    def test_gmsh_version_contract_is_numeric_on_all_supported_platforms(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            solver, geometry, gmsh = (root / name for name in ("OneFLOW", "GeometryCLI", "gmsh"))
            for path in (solver, geometry, gmsh):
                path.write_text("placeholder", encoding="utf-8")

            for platform_name in ("windows", "linux", "darwin"):
                with self.subTest(platform=platform_name):
                    def process_runner(command, **kwargs):
                        output = "Gmsh 4.15.2" if command[-1] == "-version" else "pipe-bend\\ns-bend"
                        return subprocess.CompletedProcess(command, 0, stdout=output, stderr="")

                    service = RuntimeCapabilityService(
                        root,
                        executable_provider=lambda: solver,
                        environ={},
                        platform_name=platform_name,
                        runtime_query=lambda path: self._document(),
                        geometry_discoverer=lambda *args, **kwargs: geometry,
                        gmsh_discoverer=lambda *args, **kwargs: gmsh,
                        process_runner=process_runner,
                    )
                    snapshot = service.snapshot()
                    self.assertEqual(snapshot.platform_key, platform_name)
                    self.assertEqual(snapshot.gmsh.status, "available")
                    self.assertEqual(snapshot.gmsh.version, "4.15.2")

    def test_gmsh_version_contract_is_numeric_on_all_supported_platforms(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            solver, geometry, gmsh = (root / name for name in ("OneFLOW", "GeometryCLI", "gmsh"))
            for path in (solver, geometry, gmsh):
                path.write_text("placeholder", encoding="utf-8")

            for platform_name in ("windows", "linux", "darwin"):
                with self.subTest(platform=platform_name):
                    def process_runner(command, **kwargs):
                        output = "Gmsh 4.15.2" if command[-1] == "-version" else "pipe-bend\\ns-bend"
                        return subprocess.CompletedProcess(command, 0, stdout=output, stderr="")

                    service = RuntimeCapabilityService(
                        root,
                        executable_provider=lambda: solver,
                        environ={},
                        platform_name=platform_name,
                        runtime_query=lambda path: self._document(),
                        geometry_discoverer=lambda *args, **kwargs: geometry,
                        gmsh_discoverer=lambda *args, **kwargs: gmsh,
                        process_runner=process_runner,
                    )
                    snapshot = service.snapshot()
                    self.assertEqual(snapshot.platform_key, platform_name)
                    self.assertEqual(snapshot.gmsh.status, "available")
                    self.assertEqual(snapshot.gmsh.version, "4.15.2")

    def test_missing_tools_and_incompatible_user_root_remain_distinct(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            def missing_geometry(*args, **kwargs):
                raise FileNotFoundError("no Geometry CLI")
            service = RuntimeCapabilityService(
                root, executable_provider=lambda: root / "missing-OneFLOW",
                environ={"ONEFLOW_HOME": r"C:\Users\eric\.oneflow"}, platform_name="linux",
                geometry_discoverer=missing_geometry,
                gmsh_discoverer=lambda *args, **kwargs: None,
            )
            snapshot = service.snapshot()
            self.assertEqual(snapshot.oneflow.status, "not_found")
            self.assertEqual(snapshot.geometry_cli.status, "not_found")
            self.assertEqual(snapshot.gmsh.status, "not_found")
            self.assertEqual(snapshot.user_data_status, "invalid_configuration")
            self.assertEqual(snapshot.user_data_root, (Path.home() / ".oneflow").resolve())
            self.assertIn("Windows path", snapshot.user_data_detail)

    def test_failed_safe_probe_is_not_reported_as_available(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            solver, geometry, gmsh = (root / name for name in ("OneFLOW", "GeometryCLI", "gmsh"))
            for path in (solver, geometry, gmsh):
                path.write_text("placeholder", encoding="utf-8")
            def process_runner(command, **kwargs):
                return subprocess.CompletedProcess(command, 7, stdout="", stderr="probe failed")
            service = RuntimeCapabilityService(
                root, executable_provider=lambda: solver, environ={},
                runtime_query=lambda path: self._document(),
                geometry_discoverer=lambda *args, **kwargs: geometry,
                gmsh_discoverer=lambda *args, **kwargs: gmsh,
                process_runner=process_runner,
            )
            snapshot = service.snapshot()
            self.assertEqual(snapshot.oneflow.status, "available")
            self.assertEqual(snapshot.geometry_cli.status, "failed")
            self.assertEqual(snapshot.gmsh.status, "failed")
            self.assertIn("probe failed", snapshot.geometry_cli.detail)


if __name__ == "__main__":
    unittest.main()
