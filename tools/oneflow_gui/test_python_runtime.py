"""Tests for the repository-wide external Python bytecode cache bootstrap."""

from __future__ import annotations

import ctypes
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from oneflow_python_runtime import _is_relative_to, python_subprocess_environment


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]


class PythonRuntimeBootstrapTest(unittest.TestCase):
    def _run_isolated_import(self, package: str, extra_environment: dict[str, str] | None = None):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        root = Path(temporary.name) / "source"
        (root / "grid" / "stl_to_gmsh").mkdir(parents=True)
        (root / "tools").mkdir()
        shutil.copy2(REPOSITORY_ROOT / "oneflow_python_runtime.py", root)
        shutil.copy2(REPOSITORY_ROOT / "grid" / "__init__.py", root / "grid")
        shutil.copy2(REPOSITORY_ROOT / "tools" / "__init__.py", root / "tools")
        (root / "grid" / "stl_to_gmsh" / "__init__.py").write_text(
            '"""Test package."""\n', encoding="utf-8"
        )
        home = Path(temporary.name) / "home"
        environment = os.environ.copy()
        environment.pop("PYTHONPYCACHEPREFIX", None)
        environment.pop("ONEFLOW_HOME", None)
        environment["HOME"] = str(home)
        environment["USERPROFILE"] = str(home)
        environment["PYTHONPATH"] = str(root)
        if extra_environment:
            environment.update(extra_environment)
        # Python chooses the cache destination before the first package's
        # __init__.py executes. Set the prefix in the child environment first.
        if not environment.get("PYTHONPYCACHEPREFIX"):
            configured_home = environment.get("ONEFLOW_HOME", "").strip()
            cache_home = Path(configured_home).expanduser() if configured_home else home / ".oneflow"
            if configured_home and not cache_home.is_absolute():
                cache_home = home / ".oneflow"
            environment["PYTHONPYCACHEPREFIX"] = str(cache_home / "python" / "pycache")
        completed = subprocess.run(
            [
                sys.executable,
                "-c",
                f"import {package}; import sys; print(sys.pycache_prefix)",
            ],
            cwd=root,
            env=environment,
            check=True,
            capture_output=True,
            text=True,
        )
        return root, Path(completed.stdout.strip()).resolve(), home.resolve()

    def test_child_environment_exports_repository_root_without_losing_pythonpath(self):
        existing = str(Path.home() / "custom-python")
        environment = python_subprocess_environment(
            REPOSITORY_ROOT, environ={"PYTHONPATH": existing, "KEEP_ME": "yes"}
        )
        entries = environment["PYTHONPATH"].split(os.pathsep)
        self.assertEqual(Path(entries[0]).resolve(), REPOSITORY_ROOT.resolve())
        self.assertEqual(entries[1], existing)
        self.assertEqual(
            Path(environment["ONEFLOW_REPOSITORY_ROOT"]).resolve(),
            REPOSITORY_ROOT.resolve(),
        )
        self.assertEqual(environment["KEEP_ME"], "yes")

    def test_child_environment_rejects_a_directory_without_repository_markers(self):
        with tempfile.TemporaryDirectory() as temporary:
            with self.assertRaisesRegex(ValueError, "valid OneFLOW repository root"):
                python_subprocess_environment(Path(temporary))

    def test_grid_module_entry_uses_oneflow_home_cache_and_leaves_no_source_cache(self):
        root, cache, home = self._run_isolated_import("grid.stl_to_gmsh")
        self.assertEqual(cache, home / ".oneflow" / "python" / "pycache")
        self.assertTrue(cache.is_dir())
        self.assertEqual(list(root.rglob("__pycache__")), [])

    def test_tools_module_entry_honors_explicit_cache_prefix(self):
        with tempfile.TemporaryDirectory() as temporary:
            explicit = Path(temporary) / "explicit-cache"
            root, cache, _ = self._run_isolated_import(
                "tools", {"PYTHONPYCACHEPREFIX": str(explicit)}
            )
            self.assertEqual(cache, explicit.resolve())
            self.assertEqual(list(root.rglob("__pycache__")), [])

    def test_oneflow_home_override_is_shared_by_package_bootstrap(self):
        with tempfile.TemporaryDirectory() as temporary:
            user_root = Path(temporary) / "oneflow-data"
            root, cache, _ = self._run_isolated_import(
                "grid", {"ONEFLOW_HOME": str(user_root)}
            )
            self.assertEqual(cache, user_root.resolve() / "python" / "pycache")
            self.assertEqual(list(root.rglob("__pycache__")), [])

    @unittest.skipUnless(os.name == "nt", "Windows 8.3 aliases only")
    def test_cache_checkout_containment_recognizes_windows_short_path_alias(self):
        with tempfile.TemporaryDirectory(prefix="oneflow-cache-boundary-", dir=str(Path.home())) as temporary:
            long_root = Path(temporary)
            buffer = ctypes.create_unicode_buffer(32768)
            get_short_path = ctypes.windll.kernel32.GetShortPathNameW
            get_short_path.argtypes = [ctypes.c_wchar_p, ctypes.c_wchar_p, ctypes.c_uint]
            get_short_path.restype = ctypes.c_uint
            length = get_short_path(str(long_root), buffer, len(buffer))
            if not length or length >= len(buffer):
                self.skipTest("Windows did not provide an 8.3 short path")
            short_root = Path(buffer.value)
            if os.path.normcase(str(short_root)) == os.path.normcase(str(long_root)):
                self.skipTest("8.3 short names are disabled for this temporary directory")
            self.assertTrue(_is_relative_to(short_root / "cache" / "pycache", long_root))
            self.assertFalse(_is_relative_to(Path(temporary).parent / "outside", long_root))


if __name__ == "__main__":
    unittest.main()
