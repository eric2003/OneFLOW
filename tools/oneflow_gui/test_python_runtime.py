"""Tests for the repository-wide external Python bytecode cache bootstrap."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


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


if __name__ == "__main__":
    unittest.main()
