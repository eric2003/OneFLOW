"""Tests for static Python cache-isolation policy checks."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from tools.verification.python_runtime_policy_audit import (
    find_dynamic_loader_violations,
    find_repository_policy_violations,
)


class PythonRuntimePolicyAuditTest(unittest.TestCase):

    def test_requires_runner_temp_for_workflow_runtime_data(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "grid" / "stl_to_gmsh").mkdir(parents=True)
            (root / "grid" / "__init__.py").write_text(
                "configure_python_runtime()\\n", encoding="utf-8"
            )
            (root / "tools").mkdir()
            (root / "tools" / "__init__.py").write_text(
                "configure_python_runtime()\\n", encoding="utf-8"
            )
            (root / ".gitignore").write_text(
                "**/__pycache__/\\n*.py[cod]\\n.pytest_cache/\\n"
                ".mypy_cache/\\n.ruff_cache/\\n",
                encoding="utf-8",
            )
            workflow = root / ".github" / "workflows" / "python-tools.yml"
            workflow.parent.mkdir(parents=True)
            workflow.write_text(
                "env:\\n  ONEFLOW_HOME: ${{ github.workspace }}/../oneflow-user-data\\n"
                "  PYTHONPYCACHEPREFIX: ${{ github.workspace }}/../oneflow-user-data/python/pycache\\n"
                "run: python -m compileall .\\n",
                encoding="utf-8",
            )
            violations = find_repository_policy_violations(root)
            self.assertTrue(
                any("RUNNER_TEMP" in item for item in violations),
                violations,
            )

    def test_accepts_runner_temp_runtime_environment(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "grid" / "stl_to_gmsh").mkdir(parents=True)
            (root / "grid" / "__init__.py").write_text(
                "configure_python_runtime()\\n", encoding="utf-8"
            )
            (root / "tools").mkdir()
            (root / "tools" / "__init__.py").write_text(
                "configure_python_runtime()\\n", encoding="utf-8"
            )
            (root / ".gitignore").write_text(
                "**/__pycache__/\\n*.py[cod]\\n.pytest_cache/\\n"
                ".mypy_cache/\\n.ruff_cache/\\n",
                encoding="utf-8",
            )
            workflow = root / ".github" / "workflows" / "python-tools.yml"
            workflow.parent.mkdir(parents=True)
            workflow.write_text(
                "shell: pwsh\\n$env:RUNNER_TEMP\\n$env:GITHUB_ENV\\n"
                "ONEFLOW_HOME=$oneflowHome\\nPYTHONPYCACHEPREFIX=$pythonCache\\nRUFF_CACHE_DIR=$ruffCache\\n"
                "run: python -m compileall .\\n",
                encoding="utf-8",
            )
            self.assertEqual(find_repository_policy_violations(root), [])

    def test_rejects_dynamic_loader_before_cache_bootstrap(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            entry = root / "grid" / "stl_to_gmsh" / "3d" / "case" / "run_case.py"
            entry.parent.mkdir(parents=True)
            entry.write_text(
                "import importlib.util\n"
                "spec = importlib.util.spec_from_file_location('helper', 'helper.py')\n",
                encoding="utf-8",
            )
            violations = find_dynamic_loader_violations(root)
            self.assertEqual(len(violations), 1)
            self.assertIn("shared cache bootstrap", violations[0])

    def test_accepts_dynamic_loader_after_shared_bootstrap(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            entry = root / "grid" / "stl_to_gmsh" / "3d" / "case" / "run_case.py"
            entry.parent.mkdir(parents=True)
            entry.write_text(
                "from oneflow_python_runtime import configure_python_runtime\n"
                "configure_python_runtime()\n"
                "import importlib.util\n"
                "spec = importlib.util.spec_from_file_location('helper', 'helper.py')\n",
                encoding="utf-8",
            )
            self.assertEqual(find_dynamic_loader_violations(root), [])

    def test_rejects_runpy_loader_before_cache_bootstrap(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            entry = root / "grid" / "stl_to_gmsh" / "3d" / "case" / "run_case.py"
            entry.parent.mkdir(parents=True)
            entry.write_text(
                "import runpy\nrunpy.run_path('helper.py')\n",
                encoding="utf-8",
            )
            violations = find_dynamic_loader_violations(root)
            self.assertEqual(len(violations), 1)
            self.assertIn("shared cache bootstrap", violations[0])

    def test_rejects_grid_import_as_a_dynamic_loader_bootstrap(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            entry = root / "grid" / "stl_to_gmsh" / "3d" / "case" / "run_case.py"
            entry.parent.mkdir(parents=True)
            entry.write_text(
                "from grid.stl_import.reader import read_stl\n"
                "import runpy\n"
                "runpy.run_path('helper.py')\n",
                encoding="utf-8",
            )
            violations = find_dynamic_loader_violations(root)
            self.assertEqual(len(violations), 1)
            self.assertIn("shared cache bootstrap", violations[0])

    def test_rejects_grid_import_without_repository_path_bootstrap(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            entry = root / "grid" / "stl_to_gmsh" / "3d" / "case" / "run_case.py"
            entry.parent.mkdir(parents=True)
            entry.write_text(
                "import grid  # noqa: F401 -- package initialization applies the shared runtime bootstrap\\n"
                "import runpy\\n"
                "runpy.run_path('helper.py')\\n",
                encoding="utf-8",
            )
            violations = find_dynamic_loader_violations(root)
            self.assertEqual(len(violations), 1)
            self.assertIn("shared cache bootstrap", violations[0])

    def test_accepts_grid_package_bootstrap_after_repository_path_setup(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            entry = root / "grid" / "stl_to_gmsh" / "3d" / "case" / "run_case.py"
            entry.parent.mkdir(parents=True)
            entry.write_text(
                "REPOSITORY_ROOT = Path('/repo')\\n"
                "if str(REPOSITORY_ROOT) not in sys.path:\\n"
                "    sys.path.insert(0, str(REPOSITORY_ROOT))\\n"
                "import grid  # noqa: F401 -- package initialization applies the shared runtime bootstrap\\n"
                "import runpy\\n"
                "runpy.run_path('helper.py')\\n",
                encoding="utf-8",
            )
            self.assertEqual(find_dynamic_loader_violations(root), [])

    def test_accepts_runpy_loader_after_shared_bootstrap(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            entry = root / "grid" / "stl_to_gmsh" / "3d" / "case" / "run_case.py"
            entry.parent.mkdir(parents=True)
            entry.write_text(
                "from oneflow_python_runtime import configure_python_runtime\n"
                "configure_python_runtime()\n"
                "import runpy\n"
                "runpy.run_path('helper.py')\n",
                encoding="utf-8",
            )
            self.assertEqual(find_dynamic_loader_violations(root), [])

    def test_requires_filesystem_identity_for_source_artifact_audit(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            audit = root / "tools" / "verification" / "python_source_artifact_audit.py"
            audit.parent.mkdir(parents=True)
            audit.write_text("relative_path_within(path, root)\npath.relative_to(root)\n", encoding="utf-8")
            violations = find_repository_policy_violations(root)
            self.assertTrue(any("relative_path_within" in item for item in violations), violations)


if __name__ == "__main__":
    unittest.main()
