"""Tests for static Python cache-isolation policy checks."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from tools.verification.python_runtime_policy_audit import (
    find_dynamic_loader_violations,
)


class PythonRuntimePolicyAuditTest(unittest.TestCase):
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


if __name__ == "__main__":
    unittest.main()
