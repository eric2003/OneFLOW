"""Tests for the Python source-artifact audit and cleanup."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from tools.verification.python_source_artifact_audit import (
    clean_source_artifacts,
    find_source_artifacts,
)


class PythonSourceArtifactAuditTest(unittest.TestCase):
    def test_detects_bytecode_and_tool_cache_directories(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            bytecode = root / "grid" / "__pycache__"
            bytecode.mkdir(parents=True)
            (bytecode / "case.cpython-313.pyc").write_bytes(b"cache")
            pytest_cache = root / ".pytest_cache"
            pytest_cache.mkdir()
            (root / "tools" / "module.pyc").parent.mkdir()
            (root / "tools" / "module.pyc").write_bytes(b"cache")

            found = find_source_artifacts(root)
            self.assertEqual(
                {path.relative_to(root).as_posix() for path in found},
                {"grid/__pycache__", ".pytest_cache", "tools/module.pyc"},
            )

    def test_cleanup_removes_source_caches_but_skips_build_and_virtualenv(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "grid" / "__pycache__").mkdir(parents=True)
            (root / "grid" / "__pycache__" / "case.pyc").write_bytes(b"cache")
            (root / "build" / "__pycache__").mkdir(parents=True)
            (root / "build" / "__pycache__" / "generated.pyc").write_bytes(b"cache")
            (root / ".venv" / "__pycache__").mkdir(parents=True)
            (root / ".venv" / "__pycache__" / "installed.pyc").write_bytes(b"cache")

            removed = clean_source_artifacts(root)
            self.assertEqual(len(removed), 1)
            self.assertFalse((root / "grid" / "__pycache__").exists())
            self.assertTrue((root / "build" / "__pycache__").exists())
            self.assertTrue((root / ".venv" / "__pycache__").exists())
            self.assertEqual(find_source_artifacts(root), [])


if __name__ == "__main__":
    unittest.main()
