"""Tests for the Python source-artifact audit and cleanup."""

from __future__ import annotations

import ctypes
import os
import tempfile
import unittest
from pathlib import Path

from tools.verification.python_source_artifact_audit import (
    clean_source_artifacts,
    find_source_artifacts,
    relative_source_artifact_path,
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
                {relative_source_artifact_path(path, root).as_posix() for path in found},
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

    @unittest.skipUnless(os.name == "nt", "Windows 8.3 aliases only")
    def test_artifact_paths_are_relative_to_long_or_short_checkout_alias(self):
        with tempfile.TemporaryDirectory(prefix="oneflow-long-checkout-", dir=str(Path.home())) as temporary:
            long_root = Path(temporary)
            cache = long_root / ".ruff_cache"
            cache.mkdir()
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
            found = find_source_artifacts(short_root)
            self.assertEqual(len(found), 1)
            self.assertEqual(relative_source_artifact_path(found[0], short_root), Path(".ruff_cache"))
            self.assertEqual(relative_source_artifact_path(cache, short_root), Path(".ruff_cache"))


if __name__ == "__main__":
    unittest.main()
