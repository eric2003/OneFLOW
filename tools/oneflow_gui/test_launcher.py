"""Tests for the shared cross-platform Python cache location."""

from __future__ import annotations

import unittest
from pathlib import Path

from tools.oneflow_gui.__main__ import _bytecode_cache_root


class BytecodeCacheRootTest(unittest.TestCase):
    def test_default_uses_oneflow_home_directory_on_linux(self):
        root = _bytecode_cache_root(
            platform="linux", environ={}, home=Path("/home/test-user")
        )
        self.assertEqual(root, Path("/home/test-user/.oneflow/python/pycache"))

    def test_oneflow_home_overrides_default(self):
        root = _bytecode_cache_root(
            platform="win32",
            environ={"ONEFLOW_HOME": "C:/Users/test/.oneflow"},
            home=Path("C:/Users/test"),
        )
        self.assertEqual(
            root.as_posix(), "C:/Users/test/.oneflow/python/pycache"
        )

    def test_relative_oneflow_home_falls_back_outside_working_directory(self):
        root = _bytecode_cache_root(
            platform="linux",
            environ={"ONEFLOW_HOME": "relative-data"},
            home=Path("/home/test-user"),
        )
        self.assertEqual(root, Path("/home/test-user/.oneflow/python/pycache"))

    def test_unknown_platform_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "Unsupported host platform"):
            _bytecode_cache_root(
                platform="freebsd", environ={}, home=Path("/home/test")
            )

    def test_macos_uses_the_same_oneflow_data_root(self):
        root = _bytecode_cache_root(
            platform="darwin", environ={}, home=Path("/Users/test-user")
        )
        self.assertEqual(
            root, Path("/Users/test-user/.oneflow/python/pycache")
        )


if __name__ == "__main__":
    unittest.main()
