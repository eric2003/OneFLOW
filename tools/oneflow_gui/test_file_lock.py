"""Tests for the shared cross-platform file-lock contract."""

from __future__ import annotations

import tempfile
import types
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

from tools.oneflow_gui.file_lock import exclusive_file_lock


class FileLockTest(unittest.TestCase):
    def test_posix_backend_locks_and_unlocks_the_same_descriptor(self) -> None:
        backend = types.SimpleNamespace(LOCK_EX=1, LOCK_UN=2, flock=Mock())
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "nested" / "registry.lock"
            with patch.dict("sys.modules", {"fcntl": backend}):
                with exclusive_file_lock(path, platform_name="posix"):
                    self.assertTrue(path.is_file())
                    self.assertEqual(path.read_bytes(), b"\0")

        self.assertEqual(backend.flock.call_count, 2)
        descriptor = backend.flock.call_args_list[0].args[0]
        self.assertEqual(backend.flock.call_args_list[0].args, (descriptor, 1))
        self.assertEqual(backend.flock.call_args_list[1].args, (descriptor, 2))

    def test_windows_backend_locks_and_unlocks_the_same_byte(self) -> None:
        backend = types.SimpleNamespace(LK_LOCK=1, LK_UNLCK=2, locking=Mock())
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "registry.lock"
            with patch.dict("sys.modules", {"msvcrt": backend}):
                with exclusive_file_lock(path, platform_name="nt"):
                    self.assertTrue(path.is_file())

        self.assertEqual(backend.locking.call_count, 2)
        descriptor = backend.locking.call_args_list[0].args[0]
        self.assertEqual(backend.locking.call_args_list[0].args, (descriptor, 1, 1))
        self.assertEqual(backend.locking.call_args_list[1].args, (descriptor, 2, 1))

    def test_unlock_runs_when_critical_section_raises(self) -> None:
        backend = types.SimpleNamespace(LOCK_EX=1, LOCK_UN=2, flock=Mock())
        with tempfile.TemporaryDirectory() as directory:
            with patch.dict("sys.modules", {"fcntl": backend}):
                with self.assertRaisesRegex(RuntimeError, "operation failed"):
                    with exclusive_file_lock(Path(directory) / "registry.lock", platform_name="posix"):
                        raise RuntimeError("operation failed")

        self.assertEqual(backend.flock.call_count, 2)
        self.assertEqual(backend.flock.call_args_list[-1].args[1], 2)


if __name__ == "__main__":
    unittest.main()
