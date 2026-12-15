"""Focused integration tests for the shared subprocess execution service."""

from __future__ import annotations

import subprocess
import sys
import tempfile
import threading
import unittest
from pathlib import Path

from tools.oneflow_gui.process_control import process_group_options
from tools.oneflow_gui.process_execution import execute_process


class ProcessExecutionTest(unittest.TestCase):
    def setUp(self) -> None:
        self._temporary_directory = tempfile.TemporaryDirectory()
        self.addCleanup(self._temporary_directory.cleanup)
        self._cwd = Path(self._temporary_directory.name)

    def _start(self, code: str) -> subprocess.Popen[str]:
        return subprocess.Popen(
            [sys.executable, "-S", "-c", code],
            cwd=self._cwd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            errors="replace",
            bufsize=1,
            **process_group_options(),
        )

    def test_streams_output_and_returns_exit_code(self) -> None:
        output: list[str] = []
        result = execute_process(
            self._start("print('shared executor')"),
            on_output=output.append,
            is_cancelled=lambda: False,
        )
        self.assertEqual(result.return_code, 0)
        self.assertFalse(result.cancelled)
        self.assertEqual(output, ["shared executor"])

    def test_cancel_callback_runs_once_and_reaps_child(self) -> None:
        output_seen = threading.Event()
        cancel_notifications: list[bool] = []
        process = self._start("import time; print('ready', flush=True); time.sleep(30)")
        result = execute_process(
            process,
            on_output=lambda _line: output_seen.set(),
            is_cancelled=output_seen.is_set,
            on_cancel=lambda: cancel_notifications.append(True),
        )
        self.assertTrue(result.cancelled)
        self.assertEqual(cancel_notifications, [True])
        self.assertIsNotNone(process.poll())

    def test_output_failure_is_propagated_after_process_cleanup(self) -> None:
        process = self._start("print('trigger', flush=True); import time; time.sleep(30)")

        def fail(_line: str) -> None:
            raise RuntimeError("consumer failed")

        with self.assertRaisesRegex(RuntimeError, "consumer failed"):
            execute_process(
                process,
                on_output=fail,
                is_cancelled=lambda: False,
            )
        self.assertIsNotNone(process.poll())


if __name__ == "__main__":
    unittest.main()
