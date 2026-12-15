"""Focused integration tests for the shared subprocess execution service."""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

from tools.oneflow_gui.process_control import process_group_options
from tools.oneflow_gui.process_execution import (
    ProcessCleanupOperation,
    ProcessCleanupResult,
    ProcessExecution,
    execute_process,
)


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

    def test_shared_terminal_status_precedence(self) -> None:
        successful_cleanup = ProcessCleanupResult("posix_process_group", ())
        failed_cleanup = ProcessCleanupResult(
            "posix_process_group",
            (ProcessCleanupOperation("terminate_group", True, False, "permission denied"),),
        )
        cases = (
            (ProcessExecution(0, False, successful_cleanup), "succeeded"),
            (ProcessExecution(7, False, successful_cleanup), "failed"),
            (ProcessExecution(-15, True, successful_cleanup), "cancelled"),
            (ProcessExecution(-15, True, failed_cleanup), "cancelled"),
        )
        for execution, expected in cases:
            with self.subTest(return_code=execution.return_code, cancelled=execution.cancelled):
                self.assertEqual(execution.status, expected)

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

    def test_job_attachment_exception_still_reaps_started_child(self) -> None:
        process = self._start("import time; time.sleep(30)")
        with patch(
            "tools.oneflow_gui.process_execution.attach_process_job",
            side_effect=RuntimeError("job attachment failed"),
        ):
            with self.assertRaisesRegex(RuntimeError, "job attachment failed"):
                execute_process(
                    process,
                    on_output=lambda _line: None,
                    is_cancelled=lambda: False,
                )
        self.assertIsNotNone(process.poll())
        self.assertTrue(process.stdout.closed)

    def test_output_read_and_close_failures_are_terminal_failures(self) -> None:
        process = subprocess.Popen(
            [sys.executable, "-S", "-c", "pass"],
            cwd=self._cwd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            **process_group_options(),
        )
        self.assertIsNotNone(process.stdout)
        # This test isolates stream read/close diagnostics for an already
        # successful process. Without waiting, the reader failure can race
        # process exit and correctly trigger termination of the still-running
        # child, making the expected return code nondeterministic.
        self.assertEqual(process.wait(timeout=3.0), 0)

        class BrokenStream:
            def __iter__(self):
                raise OSError("simulated pipe read failure")

            def close(self):
                raise OSError("simulated pipe close failure")

        process.stdout.close()
        process.stdout = BrokenStream()
        with (
            patch("tools.oneflow_gui.process_execution.current_platform_key", return_value="freebsd"),
            patch("tools.oneflow_gui.process_execution.attach_process_job", return_value=False),
        ):
            result = execute_process(
                process,
                on_output=lambda _line: None,
                is_cancelled=lambda: False,
            )

        self.assertEqual(result.return_code, 0)
        self.assertEqual(result.status, "failed")
        self.assertEqual(len(result.output_errors), 2)
        self.assertIn("stdout read failed", result.output_errors[0])
        self.assertIn("stdout close failed", result.output_errors[1])

    def test_stream_read_failure_terminates_running_process(self) -> None:
        process = self._start("import time; time.sleep(30)")
        original_stream = process.stdout
        self.assertIsNotNone(original_stream)

        class BrokenStream:
            def __iter__(self):
                raise OSError("pipe read failed")

            def close(self):
                original_stream.close()

        process.stdout = BrokenStream()
        with (
            patch("tools.oneflow_gui.process_execution.current_platform_key", return_value="freebsd"),
            patch("tools.oneflow_gui.process_execution.attach_process_job", return_value=False),
        ):
            result = execute_process(
                process, on_output=lambda _line: None, is_cancelled=lambda: False
            )

        self.assertEqual(result.status, "failed")
        self.assertIn("stdout read failed", result.output_errors[0])
        self.assertIsNotNone(process.poll())

    def test_cleanup_failure_is_returned_in_execution_contract(self) -> None:
        """oneflow-contract-evidence: runtime/gui-process-execution/shared-executor-cleanup"""
        process = self._start("print(\"cleanup failure test\")")
        with (
            patch("tools.oneflow_gui.process_execution.current_platform_key", return_value="linux"),
            patch("tools.oneflow_gui.process_execution.attach_process_job", return_value=False),
            patch(
                "tools.oneflow_gui.process_execution.terminate_process_group",
            side_effect=[
                PermissionError("permission denied"),
                PermissionError("permission denied on retry"),
            ],
            ),
        ):
            result = execute_process(
                process, on_output=lambda _line: None, is_cancelled=lambda: False
            )
        self.assertEqual(result.return_code, 0)
        self.assertFalse(result.cleanup.success)
        self.assertEqual(len(result.cleanup.failures), 1)
        self.assertIn("permission denied", result.cleanup.message)


    def test_posix_cleanup_retry_retains_prior_termination_failure(self) -> None:
        from tools.oneflow_gui.process_control import ProcessTerminationResult
        from tools.oneflow_gui.process_execution import _cleanup_process_resources

        process = Mock()
        process.pid = 12345
        termination = ProcessTerminationResult(
            True, None, ("Process-tree termination failed: first attempt denied",)
        )
        with (
            patch("tools.oneflow_gui.process_execution.current_platform_key", return_value="linux"),
            patch(
                "tools.oneflow_gui.process_execution.terminate_process_group",
                return_value=True,
            ) as terminate_group,
        ):
            result = _cleanup_process_resources(
                process, job_attached=False, termination_result=termination
            )
        self.assertTrue(result.success)
        self.assertIn("first attempt denied", result.message)
        self.assertIn("retry succeeded", result.message)
        terminate_group.assert_called_once_with(process.pid)

    def test_posix_cleanup_retry_recovers_transient_failure(self) -> None:
        process = self._start("print('cleanup retry test')")
        with (
            patch("tools.oneflow_gui.process_execution.current_platform_key", return_value="linux"),
            patch("tools.oneflow_gui.process_execution.attach_process_job", return_value=False),
            patch(
                "tools.oneflow_gui.process_execution.terminate_process_group",
                side_effect=[PermissionError("transient permission error"), True],
            ) as terminate_group,
        ):
            result = execute_process(
                process, on_output=lambda _line: None, is_cancelled=lambda: False
            )

        self.assertEqual(result.return_code, 0)
        self.assertTrue(result.cleanup.success)
        self.assertEqual(len(result.cleanup.operations), 1)
        self.assertIn("First attempt failed", result.cleanup.message)
        self.assertIn("retry succeeded", result.cleanup.message)
        self.assertEqual(terminate_group.call_count, 2)

    def test_platform_key_controls_process_group_cleanup(self) -> None:
        for platform_key in ("linux", "darwin"):
            with self.subTest(platform=platform_key):
                process = self._start("print('posix cleanup')") 
                with (
                    patch(
                        "tools.oneflow_gui.process_execution.current_platform_key",
                        return_value=platform_key,
                    ),
                    patch(
                        "tools.oneflow_gui.process_execution.attach_process_job",
                        return_value=False,
                    ),
                    patch(
                        "tools.oneflow_gui.process_execution.terminate_process_group",
                        return_value=True,
                    ) as terminate_group,
                ):
                    result = execute_process(
                        process,
                        on_output=lambda _line: None,
                        is_cancelled=lambda: False,
                    )
                self.assertEqual(result.cleanup.ownership, "posix_process_group")
                self.assertTrue(result.cleanup.success)
                terminate_group.assert_called_once_with(process.pid)

    def test_unknown_platform_fails_closed_to_direct_child_only(self) -> None:
        process = self._start("print('unknown platform')") 
        with (
            patch(
                "tools.oneflow_gui.process_execution.current_platform_key",
                return_value="freebsd",
            ),
            patch("tools.oneflow_gui.process_execution.attach_process_job", return_value=False),
            patch(
                "tools.oneflow_gui.process_execution.terminate_process_group"
            ) as terminate_group,
        ):
            result = execute_process(
                process,
                on_output=lambda _line: None,
                is_cancelled=lambda: False,
            )
        self.assertEqual(result.cleanup.ownership, "direct_child_only")
        self.assertTrue(result.cleanup.success)
        self.assertFalse(result.cleanup.complete)
        terminate_group.assert_not_called()

    def test_windows_job_close_failure_is_reported(self) -> None:
        process = self._start("print(\"job cleanup failure test\")")
        with (
            patch("tools.oneflow_gui.process_execution.current_platform_key", return_value="windows"),
            patch("tools.oneflow_gui.process_execution.attach_process_job", return_value=True),
            patch("tools.oneflow_gui.process_execution.close_process_job", return_value=False),
        ):
            result = execute_process(
                process, on_output=lambda _line: None, is_cancelled=lambda: False
            )
        self.assertEqual(result.return_code, 0)
        self.assertFalse(result.cleanup.success)
        self.assertEqual(result.cleanup.ownership, "windows_job_object")
        self.assertIn("CloseHandle failed", result.cleanup.message)

    def test_unavailable_windows_job_reports_direct_child_only(self) -> None:
        process = self._start("print(\"direct child only\")")
        with (
            patch("tools.oneflow_gui.process_execution.current_platform_key", return_value="windows"),
            patch("tools.oneflow_gui.process_execution.attach_process_job", return_value=False),
        ):
            result = execute_process(
                process, on_output=lambda _line: None, is_cancelled=lambda: False
            )
        self.assertEqual(result.cleanup.ownership, "direct_child_only")
        self.assertTrue(result.cleanup.success)
        self.assertFalse(result.cleanup.complete)
        self.assertIn("only the direct child", result.cleanup.message)
    @unittest.skipUnless(os.name == "posix", "Requires POSIX process groups")
    def test_successful_parent_exit_cleans_up_remaining_descendants(self) -> None:
        started = self._cwd / "child-started.txt"
        survived = self._cwd / "child-survived.txt"
        child_code = (
            "import pathlib, time; "
            f"pathlib.Path({str(started)!r}).write_text('ready'); "
            "time.sleep(1); "
            f"pathlib.Path({str(survived)!r}).write_text('alive')"
        )
        parent_code = (
            "import pathlib, subprocess, sys, time\n"
            f"subprocess.Popen([sys.executable, '-S', '-c', {child_code!r}])\n"
            f"started = pathlib.Path({str(started)!r})\n"
            "deadline = time.monotonic() + 5\n"
            "while not started.exists() and time.monotonic() < deadline:\n"
            "    time.sleep(0.01)\n"
            "print('parent-exiting', flush=True)\n"
        )
        result = execute_process(
            self._start(parent_code),
            on_output=lambda _line: None,
            is_cancelled=lambda: False,
        )
        self.assertEqual(result.return_code, 0)
        self.assertTrue(started.is_file())
        time.sleep(1.2)
        self.assertFalse(survived.exists())


if __name__ == "__main__":
    unittest.main()
