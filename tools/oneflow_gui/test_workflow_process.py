"""Tests for Qt-independent external process execution."""

from __future__ import annotations

import io
import os
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

from tools.oneflow_gui.process_execution import (
    ProcessCleanupOperation,
    ProcessCleanupResult,
    ProcessExecution,
)
from tools.oneflow_gui.workflow_process import ProcessResult, run_process


class WorkflowProcessTest(unittest.TestCase):
    def setUp(self) -> None:
        self._temporary_directory = tempfile.TemporaryDirectory()
        self.addCleanup(self._temporary_directory.cleanup)
        self._cwd = Path(self._temporary_directory.name)

    def _run(self, code: str, cancelled=lambda: False, env=None):
        output: list[str] = []
        result = run_process(
            [sys.executable, "-S", "-c", code],
            cwd=self._cwd,
            on_output=output.append,
            is_cancelled=cancelled,
            env=env,
        )
        return result, output

    def test_explicit_child_environment_is_passed_to_process(self) -> None:
        environment = os.environ.copy()
        environment["ONEFLOW_PROCESS_ENV_TEST"] = "visible"
        result, output = self._run(
            "import os; print(os.environ['ONEFLOW_PROCESS_ENV_TEST'])",
            env=environment,
        )
        self.assertEqual(result.status, "succeeded")
        self.assertIn("visible", output)

    def test_success_streams_output_and_reports_success(self) -> None:
        result, output = self._run("print('mesh ready')")
        self.assertEqual(result.status, "succeeded")
        self.assertEqual(result.return_code, 0)
        self.assertIsNotNone(result.cleanup)
        self.assertIn("mesh ready", output)

    def test_result_preserves_incomplete_descendant_ownership(self) -> None:
        with (
            patch(
                "tools.oneflow_gui.process_execution.current_platform_key",
                return_value="unknown-platform",
            ),
            patch(
                "tools.oneflow_gui.process_execution.attach_process_job",
                return_value=False,
            ),
        ):
            result, _ = self._run("print('direct child only')")

        self.assertEqual(result.status, "succeeded")
        self.assertIsNotNone(result.cleanup)
        self.assertTrue(result.cleanup.success)
        self.assertFalse(result.cleanup.complete)
        self.assertEqual(result.cleanup.ownership, "direct_child_only")
        self.assertIn("only the direct child", result.message)

    def test_output_stream_failure_is_a_failed_process_result(self) -> None:
        class BrokenStream:
            def __iter__(self):
                raise OSError("pipe read failed")

            def close(self):
                pass

        process = MagicMock()
        process.stdout = BrokenStream()
        process.pid = 12345
        process.returncode = 0
        process.poll.return_value = 0
        with (
            patch("tools.oneflow_gui.workflow_process.subprocess.Popen", return_value=process),
            patch("tools.oneflow_gui.process_execution.current_platform_key", return_value="freebsd"),
            patch("tools.oneflow_gui.process_execution.attach_process_job", return_value=False),
        ):
            result = run_process(
                ["fake-process"], cwd=self._cwd,
                on_output=lambda _line: None, is_cancelled=lambda: False,
            )

        self.assertEqual(result.status, "failed")
        self.assertIn("stdout read failed", result.message)

    def test_output_stream_errors_are_preserved_in_process_result(self) -> None:
        class BrokenStream:
            def __iter__(self):
                raise OSError("pipe read failed")

            def close(self):
                pass

        process = MagicMock()
        process.stdout = BrokenStream()
        process.pid = 12345
        process.returncode = 0
        process.poll.return_value = 0
        with (
            patch("tools.oneflow_gui.workflow_process.subprocess.Popen", return_value=process),
            patch("tools.oneflow_gui.process_execution.current_platform_key", return_value="freebsd"),
            patch("tools.oneflow_gui.process_execution.attach_process_job", return_value=False),
        ):
            result = run_process(
                ["fake-process"], cwd=self._cwd,
                on_output=lambda _line: None, is_cancelled=lambda: False,
            )

        self.assertEqual(result.status, "failed")
        self.assertEqual(len(result.output_errors), 1)
        self.assertIn("stdout read failed", result.output_errors[0])


    def test_cleanup_failure_is_reported_without_rewriting_execution_status(self) -> None:
        cleanup = ProcessCleanupResult(
            "posix_process_group",
            (ProcessCleanupOperation("posix_process_group", True, False, "permission denied"),),
        )
        process = MagicMock()
        process.pid = 12345
        with (
            patch("tools.oneflow_gui.workflow_process.subprocess.Popen", return_value=process),
            patch(
                "tools.oneflow_gui.workflow_process.execute_process",
                return_value=ProcessExecution(0, False, cleanup),
            ),
        ):
            result = run_process(
                ["fake-process"], cwd=self._cwd,
                on_output=lambda _line: None, is_cancelled=lambda: False,
            )

        self.assertEqual(result.status, "succeeded")
        self.assertEqual(result.return_code, 0)
        self.assertIs(result.cleanup, cleanup)
        self.assertIn("Process cleanup failed", result.message)
        self.assertIn("permission denied", result.message)

    def test_incomplete_cleanup_fails_lifecycle_without_rewriting_process_status(self) -> None:
        cleanup = ProcessCleanupResult("direct_child_only", ())
        result = ProcessResult(
            "succeeded", 0, "process exited; descendant ownership unavailable", cleanup
        )

        self.assertEqual(result.status, "succeeded")
        self.assertEqual(result.return_code, 0)
        self.assertEqual(result.lifecycle_status, "failed")
        self.assertEqual(result.lifecycle_return_code, 1)

        failed_process = ProcessResult("failed", 7, "solver exited with code 7")
        self.assertEqual(failed_process.lifecycle_status, "failed")
        self.assertEqual(failed_process.lifecycle_return_code, 7)

    def test_cleanup_failure_fails_lifecycle_outcome(self) -> None:
        cleanup = ProcessCleanupResult(
            "posix_process_group",
            (ProcessCleanupOperation("terminate_group", True, False, "permission denied"),),
        )
        result = ProcessResult("succeeded", 0, "process exited", cleanup)

        self.assertEqual(result.status, "succeeded")
        self.assertEqual(result.lifecycle_status, "failed")
        self.assertEqual(result.lifecycle_return_code, 1)

    def test_nonzero_exit_is_a_failed_result(self) -> None:
        result, output = self._run("print('solver failed'); raise SystemExit(7)")
        self.assertEqual(result.status, "failed")
        self.assertEqual(result.return_code, 7)
        self.assertIn("solver failed", output)

    def test_cancellation_terminates_process(self) -> None:
        start = time.monotonic()
        result, _ = self._run(
            "import time; print('started', flush=True); time.sleep(10)",
            cancelled=lambda: time.monotonic() - start > 0.2,
        )
        self.assertEqual(result.status, "cancelled")
        self.assertNotEqual(result.return_code, 0)

    def test_cancellation_terminates_descendant_processes(self) -> None:
        """oneflow-contract-evidence: runtime/gui-process-execution/workflow-cancellation"""
        started_marker = self._cwd / "child-started.txt"
        survived_marker = self._cwd / "child-survived.txt"
        child_code = (
            "import pathlib, time; "
            f"pathlib.Path({str(started_marker)!r}).write_text('ready'); "
            "time.sleep(1); "
            f"pathlib.Path({str(survived_marker)!r}).write_text('alive')"
        )
        parent_code = (
            "import pathlib, subprocess, sys, time\n"
            f"subprocess.Popen([sys.executable, '-S', '-c', {child_code!r}])\n"
            f"started = pathlib.Path({str(started_marker)!r})\n"
            "deadline = time.monotonic() + 5\n"
            "while not started.exists() and time.monotonic() < deadline:\n"
            "    time.sleep(0.01)\n"
            "print('child-started', flush=True)\n"
            "time.sleep(30)\n"
        )
        start = time.monotonic()
        result = run_process(
            [sys.executable, "-S", "-c", parent_code],
            cwd=self._cwd,
            on_output=lambda line: None,
            is_cancelled=lambda: (
                (started_marker.is_file() and time.monotonic() - start > 0.2)
                or time.monotonic() - start > 5
            ),
        )

        self.assertEqual(result.status, "cancelled")
        self.assertTrue(started_marker.is_file())
        time.sleep(1.2)
        self.assertFalse(survived_marker.exists())

    @unittest.skipUnless(os.name == "posix", "Requires POSIX process groups")
    def test_successful_parent_exit_cleans_up_remaining_descendants(self) -> None:
        started_marker = self._cwd / "child-started.txt"
        survived_marker = self._cwd / "child-survived.txt"
        child_code = (
            "import pathlib, time; "
            f"pathlib.Path({str(started_marker)!r}).write_text('ready'); "
            "time.sleep(1); "
            f"pathlib.Path({str(survived_marker)!r}).write_text('alive')"
        )
        parent_code = (
            "import pathlib, subprocess, sys, time\n"
            f"subprocess.Popen([sys.executable, '-S', '-c', {child_code!r}])\n"
            f"started = pathlib.Path({str(started_marker)!r})\n"
            "deadline = time.monotonic() + 5\n"
            "while not started.exists() and time.monotonic() < deadline:\n"
            "    time.sleep(0.01)\n"
            "print('parent-exiting', flush=True)\n"
        )
        result, output = self._run(parent_code)
        self.assertEqual(result.status, "succeeded")
        self.assertIn("parent-exiting", output)
        self.assertTrue(started_marker.is_file())
        time.sleep(1.2)
        self.assertFalse(survived_marker.exists())

    def test_output_callback_failure_terminates_process_tree(self) -> None:
        started_marker = self._cwd / "child-started.txt"
        survived_marker = self._cwd / "child-survived.txt"
        child_code = (
            "import pathlib, time; "
            f"pathlib.Path({str(started_marker)!r}).write_text('ready'); "
            "time.sleep(1); "
            f"pathlib.Path({str(survived_marker)!r}).write_text('alive')"
        )
        parent_code = (
            "import pathlib, subprocess, sys, time\n"
            f"subprocess.Popen([sys.executable, '-S', '-c', {child_code!r}])\n"
            f"started = pathlib.Path({str(started_marker)!r})\n"
            "deadline = time.monotonic() + 5\n"
            "while not started.exists() and time.monotonic() < deadline:\n"
            "    time.sleep(0.01)\n"
            "print('callback-failure-trigger', flush=True)\n"
            "time.sleep(30)\n"
        )

        def fail_output(_line: str) -> None:
            raise RuntimeError("output consumer failed")

        with self.assertRaisesRegex(RuntimeError, "output consumer failed"):
            run_process(
                [sys.executable, "-S", "-c", parent_code],
                cwd=self._cwd,
                on_output=fail_output,
                is_cancelled=lambda: False,
            )

        self.assertTrue(started_marker.is_file())
        time.sleep(1.2)
        self.assertFalse(survived_marker.exists())

    def test_windows_process_suppresses_console_window(self) -> None:
        process = MagicMock()
        process.stdout = io.StringIO("")
        process.poll.return_value = 0
        process.returncode = 0
        with (
            patch("tools.oneflow_gui.process_control.os.name", "nt"),
            patch(
                "tools.oneflow_gui.process_control.subprocess.CREATE_NO_WINDOW",
                0x08000000,
                create=True,
            ),
            patch(
                "tools.oneflow_gui.workflow_process.subprocess.Popen",
                return_value=process,
            ) as popen,
        ):
            result = run_process(
                ["OneFLOW.exe", "r", "case"],
                cwd=self._cwd,
                on_output=lambda line: None,
                is_cancelled=lambda: False,
            )

        self.assertEqual(result.status, "succeeded")
        self.assertEqual(popen.call_args.kwargs["creationflags"], 0x08000200)

    def test_empty_command_is_rejected(self) -> None:
        with self.assertRaisesRegex(ValueError, "non-empty sequence of non-empty strings"):
            run_process(
                [sys.executable, ""],
                cwd=self._cwd,
                on_output=lambda line: None,
                is_cancelled=lambda: False,
            )


if __name__ == "__main__":
    unittest.main()
