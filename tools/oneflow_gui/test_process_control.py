"""Tests for cross-platform process-group lifecycle helpers."""

from __future__ import annotations

import ctypes
import os
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

from tools.oneflow_gui.process_control import (
    attach_process_job,
    attach_process_job_detailed,
    close_process_job,
    process_group_options,
    terminate_and_reap,
    terminate_process_group,
    terminate_process_tree,
    validate_process_command,
)


class ProcessControlTest(unittest.TestCase):
    def test_process_command_validation_returns_argument_vector(self) -> None:
        self.assertEqual(validate_process_command(("solver", "case 1")), ["solver", "case 1"])

    def test_process_command_validation_rejects_invalid_arguments(self) -> None:
        for command in ([], "solver", b"solver", [""], ["solver", ""], ["solver", 1]):
            with self.subTest(command=command), self.assertRaisesRegex(
                ValueError, "non-empty sequence of non-empty strings"
            ):
                validate_process_command(command)

    def test_posix_process_group_options_start_a_new_session(self) -> None:
        self.assertEqual(
            process_group_options(platform_name="posix"),
            {"start_new_session": True},
        )

    def test_windows_process_group_options_create_a_new_process_group(self) -> None:
        self.assertEqual(
            process_group_options(platform_name="nt"),
            {"creationflags": 0x00000200},
        )

    def test_windows_detached_host_options_include_process_group(self) -> None:
        self.assertEqual(
            process_group_options(platform_name="nt", detached=True),
            {"creationflags": 0x00000208},
        )

    def test_windows_hidden_command_options_include_no_console(self) -> None:
        self.assertEqual(
            process_group_options(platform_name="nt", no_console=True),
            {"creationflags": 0x08000200},
        )

    def test_posix_detached_and_hidden_options_use_new_session(self) -> None:
        self.assertEqual(
            process_group_options(
                platform_name="posix", detached=True, no_console=True
            ),
            {"start_new_session": True},
        )

    def test_job_object_attach_diagnostic_records_configuration_failure(self) -> None:
        process = Mock()
        process._handle = 123
        kernel32 = Mock()
        kernel32.CreateJobObjectW.return_value = 456
        kernel32.SetInformationJobObject.return_value = 0
        with (
            patch.object(ctypes, "WinDLL", return_value=kernel32, create=True),
            patch.object(ctypes, "get_last_error", return_value=5, create=True),
        ):
            result = attach_process_job_detailed(process, platform_name="nt")
        self.assertFalse(result.succeeded)
        self.assertEqual(result.stage, "configure_job_object")
        self.assertEqual(result.error_code, 5)
        self.assertTrue(result.handle_close_succeeded)
        self.assertEqual(result.ownership, "direct_child_only")
        kernel32.CloseHandle.assert_called_once_with(456)

    def test_job_object_create_failure_preserves_win32_diagnostic(self) -> None:
        process = Mock()
        kernel32 = Mock()
        kernel32.CreateJobObjectW.return_value = None
        with (
            patch.object(ctypes, "WinDLL", return_value=kernel32, create=True),
            patch.object(ctypes, "get_last_error", return_value=5, create=True),
        ):
            result = attach_process_job_detailed(process, platform_name="nt")

        self.assertEqual(result.ownership, "direct_child_only")
        self.assertTrue(result.attempted)
        self.assertFalse(result.succeeded)
        self.assertEqual(result.stage, "create_job_object")
        self.assertEqual(result.error_code, 5)
        self.assertIsNone(result.handle_close_succeeded)
        kernel32.SetInformationJobObject.assert_not_called()
        kernel32.AssignProcessToJobObject.assert_not_called()
        kernel32.CloseHandle.assert_not_called()

    def test_job_object_assign_failure_closes_temporary_handle(self) -> None:
        process = Mock()
        process._handle = 123
        kernel32 = Mock()
        kernel32.CreateJobObjectW.return_value = 456
        kernel32.SetInformationJobObject.return_value = 1
        kernel32.AssignProcessToJobObject.return_value = 0
        with (
            patch.object(ctypes, "WinDLL", return_value=kernel32, create=True),
            patch.object(ctypes, "get_last_error", return_value=5, create=True),
        ):
            result = attach_process_job_detailed(process, platform_name="nt")

        self.assertEqual(result.stage, "assign_process")
        self.assertFalse(result.succeeded)
        self.assertEqual(result.error_code, 5)
        self.assertTrue(result.handle_close_succeeded)
        self.assertIsNone(result.handle_close_error_code)
        self.assertEqual(result.ownership, "direct_child_only")
        kernel32.CloseHandle.assert_called_once_with(456)
        self.assertNotIn("_oneflow_job", vars(process))

    def test_job_object_temporary_handle_close_failure_is_preserved(self) -> None:
        process = Mock()
        process._handle = 123
        kernel32 = Mock()
        kernel32.CreateJobObjectW.return_value = 456
        kernel32.SetInformationJobObject.return_value = 1
        kernel32.AssignProcessToJobObject.return_value = 0
        kernel32.CloseHandle.return_value = 0
        with (
            patch.object(ctypes, "WinDLL", return_value=kernel32, create=True),
            patch.object(ctypes, "get_last_error", return_value=6, create=True),
        ):
            result = attach_process_job_detailed(process, platform_name="nt")

        self.assertEqual(result.stage, "assign_process")
        self.assertFalse(result.succeeded)
        self.assertEqual(result.error_code, 6)
        self.assertFalse(result.handle_close_succeeded)
        self.assertEqual(result.handle_close_error_code, 6)
        self.assertIn("Temporary Job Object handle could not be closed.", result.diagnostic)
        kernel32.CloseHandle.assert_called_once_with(456)

    def test_job_object_attach_reports_unsupported_platform_without_attempt(self) -> None:
        result = attach_process_job_detailed(Mock(), platform_name="posix")
        self.assertFalse(result.attempted)
        self.assertIsNone(result.succeeded)
        self.assertEqual(result.stage, "unsupported_platform")
    def test_job_object_attach_failure_closes_created_handle(self) -> None:
        process = Mock()
        process._handle = 123
        kernel32 = Mock()
        kernel32.CreateJobObjectW.return_value = 456
        kernel32.SetInformationJobObject.side_effect = OSError("configuration failed")

        with patch.object(ctypes, "WinDLL", return_value=kernel32, create=True):
            self.assertFalse(attach_process_job(process, platform_name="nt"))

        kernel32.CloseHandle.assert_called_once_with(456)
        self.assertNotIn("_oneflow_job", vars(process))

    def test_job_object_attach_transfers_handle_and_close_releases_it(self) -> None:
        process = Mock()
        process._handle = 123
        kernel32 = Mock()
        kernel32.CreateJobObjectW.return_value = 456
        kernel32.SetInformationJobObject.return_value = 1
        kernel32.AssignProcessToJobObject.return_value = 1

        with patch.object(ctypes, "WinDLL", return_value=kernel32, create=True):
            self.assertTrue(attach_process_job(process, platform_name="nt"))
            self.assertEqual(vars(process)["_oneflow_job"], (kernel32, 456))
            self.assertTrue(close_process_job(process))

        kernel32.CloseHandle.assert_called_once_with(456)
        self.assertNotIn("_oneflow_job", vars(process))

    def test_job_object_close_failure_is_reported_and_handle_is_detached(self) -> None:
        process = Mock()
        kernel32 = Mock()
        kernel32.CloseHandle.return_value = 0
        process._oneflow_job = (kernel32, 456)

        self.assertFalse(close_process_job(process))
        kernel32.CloseHandle.assert_called_once_with(456)
        self.assertEqual(vars(process)["_oneflow_job"], (kernel32, 456))

        kernel32.CloseHandle.return_value = 1
        self.assertTrue(close_process_job(process))
        self.assertEqual(kernel32.CloseHandle.call_count, 2)
        self.assertNotIn("_oneflow_job", vars(process))

    @unittest.skipUnless(os.name == "posix", "Requires POSIX process groups")
    def test_missing_posix_process_group_is_idempotent_success(self) -> None:
        with patch("tools.oneflow_gui.process_control.os.killpg", side_effect=ProcessLookupError):
            self.assertTrue(terminate_process_group(12345))

    @unittest.skipUnless(os.name == "posix", "Requires POSIX process groups")
    def test_posix_process_group_permission_error_is_not_hidden(self) -> None:
        process = Mock()
        process.pid = 12345
        process.poll.return_value = None
        with patch(
            "tools.oneflow_gui.process_control.os.killpg",
            side_effect=PermissionError("permission denied"),
        ):
            with self.assertRaisesRegex(PermissionError, "permission denied"):
                terminate_process_tree(process, platform_name="posix")
        process.kill.assert_not_called()

    @unittest.skipUnless(os.name == "posix", "Requires POSIX process groups")
    def test_reap_falls_back_to_direct_child_after_group_permission_error(self) -> None:
        process = Mock()
        process.poll.return_value = None
        process.wait.return_value = -9
        with patch(
            "tools.oneflow_gui.process_control.terminate_process_tree",
            side_effect=PermissionError("permission denied"),
        ):
            self.assertTrue(terminate_and_reap(process, platform_name="posix"))
        process.kill.assert_called_once_with()
        process.wait.assert_called_once_with(timeout=3.0)

    def test_windows_termination_uses_only_owned_job_object(self) -> None:
        """oneflow-contract-evidence: runtime/gui-process-execution/windows-job-ownership"""
        process = Mock()
        process.pid = 1234
        process.poll.return_value = None
        kernel32 = Mock()
        kernel32.TerminateJobObject.return_value = True
        process._oneflow_job = (kernel32, 42)

        self.assertTrue(terminate_process_tree(process, platform_name="nt"))
        kernel32.TerminateJobObject.assert_called_once_with(42, 1)
        process.terminate.assert_not_called()

    def test_windows_without_job_ownership_stops_only_direct_child(self) -> None:
        process = Mock()
        process.pid = 1234
        process.poll.return_value = None

        self.assertTrue(terminate_process_tree(process, platform_name="nt"))
        process.terminate.assert_called_once_with()
        process.kill.assert_not_called()

    def test_windows_job_termination_failure_is_reported(self) -> None:
        process = Mock()
        process.pid = 1234
        process.poll.return_value = None
        kernel32 = Mock()
        kernel32.TerminateJobObject.return_value = False
        process._oneflow_job = (kernel32, 42)

        with self.assertRaisesRegex(OSError, "TerminateJobObject failed"):
            terminate_process_tree(process, platform_name="nt")

    def test_terminate_and_reap_preserves_tree_termination_failure(self) -> None:
        process = Mock()
        process.poll.side_effect = [None, None]
        process.wait.return_value = 0
        with patch(
            "tools.oneflow_gui.process_control.terminate_process_tree",
            side_effect=PermissionError("group permission denied"),
        ):
            result = terminate_and_reap(process, platform_name="posix")
        self.assertTrue(result)
        self.assertIsNone(result.tree_termination_succeeded)
        self.assertIn("group permission denied", result.diagnostics[0])
        process.kill.assert_called_once_with()
        process.wait.assert_called_once_with(timeout=3.0)

    def test_terminate_and_reap_waits_for_direct_child(self) -> None:
        """oneflow-contract-evidence: runtime/gui-process-execution/process-control-wait"""
        process = Mock()
        process.poll.side_effect = [None, None, 0]
        process.wait.return_value = 0

        self.assertTrue(terminate_and_reap(process, platform_name='nt'))
        process.terminate.assert_called_once_with()
        process.wait.assert_called_once_with(timeout=3.0)
        process.kill.assert_not_called()

    def test_terminate_and_reap_escalates_after_timeout(self) -> None:
        """oneflow-contract-evidence: runtime/gui-process-execution/timeout-escalation"""
        process = Mock()
        process.poll.side_effect = [None, None, None, 0]
        process.wait.side_effect = [subprocess.TimeoutExpired('solver', 1.0), 0]

        self.assertTrue(terminate_and_reap(process, timeout=1.0, platform_name='nt'))
        process.terminate.assert_called_with()
        self.assertEqual(process.terminate.call_count, 2)
        process.kill.assert_not_called()
        self.assertEqual(process.wait.call_count, 2)

    def test_terminate_and_reap_kills_direct_child_after_timeout(self) -> None:
        """oneflow-contract-evidence: runtime/gui-process-execution/direct-child-fallback"""
        process = Mock()
        process.poll.side_effect = [None, None, None, None, 0]
        process.wait.side_effect = [subprocess.TimeoutExpired('solver', 1.0), 0]

        self.assertTrue(terminate_and_reap(process, timeout=1.0, platform_name='nt'))
        process.terminate.assert_called_with()
        self.assertEqual(process.terminate.call_count, 2)
        process.kill.assert_called_once_with()
        self.assertEqual(process.wait.call_count, 2)
    def test_completed_process_is_not_terminated(self) -> None:
        process = Mock()
        process.poll.return_value = 0
        runner = Mock()

        self.assertFalse(
            terminate_process_tree(
                process,
                platform_name="nt",
                command_runner=runner,
            )
        )
        runner.assert_not_called()

    @unittest.skipUnless(os.name == "posix", "Requires POSIX process groups")
    def test_posix_termination_stops_descendant_processes(self) -> None:
        """oneflow-contract-evidence: runtime/gui-process-execution/posix-descendant-cleanup"""
        with tempfile.TemporaryDirectory() as directory:
            started_marker = Path(directory) / "child-started.txt"
            marker = Path(directory) / "child-survived.txt"
            child_code = (
                "import pathlib, time; "
                f"pathlib.Path({str(started_marker)!r}).write_text('ready'); "
                "time.sleep(1); "
                f"pathlib.Path({str(marker)!r}).write_text('alive')"
            )
            parent_code = (
                "import pathlib, subprocess, sys, time\n"
                f"subprocess.Popen([sys.executable, '-c', {child_code!r}])\n"
                f"started = pathlib.Path({str(started_marker)!r})\n"
                "deadline = time.monotonic() + 5\n"
                "while not started.exists() and time.monotonic() < deadline:\n"
                "    time.sleep(0.01)\n"
                "print('child-started', flush=True)\n"
                "time.sleep(30)\n"
            )
            process = subprocess.Popen(
                [sys.executable, "-c", parent_code],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                start_new_session=True,
            )
            try:
                self.assertEqual(process.stdout.readline().strip(), "child-started")
                self.assertTrue(started_marker.is_file())
                self.assertTrue(
                    terminate_process_tree(process, platform_name="posix")
                )
                process.wait(timeout=5)
                time.sleep(1.2)
                self.assertFalse(marker.exists())
            finally:
                if process.poll() is None:
                    terminate_process_tree(process, platform_name="posix")
                    process.wait(timeout=5)
                if process.stdout is not None:
                    process.stdout.close()
                if process.stderr is not None:
                    process.stderr.close()


if __name__ == "__main__":
    unittest.main()
