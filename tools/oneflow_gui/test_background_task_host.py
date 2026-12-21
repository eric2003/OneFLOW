"""Tests for detached command supervision."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import time
import unittest
from dataclasses import replace
from unittest.mock import Mock, patch
from pathlib import Path

from tools.oneflow_gui.background_task_host import run_host
from tools.oneflow_gui.background_task_manager import request_background_stop
from tools.oneflow_gui.background_task_registry import BackgroundTask, BackgroundTaskRegistry


class BackgroundTaskHostTest(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.registry = BackgroundTaskRegistry(self.root)
        self.log_file = self.root / "logs" / "task.log"
        self.registry.save(
            BackgroundTask.create(
                task_id="task-001",
                project_directory=self.root,
                executable=Path(sys.executable),
                execution_mode="source",
                log_file=self.log_file,
            )
        )

    def test_invalid_command_is_rejected_before_registry_transition(self) -> None:
        with self.assertRaisesRegex(ValueError, "non-empty sequence"):
            run_host(
                root=self.root,
                task_id="task-001",
                command=[sys.executable, ""],
                cwd=self.root,
            )
        task = self.registry.load("task-001")
        self.assertEqual(task.status, "starting")
        self.assertIsNone(task.host_pid)

    def test_host_claim_is_atomic_and_rejects_duplicate_host(self) -> None:
        self.registry.update(
            "task-001",
            lambda current: replace(current, status="running", host_pid=12345),
        )
        popen = Mock()
        with self.assertRaisesRegex(RuntimeError, "already claimed by host PID 12345"):
            run_host(
                root=self.root,
                task_id="task-001",
                command=[sys.executable, "-c", "print('should not run')"],
                cwd=self.root,
                popen=popen,
            )
        popen.assert_not_called()
        task = self.registry.load("task-001")
        self.assertEqual(task.status, "running")
        self.assertEqual(task.host_pid, 12345)

    def test_host_persists_success_and_captures_output(self) -> None:
        result = run_host(
            root=self.root,
            task_id="task-001",
            command=[sys.executable, "-c", "print('host-output')"],
            cwd=self.root,
            poll_interval=0.01,
        )

        task = self.registry.load("task-001")
        self.assertEqual(result, 0)
        self.assertEqual(task.status, "succeeded")
        self.assertIsNotNone(task.host_pid)
        self.assertIsNotNone(task.process_pid)
        log_output = self.log_file.read_text(encoding="utf-8")
        self.assertIn("host-output", log_output)
        self.assertIn("Process cleanup result:", log_output)
        self.assertIn('"ownership"', log_output)

    def test_host_stops_active_process_when_stop_file_appears(self) -> None:
        def popen_and_request_stop(*args, **kwargs):
            process = subprocess.Popen(*args, **kwargs)
            # Popen is invoked only after the host has claimed the task. Write
            # the stop request immediately so the test does not depend on a
            # background thread winning a timing race against the host poll.
            request_background_stop(self.root, "task-001")
            return process

        result = run_host(
            root=self.root,
            task_id="task-001",
            command=[sys.executable, "-c", "import time; time.sleep(30)"],
            cwd=self.root,
            poll_interval=0.01,
            stop_grace_period=0.05,
            popen=popen_and_request_stop,
        )

        task = self.registry.load("task-001")
        self.assertNotEqual(result, 0)
        self.assertEqual(task.status, "stopped")
        self.assertIn("stopped by request", task.message.lower())

    def test_host_allows_cooperative_child_to_exit_before_fallback(self) -> None:
        stop_file = self.registry.stop_file_path("task-001")
        observed_file = self.root / "cooperative-stop-observed.txt"
        attached_file = self.root / "cooperative-stop-host-attached.txt"
        code = (
            "import pathlib, time; "
            f"stop = pathlib.Path({str(stop_file)!r}); "
            f"observed = pathlib.Path({str(observed_file)!r}); "
            f"attached = pathlib.Path({str(attached_file)!r}); "
            "deadline = time.monotonic() + 5\n"
            "while not stop.exists() and time.monotonic() < deadline:\n"
            "    time.sleep(0.01)\n"
            "observed.write_text('cooperative stop observed')\n"
            "deadline = time.monotonic() + 5\n"
            "while not attached.exists() and time.monotonic() < deadline:\n"
            "    time.sleep(0.01)\n"
            "raise SystemExit(17)\n"
        )

        def popen_and_request_stop(*args, **kwargs):
            process = subprocess.Popen(*args, **kwargs)
            request_background_stop(self.root, "task-001")
            return process

        from tools.oneflow_gui.process_control import attach_process_job as attach_job

        def attach_job_then_release(process):
            attached = attach_job(process)
            attached_file.write_text("host process-tree ownership initialized")
            return attached

        with patch(
            "tools.oneflow_gui.background_task_host.attach_process_job",
            new=attach_job_then_release,
        ):
            result = run_host(
                root=self.root,
                task_id="task-001",
                command=[sys.executable, "-c", code],
                cwd=self.root,
                poll_interval=0.01,
                stop_grace_period=1.0,
                popen=popen_and_request_stop,
            )

        task = self.registry.load("task-001")
        self.assertEqual(result, 17, self.log_file.read_text(encoding="utf-8"))
        self.assertEqual(task.status, "stopped")
        self.assertTrue(observed_file.is_file())
        self.assertTrue(attached_file.is_file())
        self.assertNotIn("grace period expired", self.log_file.read_text(encoding="utf-8"))

    def test_stop_request_and_terminal_commit_are_serialized(self) -> None:
        original_update = BackgroundTaskRegistry.update
        update_count = 0
        request_injected = False

        def update_with_stop_before_final_commit(registry, task_id, transform):
            nonlocal update_count, request_injected
            update_count += 1
            # run_host performs its claim, child identity update, then final
            # state commit. Inject the competing request immediately before
            # that final commit to exercise the shared registry lock.
            if registry.root == self.root and update_count == 3 and not request_injected:
                request_injected = True
                request_background_stop(self.root, task_id)
            return original_update(registry, task_id, transform)

        with patch(
            "tools.oneflow_gui.background_task_registry.BackgroundTaskRegistry.update",
            new=update_with_stop_before_final_commit,
        ):
            result = run_host(
                root=self.root,
                task_id="task-001",
                command=[sys.executable, "-c", "print('completed before final commit')"],
                cwd=self.root,
                poll_interval=0.01,
            )

        task = self.registry.load("task-001")
        self.assertTrue(request_injected)
        self.assertEqual(result, 0)
        self.assertEqual(task.status, "stopped")
        self.assertIn("stopped by request", task.message.lower())
        self.assertFalse(
            self.registry.stop_file_path("task-001").exists()
        )

    def test_stop_request_does_not_reopen_a_terminal_task(self) -> None:
        from dataclasses import replace

        self.registry.update(
            "task-001",
            lambda current: replace(current, status="running"),
        )
        task = self.registry.update(
            "task-001",
            lambda current: replace(
                current,
                status="succeeded",
                message="Already complete.",
            ),
        )

        request_background_stop(self.root, task.task_id)

        self.assertEqual(self.registry.load(task.task_id).status, "succeeded")
        self.assertFalse(
            (self.registry.records_directory / f"{task.task_id}.stop").exists()
        )

    @unittest.skipUnless(os.name == "posix", "Requires POSIX process groups")
    def test_host_cleans_up_descendants_after_successful_parent_exit(self) -> None:
        started = self.root / "descendant-started.txt"
        survived = self.root / "descendant-survived.txt"
        child_code = (
            "import pathlib, time; "
            f"pathlib.Path({str(started)!r}).write_text('ready'); "
            "time.sleep(1.0); "
            f"pathlib.Path({str(survived)!r}).write_text('alive')"
        )
        parent_code = (
            "import pathlib, subprocess, sys, time\n"
            f"subprocess.Popen([sys.executable, '-S', '-c', {child_code!r}])\n"
            f"started = pathlib.Path({str(started)!r})\n"
            "deadline = time.monotonic() + 5\n"
            "while not started.exists() and time.monotonic() < deadline:\n"
            "    time.sleep(0.01)\n"
            "print('parent-exit', flush=True)\n"
        )

        result = run_host(
            root=self.root,
            task_id="task-001",
            command=[sys.executable, "-S", "-c", parent_code],
            cwd=self.root,
            poll_interval=0.01,
        )

        self.assertEqual(result, 0, self.log_file.read_text(encoding="utf-8"))
        self.assertTrue(started.is_file())
        time.sleep(1.2)
        self.assertFalse(survived.exists())
        log_output = self.log_file.read_text(encoding="utf-8")
        self.assertIn('"ownership": "posix_process_group"', log_output)

    def test_host_finalizes_task_when_job_handle_close_fails(self) -> None:
        from unittest.mock import patch

        with (
            patch(
                "tools.oneflow_gui.background_task_host.attach_process_job",
                return_value=True,
            ),
            patch(
                "tools.oneflow_gui.process_execution.close_process_job",
                side_effect=OSError("simulated job handle close failure"),
            ),
        ):
            result = run_host(
                root=self.root,
                task_id="task-001",
                command=[sys.executable, "-c", "print('completed')"],
                cwd=self.root,
                poll_interval=0.01,
            )

        task = self.registry.load("task-001")
        self.assertEqual(result, 1)
        self.assertEqual(task.status, "failed")
        log_output = self.log_file.read_text(encoding="utf-8")
        self.assertIn("cleanup failed", log_output.lower())
        self.assertIn("CloseHandle failed after retry", log_output)
        self.assertIn("Final status: failed", log_output)

    def test_host_cleanup_exception_marks_task_failed(self) -> None:
        from unittest.mock import patch

        with patch(
            "tools.oneflow_gui.background_task_host.cleanup_process_resources",
            side_effect=RuntimeError("simulated cleanup contract failure"),
        ):
            result = run_host(
                root=self.root,
                task_id="task-001",
                command=[sys.executable, "-S", "-c", "print('completed')"],
                cwd=self.root,
                poll_interval=0.01,
            )

        task = self.registry.load("task-001")
        self.assertEqual(result, 1)
        self.assertEqual(task.status, "failed")
        self.assertIn("Process cleanup failed", task.message)
        self.assertIn("simulated cleanup contract failure", self.log_file.read_text(encoding="utf-8"))

    def test_host_marks_incomplete_descendant_ownership_failed(self) -> None:
        from unittest.mock import patch

        with (
            patch(
                "tools.oneflow_gui.background_task_host.attach_process_job",
                return_value=False,
            ),
            patch(
                "tools.oneflow_gui.process_execution.current_platform_key",
                return_value="freebsd",
            ),
        ):
            result = run_host(
                root=self.root,
                task_id="task-001",
                command=[sys.executable, "-S", "-c", "print('completed')"],
                cwd=self.root,
                poll_interval=0.01,
            )

        task = self.registry.load("task-001")
        self.assertEqual(result, 1)
        self.assertEqual(task.status, "failed")
        log_output = self.log_file.read_text(encoding="utf-8")
        self.assertIn("cleanup incomplete", log_output.lower())
        self.assertIn("direct_child_only", log_output)
        self.assertIn("Final status: failed", log_output)

    def test_host_records_nonzero_exit(self) -> None:
        result = run_host(
            root=self.root,
            task_id="task-001",
            command=[sys.executable, "-c", "raise SystemExit(7)"],
            cwd=self.root,
            poll_interval=0.01,
        )

        task = self.registry.load("task-001")
        self.assertEqual(result, 7)
        self.assertEqual(task.status, "failed")
        self.assertIn("code 7", task.message)


if __name__ == "__main__":
    unittest.main()
