"""Tests for launching and stopping background task hosts."""

from __future__ import annotations

import sys
from dataclasses import replace
import tempfile
import time
import unittest
from unittest.mock import patch
from pathlib import Path

from tools.oneflow_gui.background_task_manager import (
    request_background_stop,
    start_background_task,
)
from tools.oneflow_gui.background_task_registry import BackgroundTask, BackgroundTaskRegistry


class BackgroundTaskManagerTest(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.repository_root = Path(__file__).resolve().parents[2]
        self.registry = BackgroundTaskRegistry(self.root)
        self.log_file = self.root / "logs" / "task.log"
        self.registry.save(
            BackgroundTask.create(
                task_id="task-002",
                project_directory=self.root,
                executable=Path(sys.executable),
                execution_mode="source",
                log_file=self.log_file,
            )
        )

    def test_launch_detached_host_and_wait_for_terminal_state(self) -> None:
        start_background_task(
            root=self.root,
            task_id="task-002",
            command=[sys.executable, "-c", "print('managed')"],
            cwd=self.root,
            repository_root=self.repository_root,
        )
        deadline = time.monotonic() + 10
        while time.monotonic() < deadline:
            task = self.registry.load("task-002")
            if task.status in {"succeeded", "failed", "stopped", "lost"}:
                break
            time.sleep(0.05)
        task = self.registry.load("task-002")
        log_output = (
            self.log_file.read_text(encoding="utf-8")
            if self.log_file.is_file()
            else "<task log was not created>"
        )
        self.assertEqual(
            task.status,
            "succeeded",
            f"Background task ended as {task.status!r}: {task.message}\n"
            f"Task log:\n{log_output}",
        )
        self.assertIn("managed", log_output)

    def test_invalid_command_is_rejected_before_config_or_host_launch(self) -> None:
        config_directory = self.root / "background-task-config"
        with patch("tools.oneflow_gui.background_task_manager.subprocess.Popen") as popen:
            with self.assertRaisesRegex(ValueError, "non-empty sequence"):
                start_background_task(
                    root=self.root,
                    task_id="task-002",
                    command=[sys.executable, ""],
                    cwd=self.root,
                    repository_root=self.repository_root,
                )
        popen.assert_not_called()
        self.assertFalse(config_directory.exists())

    def test_existing_host_prevents_a_second_launch(self) -> None:
        self.registry.update(
            "task-002",
            lambda current: replace(current, status="running", host_pid=12345),
        )
        config_directory = self.root / "background-task-config"
        with patch("tools.oneflow_gui.background_task_manager.subprocess.Popen") as popen:
            with self.assertRaisesRegex(ValueError, "not awaiting a background host"):
                start_background_task(
                    root=self.root,
                    task_id="task-002",
                    command=[sys.executable, "-c", "pass"],
                    cwd=self.root,
                    repository_root=self.repository_root,
                )
        popen.assert_not_called()
        self.assertFalse(config_directory.exists())

    def test_stop_request_is_written_for_active_task(self) -> None:
        request_background_stop(self.root, "task-002")
        self.assertTrue((self.registry.records_directory / "task-002.stop").is_file())
        self.assertEqual(self.registry.load("task-002").status, "stopping")


if __name__ == "__main__":
    unittest.main()
