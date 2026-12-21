"""Tests for GUI-independent project execution."""

from __future__ import annotations

import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from tools.oneflow_gui.background_project_runner import run_project
from tools.oneflow_gui.process_execution import ProcessCleanupResult
from tools.oneflow_gui.workflow_process import ProcessResult


class BackgroundProjectRunnerTest(unittest.TestCase):
    def test_run_project_propagates_cooperative_stop_signal(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            project = root / "case"
            project.mkdir()
            executable = root / "OneFLOW.exe"
            executable.touch()
            repository = root / "repository"
            repository.mkdir()
            user_data = root / "user-data"
            stop_file = user_data / "background-tasks" / "run-cancel.stop"

            def cancel_process(_command, **kwargs):
                is_cancelled = kwargs["is_cancelled"]
                self.assertFalse(is_cancelled())
                stop_file.parent.mkdir(parents=True, exist_ok=True)
                stop_file.write_text("stop\\n", encoding="utf-8")
                self.assertTrue(is_cancelled())
                return ProcessResult("cancelled", -15, "cancelled by request")

            with patch.dict(os.environ, {"ONEFLOW_HOME": str(user_data)}), patch(
                "tools.oneflow_gui.background_project_runner.run_process",
                side_effect=cancel_process,
            ) as run_process:
                result = run_project(
                    project,
                    executable,
                    "run-cancel",
                    "source",
                    None,
                    repository,
                )

            self.assertEqual(result, -15)
            run_process.assert_called_once()
            manifest = json.loads(
                (
                    user_data
                    / "workflow-data"
                    / "executions"
                    / "run-cancel"
                    / "run-manifest.json"
                ).read_text(encoding="utf-8")
            )
            self.assertEqual(manifest["status"], "cancelled")
            self.assertEqual(manifest["return_code"], -15)

    def test_output_failure_is_not_overridden_by_simultaneous_stop_request(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            project = root / "case"
            project.mkdir()
            executable = root / "OneFLOW.exe"
            executable.touch()
            repository = root / "repository"
            repository.mkdir()
            user_data = root / "user-data"
            stop_file = user_data / "background-tasks" / "run-output-failure.stop"

            def fail_output(_command, **_kwargs):
                stop_file.parent.mkdir(parents=True, exist_ok=True)
                stop_file.write_text("stop", encoding="utf-8")
                return ProcessResult(
                    "failed", 0, "Process output stream failed: stdout read failed",
                    output_errors=("stdout read failed",),
                )

            with patch.dict(os.environ, {"ONEFLOW_HOME": str(user_data)}), patch(
                "tools.oneflow_gui.background_project_runner.run_process",
                side_effect=fail_output,
            ):
                result = run_project(
                    project, executable, "run-output-failure", "source", None, repository
                )

            self.assertEqual(result, 1)
            manifest = json.loads(
                (
                    user_data / "workflow-data" / "executions"
                    / "run-output-failure" / "run-manifest.json"
                ).read_text(encoding="utf-8")
            )
            self.assertEqual(manifest["status"], "failed")
            self.assertEqual(manifest["return_code"], 1)

    def test_incomplete_cleanup_fails_plain_project_run(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            project = root / "case"
            project.mkdir()
            executable = root / "OneFLOW.exe"
            executable.touch()
            repository = root / "repository"
            repository.mkdir()
            user_data = root / "user-data"
            cleanup = ProcessCleanupResult("direct_child_only", ())
            with patch.dict(os.environ, {"ONEFLOW_HOME": str(user_data)}), patch(
                "tools.oneflow_gui.background_project_runner.run_process",
                return_value=ProcessResult(
                    "succeeded", 0, "completed; descendant ownership unavailable", cleanup
                ),
            ):
                result = run_project(
                    project, executable, "run-incomplete-cleanup", "source", None, repository
                )

            self.assertEqual(result, 1)
            manifest = json.loads(
                (
                    user_data / "workflow-data" / "executions"
                    / "run-incomplete-cleanup" / "run-manifest.json"
                ).read_text(encoding="utf-8")
            )
            self.assertEqual(manifest["status"], "failed")
            self.assertEqual(manifest["return_code"], 1)

    def test_runs_plain_project_without_qt(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            project = root / "case"
            project.mkdir()
            executable = root / "OneFLOW.exe"
            executable.touch()
            repository = root / "repository"
            repository.mkdir()

            user_data = root / "user-data"
            with patch.dict(os.environ, {"ONEFLOW_HOME": str(user_data)}), patch(
                "tools.oneflow_gui.background_project_runner.run_process",
                return_value=ProcessResult("succeeded", 0, "completed"),
            ) as run_process:
                result = run_project(
                    project,
                    executable,
                    "run-001",
                    "source",
                    None,
                    repository,
                )

            self.assertEqual(result, 0)
            run_process.assert_called_once()
            command = run_process.call_args.args[0]
            self.assertEqual(command, [str(executable.resolve()), "r", str(project.resolve())])
            self.assertFalse(run_process.call_args.kwargs["is_cancelled"]())
            evidence_root = user_data / "workflow-data" / "executions" / "run-001"
            environment = json.loads(
                (evidence_root / "environment.json").read_text(encoding="utf-8")
            )
            manifest = json.loads(
                (evidence_root / "run-manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(environment["capture_status"], "failed")
            self.assertEqual(manifest["status"], "succeeded")
            self.assertEqual(manifest["return_code"], 0)


if __name__ == "__main__":
    unittest.main()
