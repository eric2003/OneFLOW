"""Tests for the standalone engineering preflight GUI entry point."""

from __future__ import annotations

import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from PySide6.QtWidgets import QApplication

from tools.oneflow_gui.preflight_dialog import PreflightWorker


class PreflightWorkerTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.app = QApplication.instance() or QApplication([])

    def test_runs_the_canonical_read_only_preflight_command(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            worker = PreflightWorker(root)
            results = []
            worker.completed.connect(
                lambda succeeded, code, output: results.append(
                    (succeeded, code, output)
                )
            )
            with patch(
                "tools.oneflow_gui.preflight_dialog.subprocess.run",
                return_value=subprocess.CompletedProcess(
                    args=["python", "-m", "tools.verification.preflight"],
                    returncode=0,
                    stdout="WARN: declared implementation deferred",
                    stderr="",
                ),
            ) as run:
                worker.run()

            self.assertEqual(len(results), 1)
            self.assertTrue(results[0][0])
            self.assertEqual(results[0][1], 0)
            self.assertIn("WARN:", results[0][2])
            args, kwargs = run.call_args
            self.assertEqual(
                args[0][-3:],
                ["-m", "tools.verification.preflight"],
            )
            self.assertEqual(kwargs["cwd"], root.resolve())
            self.assertEqual(kwargs["timeout"], 120)
            self.assertFalse(kwargs["check"])

    def test_nonzero_preflight_exit_is_reported_as_failure(self) -> None:
        worker = PreflightWorker(Path.cwd())
        results = []
        worker.completed.connect(
            lambda succeeded, code, output: results.append(
                (succeeded, code, output)
            )
        )
        with patch(
            "tools.oneflow_gui.preflight_dialog.subprocess.run",
            return_value=subprocess.CompletedProcess(
                args=["python", "-m", "tools.verification.preflight"],
                returncode=1,
                stdout="FAIL: invalid contract",
                stderr="",
            ),
        ):
            worker.run()

        self.assertEqual(results, [(False, 1, "FAIL: invalid contract")])


if __name__ == "__main__":
    unittest.main()
