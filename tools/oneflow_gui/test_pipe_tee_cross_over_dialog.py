"""Tests for the isolated Pipe Tee cross-over GUI entry and command contract."""
from __future__ import annotations

import tempfile
import unittest
from unittest.mock import patch
from datetime import datetime
from pathlib import Path

from tools.oneflow_gui.home_window import WorkbenchHomeWindow
from tools.oneflow_gui.pipe_tee_cross_over_dialog import (
    build_cross_over_command, default_cross_over_output_root, matrix_rows,
)


class PipeTeeCrossOverDialogContractTest(unittest.TestCase):
    def test_command_selects_experiment_script_and_all_matrix_dimensions(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            command = build_cross_over_command(
                root, root / "out", "gmsh.exe",
                geometry="all", strategy="all", python_executable="python",
            )
            self.assertEqual(command[0], "python")
            self.assertEqual(command[2:4], ["--gmsh", "gmsh.exe"])
            self.assertEqual(command[4], "--output-root")
            self.assertIn("experiments", command[1])
            self.assertEqual(command[-4:], ["--geometry", "all", "--strategy", "all"])

    def test_default_output_is_separate_from_source_tree_and_timestamped(self):
        with tempfile.TemporaryDirectory() as directory:
            stamp = datetime(2026, 11, 29, 12, 34, 56)
            # The path provider remains user-owned; this checks only the unique suffix.
            path = default_cross_over_output_root(now=stamp)
            self.assertEqual(path.name, "run_20261129_123456_000000")
            self.assertEqual(path.parts[-3:], ("pipe_tee", "cross_over", "run_20261129_123456_000000"))


    def test_home_window_handler_opens_the_isolated_experiment_dialog(self):
        from types import SimpleNamespace

        parent = SimpleNamespace(_repository_root=Path("/repo"))
        with patch("tools.oneflow_gui.home_window.PipeTeeCrossOverDialog") as dialog_type:
            WorkbenchHomeWindow._open_pipe_tee_cross_over(parent)
        dialog_type.assert_called_once_with(Path("/repo"), parent)
        dialog_type.return_value.exec.assert_called_once_with()

    def test_matrix_rows_keep_process_status_without_promoting_acceptance(self):
        rows = matrix_rows({
            "results": [
                {
                    "geometry_id": "circular_duct",
                    "generation_method": "oecd",
                    "status": "PROCESS_PASS",
                    "volume_mesh_summary": {
                        "tetrahedron_elements": 12,
                        "total_tetrahedron_volume": 1.25,
                    },
                }
            ]
        })
        self.assertEqual(rows, [
            ("circular_duct", "oecd", "PROCESS_PASS", "12", "1.25", "NOT_CHECKED")
        ])
        self.assertEqual(matrix_rows(None), [])


if __name__ == "__main__":
    unittest.main()
