"""Tests for the isolated Pipe Tee cross-over GUI entry and command contract."""
from __future__ import annotations

import tempfile
import unittest
from unittest.mock import patch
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
                geometry="all", strategy="all",
                oneflow_executable="OneFLOW.exe", max_steps=3,
                reuse_existing_meshes=True, python_executable="python",
            )
            self.assertEqual(command[0], "python")
            self.assertEqual(command[2:4], ["--gmsh", "gmsh.exe"])
            self.assertEqual(command[4], "--output-root")
            self.assertIn("experiments", command[1])
            self.assertEqual(
                command[-9:],
                ["--geometry", "all", "--strategy", "all",
                 "--oneflow-executable", "OneFLOW.exe", "--max-steps", "3",
                 "--reuse-existing-meshes"],
            )

    def test_default_output_uses_stable_cross_over_directory_without_run_suffix(self):
        path = default_cross_over_output_root()
        self.assertEqual(path.parts[-2:], ("pipe_tee", "cross_over"))
        self.assertFalse(path.name.startswith("run_"))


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
            ("circular_duct", "oecd", "PROCESS_PASS", "NOT_RUN", "12", "1.25", "NOT_CHECKED", "NOT_REPORTED")
        ])

        residual_rows = matrix_rows({
            "results": [{
                "geometry_id": "oecd_nea_vattenfall",
                "generation_method": "circular",
                "status": "PROCESS_PASS",
                "cfd_validation": {
                    "status": "PASS",
                    "residual_summary": {
                        "finite": True,
                        "residuals_last": {"res1": 1.0e-5, "res2": 2.5e-4},
                    },
                },
            }]
        })
        self.assertEqual(
            residual_rows[0][-1],
            "res1=1.000e-05, res2=2.500e-04",
        )

        self.assertEqual(matrix_rows(None), [])


if __name__ == "__main__":
    unittest.main()
