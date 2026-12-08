from __future__ import annotations

import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from grid.stl_to_gmsh import generate_volume_mesh


class GmshRetryPolicyTest(unittest.TestCase):
    def _mesh(self, tetrahedra: int = 4) -> dict:
        return {"nodes": 12, "tetrahedron_elements": tetrahedra}

    def test_first_success_stops_without_a_second_gmsh_process(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "mesh.msh"
            command = ["gmsh", "input.geo", "-3"]
            completed = subprocess.CompletedProcess(command, 0, "done", "")
            with (
                mock.patch.object(generate_volume_mesh.subprocess, "run", return_value=completed) as run,
                mock.patch.object(generate_volume_mesh, "inspect_msh4", return_value=self._mesh()),
            ):
                result, mesh, attempts = generate_volume_mesh._run_gmsh_until_valid_mesh(
                    command, output, 30,
                )

        self.assertIs(result, completed)
        self.assertEqual(mesh["tetrahedron_elements"], 4)
        self.assertEqual(len(attempts), 1)
        self.assertEqual(attempts[0]["status"], "PASS")
        run.assert_called_once()

    def test_empty_volume_mesh_retries_once_and_accepts_second_success(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "mesh.msh"
            command = ["gmsh", "input.geo", "-3", "-nt", "1"]
            completed = subprocess.CompletedProcess(command, 0, "done", "")
            with (
                mock.patch.object(
                    generate_volume_mesh.subprocess, "run",
                    side_effect=[completed, completed],
                ) as run,
                mock.patch.object(
                    generate_volume_mesh, "inspect_msh4",
                    side_effect=[self._mesh(0), self._mesh(7)],
                ),
                mock.patch("builtins.print"),
            ):
                result, mesh, attempts = generate_volume_mesh._run_gmsh_until_valid_mesh(
                    command, output, 30,
                )

        self.assertIs(result, completed)
        self.assertEqual(mesh["tetrahedron_elements"], 7)
        self.assertEqual([item["status"] for item in attempts], ["FAIL", "PASS"])
        self.assertEqual(run.call_count, 2)
        self.assertEqual(run.call_args_list[0].args[0], run.call_args_list[1].args[0])

    def test_timeout_is_terminal_and_is_not_retried(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "mesh.msh"
            command = ["gmsh", "input.geo", "-3"]
            timeout = subprocess.TimeoutExpired(command, 90, output="meshing", stderr="still running")
            with mock.patch.object(
                generate_volume_mesh.subprocess, "run", side_effect=timeout,
            ) as run:
                with self.assertRaises(subprocess.TimeoutExpired) as raised:
                    generate_volume_mesh._run_gmsh_until_valid_mesh(command, output, 90)

        run.assert_called_once()
        self.assertEqual(len(raised.exception.gmsh_attempts), 1)
        self.assertEqual(raised.exception.gmsh_attempts[0]["error_type"], "TimeoutExpired")
        self.assertIn("still running", raised.exception.gmsh_attempts[0]["stderr_tail"])

    def test_geometric_containment_failure_is_terminal(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "mesh.msh"
            command = ["gmsh", "input.geo", "-3"]
            completed = subprocess.CompletedProcess(command, 0, "mesh generated", "")
            failure = generate_volume_mesh.MeshGeometryValidationError(
                "Tetrahedron 17 has a sample outside the Boolean-union fluid domain"
            )
            with (
                mock.patch.object(
                    generate_volume_mesh.subprocess, "run", return_value=completed,
                ) as run,
                mock.patch.object(
                    generate_volume_mesh, "inspect_msh4", side_effect=failure,
                ),
            ):
                with self.assertRaises(
                    generate_volume_mesh.MeshGeometryValidationError
                ) as raised:
                    generate_volume_mesh._run_gmsh_until_valid_mesh(command, output, 30)

        run.assert_called_once()
        self.assertEqual(len(raised.exception.gmsh_attempts), 1)
        self.assertIn("outside the Boolean-union", raised.exception.gmsh_attempts[0]["error"])

    def test_windows_heap_corruption_is_terminal(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "mesh.msh"
            command = ["gmsh", "input.geo", "-3"]
            failure = subprocess.CalledProcessError(
                3221226356, command, output="heap corruption", stderr="STATUS_HEAP_CORRUPTION",
            )
            with (
                mock.patch.object(
                    generate_volume_mesh.subprocess, "run", side_effect=failure,
                ) as run,
                mock.patch("builtins.print"),
            ):
                with self.assertRaises(subprocess.CalledProcessError) as raised:
                    generate_volume_mesh._run_gmsh_until_valid_mesh(command, output, 30)

        run.assert_called_once()
        self.assertEqual(len(raised.exception.gmsh_attempts), 1)
        self.assertIn("STATUS_HEAP_CORRUPTION", raised.exception.gmsh_attempts[0]["stderr_tail"])

    def test_empty_volume_failure_retains_gmsh_stdout_and_stderr(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "mesh.msh"
            command = ["gmsh", "input.geo", "-3"]
            completed = subprocess.CompletedProcess(
                command, 0, "surface mesh completed", "Warning: invalid surface",
            )
            with (
                mock.patch.object(
                    generate_volume_mesh.subprocess, "run",
                    side_effect=[completed, completed, completed],
                ) as run,
                mock.patch.object(
                    generate_volume_mesh, "inspect_msh4",
                    return_value=self._mesh(0),
                ),
                mock.patch("builtins.print"),
            ):
                with self.assertRaises(RuntimeError) as raised:
                    generate_volume_mesh._run_gmsh_until_valid_mesh(command, output, 30)

        self.assertEqual(run.call_count, generate_volume_mesh.MAX_GMSH_ATTEMPTS)
        attempts = raised.exception.gmsh_attempts
        self.assertEqual(len(attempts), 3)
        self.assertIn("surface mesh completed", attempts[0]["stdout_tail"])
        self.assertIn("invalid surface", attempts[0]["stderr_tail"])

    def test_process_failure_retries_but_never_exceeds_three_attempts(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "mesh.msh"
            command = ["gmsh", "input.geo", "-3"]
            failure = subprocess.CalledProcessError(2, command, output="bad", stderr="invalid surface")
            with (
                mock.patch.object(
                    generate_volume_mesh.subprocess, "run",
                    side_effect=[failure, failure, failure],
                ) as run,
                mock.patch("builtins.print"),
            ):
                with self.assertRaises(subprocess.CalledProcessError) as raised:
                    generate_volume_mesh._run_gmsh_until_valid_mesh(command, output, 30)

        self.assertEqual(run.call_count, generate_volume_mesh.MAX_GMSH_ATTEMPTS)
        self.assertEqual(generate_volume_mesh.MAX_GMSH_ATTEMPTS, 3)
        self.assertEqual(len(raised.exception.gmsh_attempts), 3)
        self.assertTrue(all(item["status"] == "FAIL" for item in raised.exception.gmsh_attempts))
        self.assertIn("invalid surface", raised.exception.gmsh_attempts[-1]["stderr_tail"])


if __name__ == "__main__":
    unittest.main()
