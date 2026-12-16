"""Tests for isolated sequential graph execution and failure propagation."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from tools.oneflow_gui.process_execution import ProcessCleanupOperation, ProcessCleanupResult
from tools.oneflow_gui.workflow_graph_runner import run_case_graph
from tools.oneflow_gui.workflow_process import ProcessResult
from tools.oneflow_gui.workflow_plan import build_case_graph_plan


class WorkflowGraphRunnerTest(unittest.TestCase):
    def _plan(self, root: Path):
        (root / "solver" / "script").mkdir(parents=True)
        (root / "independent").mkdir()
        (root / "mesh").mkdir()
        (root / "solver" / "script" / "cfd.txt").write_text(
            'string gridFileName = "grid/old.ofl";\n', encoding="utf-8"
        )
        return build_case_graph_plan(
            [
                {
                    "id": "solver",
                    "directory": "solver",
                    "depends_on": ["mesh"],
                    "inputs": [
                        {
                            "artifact": "grid",
                            "setting": "gridFileName",
                            "parameter_file": "script/cfd.txt",
                        }
                    ],
                },
                {"id": "independent", "directory": "independent"},
                {
                    "id": "mesh",
                    "directory": "mesh",
                    "outputs": [{"id": "grid", "path": "results/mesh.ofl"}],
                    "runtime_directory": "cpp",
                },
            ],
            root,
        )

    def test_solver_runs_after_mesh_with_staged_artifact_binding(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            plan = self._plan(root)
            runtime_directories = {
                step.case_id: step.runtime_directory for step in plan.steps
            }
            self.assertEqual(
                runtime_directories,
                {"independent": None, "mesh": Path("cpp"), "solver": None},
            )
            run_root = root / "run"
            (run_root / "cpp").mkdir(parents=True)
            invoked = []

            def run_step(step):
                invoked.append(step.case_id)
                expected_directory = (
                    run_root / step.runtime_directory
                    if step.runtime_directory is not None else run_root / "cases" / step.case_id
                ).resolve()
                self.assertEqual(step.directory.resolve(), expected_directory)
                if step.case_id == "mesh":
                    output = step.directory / "results" / "mesh.ofl"
                    output.parent.mkdir(parents=True, exist_ok=True)
                    output.write_bytes(b"mesh")
                if step.case_id == "solver":
                    binding = step.inputs[0]
                    producer_directory = (run_root / "cpp").resolve()
                    self.assertEqual(binding.source_case_directory.resolve(), producer_directory)
                    self.assertTrue(binding.source_path.is_file())
                    self.assertEqual(
                        binding.runtime_overrides["sourceGridCaseDir"],
                        str(producer_directory),
                    )
                    self.assertEqual(
                        binding.runtime_overrides["gridFileName"],
                        "results/mesh.ofl",
                    )
                    config = (step.directory / "script" / "cfd.txt").read_text(encoding="utf-8")
                    escaped_producer_path = str(producer_directory).replace(chr(92), chr(92) * 2)
                    self.assertIn(
                        f'string sourceGridCaseDir = "{escaped_producer_path}";',
                        config,
                    )
                    self.assertIn('string gridFileName = "results/mesh.ofl";', config)
                return "succeeded", "ok"

            result = run_case_graph(plan, run_step, run_root=run_root)
            self.assertEqual(
                result.status,
                "succeeded",
                "; ".join(
                    f"{item.case_id}: {item.status}: {item.message}"
                    for item in result.cases
                ),
            )
            self.assertEqual(invoked, ["independent", "mesh", "solver"])
            self.assertEqual(
                (root / "solver" / "script" / "cfd.txt").read_text(encoding="utf-8"),
                'string gridFileName = "grid/old.ofl";\n',
            )

    def test_incomplete_descendant_ownership_blocks_dependents(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            plan = self._plan(root)
            run_root = root / "run"
            cleanup = ProcessCleanupResult("direct_child_only", ())

            def run_step(step):
                if step.case_id == "mesh":
                    output = step.directory / "results" / "mesh.ofl"
                    output.parent.mkdir(parents=True, exist_ok=True)
                    output.write_bytes(b"mesh")
                    return ProcessResult(
                        "succeeded", 0, "mesh complete; descendant ownership unavailable", cleanup
                    )
                return "succeeded", "ok"

            result = run_case_graph(plan, run_step, run_root=run_root)
            mesh_result = next(item for item in result.cases if item.case_id == "mesh")

            statuses = {item.case_id: item.status for item in result.cases}
            self.assertEqual(result.status, "failed")
            self.assertEqual(statuses["mesh"], "succeeded")
            self.assertEqual(statuses["solver"], "skipped")
            self.assertEqual(statuses["independent"], "succeeded")
            self.assertEqual(mesh_result.return_code, 0)
            self.assertIs(mesh_result.cleanup, cleanup)
            self.assertTrue(mesh_result.cleanup.success)
            self.assertFalse(mesh_result.cleanup.complete)
            self.assertIn("Process cleanup incomplete", mesh_result.message)

    def test_output_stream_failure_fails_case_and_blocks_dependents(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            plan = self._plan(root)
            errors = ("stdout read failed: OSError: pipe closed",)

            def run_step(step):
                if step.case_id == "mesh":
                    return ProcessResult(
                        "succeeded", 0, "Process output stream failed: " + "; ".join(errors),
                        ProcessCleanupResult("posix_process_group", ()), errors,
                    )
                return "succeeded", "ok"

            result = run_case_graph(plan, run_step, run_root=root / "run")
            statuses = {item.case_id: item.status for item in result.cases}
            mesh = next(item for item in result.cases if item.case_id == "mesh")
            self.assertEqual(statuses["mesh"], "failed")
            self.assertEqual(statuses["solver"], "skipped")
            self.assertEqual(result.status, "failed")
            self.assertEqual(mesh.return_code, 0)
            self.assertEqual(mesh.output_errors, errors)
            self.assertIn("stdout read failed", mesh.message)

    def test_cleanup_failure_preserves_execution_status_and_blocks_dependents(self) -> None:
        """oneflow-contract-evidence: runtime/gui-process-execution/workflow-cleanup-failure"""
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            plan = self._plan(root)
            cleanup = ProcessCleanupResult(
                "posix_process_group",
                (ProcessCleanupOperation("posix_process_group", True, False, "permission denied"),),
            )

            def run_step(step):
                if step.case_id == "mesh":
                    output = step.directory / "results" / "mesh.ofl"
                    output.parent.mkdir(parents=True, exist_ok=True)
                    output.write_bytes(b"mesh")
                    return ProcessResult(
                        "succeeded", 0, "mesh process exited successfully", cleanup
                    )
                return "succeeded", "ok"

            result = run_case_graph(plan, run_step, run_root=root / "run")
            statuses = {item.case_id: item.status for item in result.cases}
            mesh_result = next(item for item in result.cases if item.case_id == "mesh")

            self.assertEqual(statuses["mesh"], "succeeded")
            self.assertEqual(statuses["solver"], "skipped")
            self.assertEqual(statuses["independent"], "succeeded")
            self.assertEqual(result.status, "failed")
            self.assertEqual(mesh_result.return_code, 0)
            self.assertIs(mesh_result.cleanup, cleanup)
            self.assertIn("permission denied", mesh_result.message)

    def test_cancelled_case_preserves_cancelled_status_when_cleanup_fails(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            plan = self._plan(root)
            cleanup = ProcessCleanupResult(
                "posix_process_group",
                (ProcessCleanupOperation("posix_process_group", True, False, "permission denied"),),
            )

            def run_step(step):
                if step.case_id == "mesh":
                    return ProcessResult("cancelled", -9, "user stopped", cleanup)
                return "succeeded", "ok"

            result = run_case_graph(plan, run_step, run_root=root / "run")
            mesh = next(item for item in result.cases if item.case_id == "mesh")
            self.assertEqual(mesh.status, "cancelled")
            self.assertIs(mesh.cleanup, cleanup)
            self.assertIn("permission denied", mesh.message)
            self.assertEqual(result.status, "failed")

    def test_in_place_mode_runs_cases_in_project_directories(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            plan = self._plan(root)
            invoked = []

            def run_step(step):
                invoked.append(step.case_id)
                self.assertEqual(step.directory.resolve(), (root / step.case_id).resolve())
                if step.case_id == "mesh":
                    output = step.directory / "results" / "mesh.ofl"
                    output.parent.mkdir(parents=True, exist_ok=True)
                    output.write_bytes(b"mesh")
                if step.case_id == "solver":
                    config = (step.directory / "script" / "cfd.txt").read_text(encoding="utf-8")
                    escaped_mesh_path = str((root / "mesh").resolve()).replace(chr(92), chr(92) * 2)
                    self.assertIn(f'string sourceGridCaseDir = "{escaped_mesh_path}";', config)
                    self.assertIn('string gridFileName = "results/mesh.ofl";', config)
                return "succeeded", "ok"

            result = run_case_graph(
                plan,
                run_step,
                run_root=root / ".oneflow-runs" / "run-1",
                in_place=True,
            )

            self.assertEqual(result.status, "succeeded")
            self.assertEqual(invoked, ["independent", "mesh", "solver"])
            self.assertTrue((root / "mesh" / "results" / "mesh.ofl").is_file())
            self.assertFalse((root / ".oneflow-runs" / "run-1").exists())

    def test_failed_mesh_blocks_solver_but_independent_case_runs(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            plan = self._plan(root)
            invoked = []

            def run_step(step):
                invoked.append(step.case_id)
                if step.case_id == "mesh":
                    return "failed", "mesh conversion failed"
                return "succeeded", "ok"

            result = run_case_graph(plan, run_step, run_root=root / "run")
            statuses = {item.case_id: item.status for item in result.cases}
            self.assertEqual(statuses["mesh"], "failed")
            self.assertEqual(statuses["solver"], "skipped")
            self.assertEqual(statuses["independent"], "succeeded")
            self.assertNotIn("solver", invoked)
            self.assertEqual(result.status, "failed")

    def test_missing_grid_file_blocks_solver(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            plan = self._plan(root)
            invoked = []
            run_root = root / "run"
            (run_root / "cpp").mkdir(parents=True)
            result = run_case_graph(
                plan,
                lambda step: (invoked.append(step.case_id) or "succeeded", "ok"),
                run_root=run_root,
            )
            statuses = {item.case_id: item.status for item in result.cases}
            self.assertEqual(statuses["mesh"], "failed")
            self.assertEqual(statuses["solver"], "skipped")
            self.assertNotIn("solver", invoked)
            self.assertIn("Declared output artifacts were not produced", next(item.message for item in result.cases if item.case_id == "mesh"))

    def test_cancelled_case_stops_later_independent_cases(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            plan = self._plan(root)
            invoked = []

            def run_step(step):
                invoked.append(step.case_id)
                if step.case_id == "independent":
                    return "cancelled", "user stopped"
                return "succeeded", "ok"

            result = run_case_graph(plan, run_step, run_root=root / "run")
            self.assertEqual(invoked, ["independent"])
            self.assertTrue(all(item.status == "cancelled" for item in result.cases))
            self.assertEqual(result.status, "cancelled")

    def test_cancelled_run_does_not_stage_or_launch_cases(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            plan = self._plan(root)
            invoked = []
            run_root = root / "run"
            result = run_case_graph(
                plan,
                lambda step: (invoked.append(step.case_id) or "succeeded", "ok"),
                run_root=run_root,
                is_cancelled=lambda: True,
            )
            self.assertEqual(invoked, [])
            self.assertEqual(result.status, "cancelled")
            self.assertTrue(all(item.status == "cancelled" for item in result.cases))
            self.assertFalse(run_root.exists())


if __name__ == "__main__":
    unittest.main()
