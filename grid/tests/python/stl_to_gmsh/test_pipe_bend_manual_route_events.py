"""Runtime event-contract tests for Pipe Bend Manual STL routes."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from tools.verification.implementation_detection import scan_implementation_logs

ROOT = Path(__file__).resolve().parents[4]


def _load_runner(name: str, relative_path: str):
    path = ROOT / relative_path
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CPP_RUNNER = _load_runner(
    "oneflow_pipe_bend_manual_cpp_events",
    "grid/stl_to_gmsh/run_pipe_geometry_native_cpp_case.py",
)
HYBRID_RUNNER = _load_runner(
    "oneflow_pipe_bend_manual_hybrid_events",
    "grid/stl_to_gmsh/run_pipe_geometry_hybrid_case.py",
)


class PipeBendManualRouteEventTest(TestCase):
    def _prepare_executable(self, directory: Path) -> Path:
        executable = directory / "OneFLOW_Geometry_CLI"
        executable.write_text("mock executable", encoding="utf-8")
        return executable

    def _fake_cpp_cli(self, command, **_kwargs):
        if command[1] == "pipe-bend":
            stl = Path(command[command.index("--output") + 1])
            stl.parent.mkdir(parents=True, exist_ok=True)
            stl.write_text("mock STL", encoding="ascii")
            (stl.parent / "region_manifest.json").write_text("{}", encoding="utf-8")
            return
        events = Path(command[command.index("--events") + 1])
        implementation_id = command[command.index("--implementation-id") + 1]
        stage = command[command.index("--stage-id") + 1]
        events.parent.mkdir(parents=True, exist_ok=True)
        records = []
        for event, status in (("stage_start", "RUNNING"), ("stage_end", "PASS")):
            records.append({
                "schema": "oneflow.execution-stage-event",
                "version": 1,
                "language": "cpp",
                "module": "OneFLOW_Geometry_CLI",
                "role": "core",
                "implementation_id": implementation_id,
                "stage_id": stage,
                "stage": stage,
                "event": event,
                "status": status,
            })
        events.write_text(
            "".join(json.dumps(record) + "\n" for record in records),
            encoding="utf-8",
        )

    def test_native_cpp_manual_route_records_both_core_stages(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            case = root / "cpp" / "stl_to_gmsh"
            executable = self._prepare_executable(root)
            with patch.object(CPP_RUNNER.subprocess, "run", side_effect=self._fake_cpp_cli):
                mesh = CPP_RUNNER.run_case(
                    case, gmsh="gmsh", executable=executable, mesh_size=0.2,
                )

            self.assertTrue(mesh.is_absolute())
            self.assertEqual(
                mesh.parts[-3:],
                ("stl_to_gmsh", "results", "pipe_bend_90_degree.msh"),
            )
            self.assertTrue((case / "events" / "volume_mesh_generation.events.jsonl").is_file())
            report = scan_implementation_logs(case)
            self.assertEqual(len(report["implementations"]), 1)
            implementation = report["implementations"][0]
            self.assertEqual(implementation["classification"], "C++")
            self.assertEqual(implementation["status"], "C++")
            self.assertEqual(
                implementation["observed_stages"],
                ["source_stl_generation", "volume_mesh_generation"],
            )

    def test_hybrid_manual_route_keeps_python_volume_core_evidence(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            case = root / "hybrid" / "stl_to_gmsh"
            executable = self._prepare_executable(root)

            def fake_process(command, **_kwargs):
                if command[1] == "pipe-bend":
                    stl = Path(command[command.index("--output") + 1])
                    stl.parent.mkdir(parents=True, exist_ok=True)
                    stl.write_text("mock STL", encoding="ascii")
                    (stl.parent / "region_manifest.json").write_text("{}", encoding="utf-8")
                else:
                    output = Path(command[command.index("--output") + 1])
                    output.parent.mkdir(parents=True, exist_ok=True)
                    output.write_text("mock MSH", encoding="ascii")

            with patch.object(HYBRID_RUNNER.subprocess, "run", side_effect=fake_process):
                HYBRID_RUNNER.run_case(
                    case, gmsh="gmsh", executable=executable, mesh_size=0.2,
                )

            report = scan_implementation_logs(case)
            self.assertEqual(len(report["implementations"]), 1)
            implementation = report["implementations"][0]
            self.assertEqual(implementation["classification"], "Hybrid")
            self.assertEqual(implementation["status"], "Hybrid")
            self.assertEqual(
                implementation["observed_stages"],
                ["source_stl_generation", "volume_mesh_generation"],
            )
            volume_events = [
                json.loads(line)
                for line in (case / "events" / "volume_mesh_generation.events.jsonl")
                .read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual({event["language"] for event in volume_events}, {"python"})


if __name__ == "__main__":
    import unittest
    unittest.main()
