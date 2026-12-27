"""Tests for catalog-driven development Case command construction."""

from __future__ import annotations

import json
import tempfile
import unittest
from unittest import mock
from pathlib import Path, PurePosixPath

from tools.oneflow_gui.case_repository import (
    build_case_command, build_python_case_command, load_cases,
)
from tools.oneflow_gui.models import CaseDefinition


class PythonCaseCommandTest(unittest.TestCase):
    def _case(self, *, requires_gmsh: bool) -> CaseDefinition:
        return CaseDefinition(
            case_id="pipe-bend" if requires_gmsh else "sample-python",
            title="Sample Python Case",
            case_directory=PurePosixPath("/repository/case"),
            runtime_config=None,
            profile=None,
            layout=None,
            execution_kind="python",
            execution_script=PurePosixPath("/repository/run_case.py"),
            requires_gmsh=requires_gmsh,
        )

    def test_required_gmsh_is_passed_to_python_case(self) -> None:
        case = self._case(requires_gmsh=True)
        command = build_python_case_command(
            case,
            PurePosixPath("/workspace/pipe-bend"),
            python_executable="python",
            gmsh_executable="/opt/gmsh/bin/gmsh",
        )
        self.assertEqual(
            command,
            (
                "python",
                "/repository/run_case.py",
                "--case-directory",
                "/workspace/pipe-bend",
                "--gmsh",
                "/opt/gmsh/bin/gmsh",
            ),
        )

    def test_missing_required_gmsh_fails_before_launch(self) -> None:
        with self.assertRaisesRegex(ValueError, "GMSH_EXECUTABLE"):
            build_python_case_command(
                self._case(requires_gmsh=True),
                Path("/workspace/pipe-bend"),
                python_executable="python",
            )

    def test_gmsh_is_not_added_to_python_cases_that_do_not_require_it(self) -> None:
        command = build_python_case_command(
            self._case(requires_gmsh=False),
            PurePosixPath("/workspace/sample"),
            python_executable="python",
        )
        self.assertNotIn("--gmsh", command)

    def test_multi_implementation_case_loads_without_case_level_script(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            case_directory = root / "grid" / "sample"
            (case_directory / "input").mkdir(parents=True)
            (case_directory / "python").mkdir()
            (case_directory / "cpp").mkdir()
            (case_directory / "expected.json").write_text("{}", encoding="utf-8")
            (case_directory / "input" / "model.stl").write_text(
                "solid sample\nendsolid sample\n", encoding="ascii"
            )
            python_runner = case_directory / "python" / "run_case.py"
            cpp_runner = case_directory / "cpp" / "run_case.py"
            python_runner.write_text("raise SystemExit(0)\n", encoding="utf-8")
            cpp_runner.write_text("raise SystemExit(0)\n", encoding="utf-8")
            catalog = {
                "schema": "oneflow.case-catalog",
                "version": 1,
                "cases": [{
                    "id": "sample_multi",
                    "title": "Sample multi-implementation Case",
                    "directory": "grid/sample",
                    "group": "Tests",
                    "execution": {
                        "kind": "python",
                        "implementations": [
                            {"id": "python_reference", "kind": "python",
                             "implementation_status": "Implemented",
                             "verification_status": "Not Assessed",
                             "script": "grid/sample/python/run_case.py"},
                            {"id": "native_cpp_geometry", "kind": "cpp",
                             "implementation_status": "Implemented",
                             "verification_status": "Not Assessed",
                             "script": "grid/sample/cpp/run_case.py"},
                        ],
                    },
                }],
            }
            (root / "grid" / "case_catalog.json").write_text(
                json.dumps(catalog), encoding="utf-8"
            )

            case = load_cases(root)[0]

            self.assertIsNone(case.execution_script)
            self.assertIsNone(case.default_implementation)
            command = build_case_command(
                case, root / "workspace", python_executable="python",
                implementation_id="python_reference",
            )
            self.assertEqual(Path(command[1]), python_runner.resolve())

    def test_multi_implementation_case_requires_explicit_id_before_command_build(self) -> None:
        repository_root = Path(__file__).resolve().parents[2]
        case = next(
            item for item in load_cases(repository_root)
            if item.case_id == "stl_to_gmsh_pipe_bend_90_degree"
        )
        self.assertIsNone(case.default_implementation)
        with self.assertRaisesRegex(ValueError, "select one explicitly"):
            build_case_command(
                case,
                Path("/workspace/pipe-bend"),
                python_executable="python",
                gmsh_executable="gmsh",
            )

    def test_pipe_bend_native_cpp_implementation_uses_python_runner_adapter(self) -> None:
        repository_root = Path(__file__).resolve().parents[2]
        case = next(
            item for item in load_cases(repository_root)
            if item.case_id == "stl_to_gmsh_pipe_bend_90_degree"
        )
        command = build_case_command(
            case, Path("/workspace/pipe-bend"),
            python_executable="python",
            gmsh_executable="gmsh",
            implementation_id="native_cpp_geometry",
        )
        self.assertEqual(command[0], "python")
        runner_path = Path(command[1])
        self.assertEqual(runner_path.name, "run_case.py")
        self.assertEqual(runner_path.parent.name, "cpp")
        self.assertIn("--case-directory", command)
        self.assertIn("--gmsh", command)
        self.assertNotIn("OneFLOW.exe", command)

    def test_s_bend_not_implemented_cpp_is_valid_but_not_executable(self) -> None:
        repository_root = Path(__file__).resolve().parents[2]
        cases = load_cases(repository_root)
        s_bend = next(
            case for case in cases if case.case_id == "stl_to_gmsh_pipe_bend_s_bend"
        )
        self.assertEqual(
            [item.implementation_id for item in s_bend.implementations],
            ["python_reference"],
        )
        self.assertEqual(
            s_bend.default_implementation,
            "python_reference",
        )

    def test_cpp_native_cli_runner_is_retained_and_invoked_directly(self) -> None:
        repository_root = Path(__file__).resolve().parents[2]
        case = next(
            item for item in load_cases(repository_root)
            if item.case_id == "stl_to_gmsh_pipe_tee_circular_duct_occ_native"
        )
        native = next(
            item for item in case.implementations
            if item.implementation_id == "native_cpp_geometry"
        )
        self.assertEqual(native.kind, "cpp")
        self.assertEqual(native.runner, "native_cli")
        self.assertIsNone(native.runner_script)
        self.assertEqual(native.command, "circular-tee-occ-native-case")
        executable = (repository_root / "build/bin/Debug/OneFLOW_Geometry_CLI.exe").resolve()
        with mock.patch(
            "tools.oneflow_gui.case_repository.discover_geometry_executable",
            return_value=executable,
        ):
            staged_directory = Path(__file__).resolve().parent / "circular-tee"
            command = build_case_command(
                case, staged_directory,
                python_executable="python", gmsh_executable="gmsh",
                implementation_id="native_cpp_geometry",
            )
        self.assertEqual(command[:-1], (
            str(executable), "circular-tee-occ-native-case",
            "--case-directory", str(staged_directory),
            "--gmsh", "gmsh", "--mesh-size",
        ))
        self.assertEqual(float(command[-1]), 3.0)

    def test_crawford_y_junction_occ_native_is_registered_for_gui(self) -> None:
        repository_root = Path(__file__).resolve().parents[2]
        case = next(
            item for item in load_cases(repository_root)
            if item.case_id == "stl_to_gmsh_pipe_y_junction_crawford_2005_occ_native"
        )
        self.assertEqual(case.execution_kind, "python")
        self.assertTrue(case.requires_gmsh)
        self.assertEqual(case.default_implementation, "python_reference")
        command = build_case_command(
            case,
            Path("/workspace/crawford-y-junction"),
            python_executable="python",
            gmsh_executable="gmsh",
        )
        runner_path = command[1].replace("\\", "/")
        self.assertTrue(runner_path.endswith(
            "automatic_tetrahedra/occ_native/python/run_case.py"
        ))
        self.assertIn("--case-directory", command)
        self.assertIn("--gmsh", command)

    def test_pipe_bend_catalog_declares_gmsh_requirement(self) -> None:
        repository_root = Path(__file__).resolve().parents[2]
        cases = load_cases(repository_root)
        pipe_bend = next(
            case for case in cases if case.case_id == "stl_to_gmsh_pipe_bend_90_degree"
        )
        self.assertTrue(pipe_bend.requires_gmsh)


if __name__ == "__main__":
    unittest.main()
