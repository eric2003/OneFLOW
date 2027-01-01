from __future__ import annotations

import subprocess
import tempfile
import unittest
from pathlib import Path

from tools.verification.change_gate import _changed_files_from_base, select_test_commands
from tools.oneflow_gui.test_runner import _PYTHON_UNIT_TESTS


class ChangeGateSelectionTest(unittest.TestCase):
    def setUp(self):
        self.registry = (
            ("mesh geometry", ("-m", "unittest", "grid.tests.python.stl_to_gmsh.test_geometry")),
            ("surface import", ("-m", "unittest", "grid.tests.python.stl_import.test_surface")),
            ("GUI mesh", ("-m", "unittest", "tools.oneflow_gui.test_mesh_validation")),
            ("GUI unrelated", ("-m", "unittest", "tools.oneflow_gui.test_parameter_model")),
            ("verification", ("-m", "unittest", "tools.verification.test_preflight")),
            ("verification discovery", ("-m", "unittest", "discover", "-s", "tools/verification", "-p", "test_*.py")),
            ("workflow discover", ("-m", "unittest", "discover", "-s", "tools", "-p", "test_workflow.py")),
            ("mesh catalog", ("tools/test_mesh_cases.py",)),
        )

    def _git(self, root: Path, *arguments: str) -> str:
        result = subprocess.run(
            ("git", *arguments), cwd=root, text=True, capture_output=True, check=True
        )
        return result.stdout.strip()

    def _initialize_repository(self, root: Path) -> None:
        subprocess.run(("git", "init", "-q", str(root)), check=True)
        self._git(root, "config", "user.name", "OneFLOW Tests")
        self._git(root, "config", "user.email", "oneflow-tests@example.invalid")

    def test_missing_or_unrelated_base_falls_back_to_full_suite(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self._initialize_repository(root)
            (root / "base.txt").write_text("base\n", encoding="utf-8")
            self._git(root, "add", "base.txt")
            self._git(root, "commit", "-q", "-m", "base")
            base = self._git(root, "rev-parse", "HEAD")

            # The old push SHA exists, but HEAD is now on an orphan history.
            subprocess.run(("git", "checkout", "--orphan", "unrelated"), cwd=root,
                           check=True, capture_output=True)
            for child in root.iterdir():
                if child.name != ".git" and child.is_file():
                    child.unlink()
            (root / "other.txt").write_text("other\n", encoding="utf-8")
            self._git(root, "add", "other.txt")
            self._git(root, "commit", "-q", "-m", "unrelated")

            changed = _changed_files_from_base(root, base)
            self.assertEqual(changed, ("__change_gate_base_unavailable__",))
            selected = select_test_commands(changed, self.registry)
            self.assertEqual(tuple(label for label, _ in selected),
                             tuple(label for label, _ in self.registry))

            missing = _changed_files_from_base(root, "deadbeef" * 5)
            self.assertEqual(missing, ("__change_gate_base_unavailable__",))

    def test_valid_base_returns_only_changed_paths(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self._initialize_repository(root)
            (root / "tracked.txt").write_text("before\n", encoding="utf-8")
            self._git(root, "add", "tracked.txt")
            self._git(root, "commit", "-q", "-m", "base")
            base = self._git(root, "rev-parse", "HEAD")
            (root / "tracked.txt").write_text("after\n", encoding="utf-8")
            self._git(root, "commit", "-qam", "change")
            self.assertEqual(_changed_files_from_base(root, base), ("tracked.txt",))

    def test_port_boundary_topology_test_is_registered_and_selected(self):
        module = "grid.tests.python.stl_import.test_port_boundary_topology"
        self.assertTrue(any(
            len(arguments) >= 3 and arguments[:2] == ("-m", "unittest")
            and arguments[2] == module
            for _, arguments in _PYTHON_UNIT_TESTS
        ))
        selected = select_test_commands(("grid/stl_import/port_topology.py",))
        self.assertIn(module, tuple(
            arguments[2] for _, arguments in selected
            if len(arguments) >= 3 and arguments[:2] == ("-m", "unittest")
        ))

    def test_crawford_y_junction_native_cpp_test_is_registered_and_selected(self):
        module = "grid.tests.python.stl_to_gmsh.test_y_junction_cpp_native"
        self.assertTrue(any(
            len(arguments) >= 3 and arguments[:2] == ("-m", "unittest")
            and arguments[2] == module
            for _, arguments in _PYTHON_UNIT_TESTS
        ))
        selected = select_test_commands(("grid/tests/python/stl_to_gmsh/test_y_junction_cpp_native.py",))
        self.assertIn(module, tuple(
            arguments[2] for _, arguments in selected
            if len(arguments) >= 3 and arguments[:2] == ("-m", "unittest")
        ))

    def test_stl_to_gmsh_selects_mesh_and_surface_dependents(self):
        selected = select_test_commands(("grid/stl_to_gmsh/converter.py",), self.registry)
        self.assertEqual(
            tuple(label for label, _ in selected),
            ("mesh geometry", "surface import", "GUI mesh"),
        )

    def test_verification_changes_select_verification_modules(self):
        selected = select_test_commands(("tools/verification/preflight.py",), self.registry)
        self.assertEqual(tuple(label for label, _ in selected), ("verification", "verification discovery"))

    def test_test_runner_registry_change_selects_registry_contract_tests(self):
        selected = select_test_commands(("tools/oneflow_gui/test_runner.py",), self.registry)
        self.assertEqual(
            tuple(label for label, _ in selected),
            ("verification",),
        )

    def test_gui_changes_select_gui_modules(self):
        selected = select_test_commands(("tools/oneflow_gui/home_window.py",), self.registry)
        self.assertEqual(tuple(label for label, _ in selected), ("GUI mesh", "GUI unrelated"))

    def test_changed_gui_test_file_selects_only_itself(self):
        selected = select_test_commands(
            ("tools/oneflow_gui/test_mesh_validation.py",), self.registry
        )
        self.assertEqual(tuple(label for label, _ in selected), ("GUI mesh",))

    def test_unknown_code_area_falls_back_to_full_registry(self):
        selected = select_test_commands(("codes/solver/new_solver.cpp",), self.registry)
        self.assertEqual(tuple(label for label, _ in selected),
                         tuple(label for label, _ in self.registry))

    def test_docs_only_changes_select_no_python_tests(self):
        self.assertEqual(select_test_commands(("docs/README.md",), self.registry), ())

    def test_empty_change_set_selects_no_tests(self):
        self.assertEqual(select_test_commands((), self.registry), ())

    def test_mixed_known_and_unknown_changes_fall_back_to_full_suite(self):
        selected = select_test_commands(
            ("tools/verification/preflight.py", "new_component/runtime.cpp"),
            self.registry,
        )
        self.assertEqual(tuple(label for label, _ in selected),
                         tuple(label for label, _ in self.registry))


if __name__ == "__main__":
    unittest.main()
