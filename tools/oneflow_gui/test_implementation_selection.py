"""Tests for deterministic Case implementation resolution."""
from __future__ import annotations

import unittest
from pathlib import Path

from tools.oneflow_gui.implementation_selection import resolve_case_implementation
from tools.oneflow_gui.models import CaseImplementation


class CaseImplementationSelectionTest(unittest.TestCase):
    def test_native_cpp_cli_implementation_does_not_require_python_script(self):
        selection = resolve_case_implementation(
            "generic_planar_cut",
            [{
                "id": "cpp",
                "kind": "cpp",
                "runner": "native_cli",
                "command": "circular-tee-generic-planar-cut-volume",
            }],
            "cpp",
        )
        self.assertEqual(selection.implementation_id, "cpp")
        self.assertEqual(selection.implementation["kind"], "cpp")
        self.assertEqual(selection.implementation["runner"], "native_cli")
        self.assertEqual(
            selection.implementation["command"],
            "circular-tee-generic-planar-cut-volume",
        )


    def test_native_cli_runner_preserves_declared_hybrid_kind(self):
        selection = resolve_case_implementation(
            "embedded_python_cli",
            [{
                "id": "hybrid_cli",
                "kind": "hybrid",
                "runner": "native_cli",
                "command": "mesh-volume",
            }],
            "hybrid_cli",
        )
        self.assertEqual(selection.implementation["kind"], "hybrid")
        self.assertEqual(selection.implementation["runner"], "native_cli")

    def test_single_implementation_is_selected_automatically(self) -> None:
        implementation = CaseImplementation("python_reference", "python", Path("run.py"))
        selected = resolve_case_implementation("single", (implementation,))
        self.assertEqual(selected.implementation_id, "python_reference")
        self.assertIs(selected.implementation, implementation)
        self.assertFalse(selected.explicit)

    def test_multiple_implementations_require_explicit_id_even_with_legacy_default(self) -> None:
        implementations = (
            {"id": "python_reference", "kind": "python", "script": "run.py", "default": True},
            {"id": "native_cpp_geometry", "kind": "cpp", "script": "run_cpp.py"},
        )
        with self.assertRaisesRegex(ValueError, "select one explicitly"):
            resolve_case_implementation("multi", implementations)

    def test_explicit_implementation_is_preserved(self) -> None:
        implementations = (
            {"id": "python_reference", "kind": "python", "script": "run.py"},
            {"id": "native_cpp_geometry", "kind": "cpp", "script": "run_cpp.py"},
        )
        selected = resolve_case_implementation("multi", implementations, "native_cpp_geometry")
        self.assertEqual(selected.implementation_id, "native_cpp_geometry")
        self.assertIs(selected.implementation, implementations[1])
        self.assertTrue(selected.explicit)

    def test_unknown_or_unavailable_implementation_is_rejected(self) -> None:
        implementations = (
            {"id": "python_reference", "kind": "python", "script": "run.py"},
            {"id": "native_cpp_geometry", "kind": "cpp", "script": None, "status": "Not Implemented"},
        )
        with self.assertRaisesRegex(ValueError, "no implementation"):
            resolve_case_implementation("multi", implementations, "missing")
        with self.assertRaisesRegex(ValueError, "cannot be executed"):
            resolve_case_implementation("multi", implementations, "native_cpp_geometry")

    def test_workspace_resolution_can_identify_non_executable_variant(self) -> None:
        selected = resolve_case_implementation(
            "workspace", ({"id": "cpp", "status": "Not Implemented"},),
            require_executable=False,
        )
        self.assertEqual(selected.implementation_id, "cpp")

    def test_implementation_id_is_required_when_case_has_no_variants(self) -> None:
        with self.assertRaisesRegex(ValueError, "does not declare"):
            resolve_case_implementation("legacy", (), "python_reference")


if __name__ == "__main__":
    unittest.main()
