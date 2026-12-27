"""Positive and negative tests for the Case implementation audit."""
from __future__ import annotations

import unittest

from tools.verification.case_implementation_audit import (
    _catalog_issues, _selection_source_issues, _function_uses_resolver,
)


class CaseImplementationAuditTest(unittest.TestCase):
    def test_cpp_target_kind_is_independent_of_current_core_language_inventory(self) -> None:
        catalog = {
            "cases": [{
                "id": "stl_to_gmsh_pipe_tee_circular_duct_occ_to_stl",
                "execution": {"implementations": [
                    {
                        "id": "python_reference", "kind": "python",
                        "workspace_component": "python", "work_languages": ["python"],
                    },
                    {
                        "id": "hybrid", "kind": "hybrid",
                        "workspace_component": "hybrid", "work_languages": ["cpp", "python"],
                    },
                    {
                        "id": "native_cpp_geometry", "kind": "cpp",
                        "target_kind": "cpp", "workspace_component": "cpp",
                        "work_languages": ["cpp", "python"],
                    },
                ]},
            }]
        }
        self.assertEqual(_catalog_issues(catalog), [])

    def test_workspace_component_must_follow_target_kind(self) -> None:
        catalog = {
            "cases": [{
                "id": "stl_to_gmsh_pipe_tee_circular_duct_occ_to_stl",
                "execution": {"implementations": [{
                    "id": "native_cpp_geometry",
                    "kind": "cpp",
                    "target_kind": "cpp",
                    "workspace_component": "hybrid",
                    "work_languages": ["cpp", "python"],
                }]},
            }]
        }
        issues = _catalog_issues(catalog)
        self.assertTrue(any("workspace_component='hybrid'" in issue
                            and "expected target workspace 'cpp'" in issue
                            for issue in issues))

    def test_circular_duct_implementations_require_work_languages(self) -> None:
        catalog = {
            "cases": [{
                "id": "stl_to_gmsh_pipe_tee_circular_duct_occ_native",
                "execution": {"implementations": [
                    {"id": "native_cpp_geometry", "kind": "cpp"},
                ]},
            }]
        }
        issues = _catalog_issues(catalog)
        self.assertTrue(any("work_languages is required" in issue for issue in issues))

    def test_multi_implementation_default_is_detected(self) -> None:
        catalog = {
            "cases": [{
                "id": "pipe-bend",
                "execution": {"implementations": [
                    {"id": "python", "default": True}, {"id": "cpp"},
                ]},
            }]
        }
        issues = _catalog_issues(catalog)
        self.assertTrue(any("must not declare default" in issue for issue in issues))

    def test_legacy_execution_default_implementation_is_detected(self) -> None:
        catalog = {
            "cases": [{
                "id": "pipe-bend",
                "execution": {
                    "default_implementation": "python",
                    "implementations": [{"id": "python"}, {"id": "cpp"}],
                },
            }]
        }
        issues = _catalog_issues(catalog)
        self.assertTrue(any("python" in issue and "must not declare default" in issue for issue in issues))

    def test_choices_first_fallback_is_detected(self) -> None:
        issues = _selection_source_issues(
            "selector.py", "def choose(choices):\n    return choices[0]\n"
        )
        self.assertTrue(any("choices[0]" in issue for issue in issues))

    def test_default_implementation_fallback_is_detected(self) -> None:
        source = (
            "def choose(implementation_id, case):\n"
            "    selected = implementation_id or case.default_implementation\n"
            "    return selected\n"
        )
        issues = _selection_source_issues("selector.py", source)
        self.assertTrue(any("default_implementation" in issue for issue in issues))

    def test_implementation_order_indexing_is_detected(self) -> None:
        issues = _selection_source_issues(
            "selector.py", "def choose(implementations):\n    return implementations[0]\n"
        )
        self.assertTrue(any("implementations[0]" in issue for issue in issues))

    def test_missing_implementation_id_forwarding_is_detected(self) -> None:
        from tools.verification.case_implementation_audit import _function_forwards_parameter

        bad = (
            "def run_mesh_validation(implementation_id):\n"
            "    return _resolve_mesh_execution(entry)\n"
        )
        good = (
            "def run_mesh_validation(implementation_id):\n"
            "    return _resolve_mesh_execution(entry, implementation_id)\n"
        )
        self.assertFalse(
            _function_forwards_parameter(
                bad, "run_mesh_validation", "_resolve_mesh_execution",
                "implementation_id", 1,
            )
        )
        self.assertTrue(
            _function_forwards_parameter(
                good, "run_mesh_validation", "_resolve_mesh_execution",
                "implementation_id", 1,
            )
        )

    def test_report_time_catalog_default_reselection_is_detected(self) -> None:
        source = (
            "def write_report(implementation_id, mesh_execution):\n"
            "    value = implementation_id or next((item.get('id') for item in "
            "mesh_execution.get('implementations', []) if item.get('default') is True), None)\n"
        )
        issues = _selection_source_issues("report.py", source)
        self.assertTrue(any("catalog default" in issue for issue in issues))
        self.assertTrue(any("re-select a catalog default" in issue for issue in issues))

    def test_missing_mesh_validation_cli_id_is_detected(self) -> None:
        from tools.verification.case_implementation_audit import _function_passes_cli_option

        bad = "def _start(implementation_id):\n    arguments = []\n    return arguments\n"
        good = (
            "def _start(implementation_id):\n"
            "    arguments = []\n"
            "    arguments.extend(['--implementation-id', implementation_id])\n"
            "    return arguments\n"
        )
        self.assertFalse(
            _function_passes_cli_option(
                bad, "_start", "--implementation-id", "implementation_id"
            )
        )
        self.assertTrue(
            _function_passes_cli_option(
                good, "_start", "--implementation-id", "implementation_id"
            )
        )

    def test_argument_attribute_can_forward_cli_parsed_implementation_id(self) -> None:
        from tools.verification.case_implementation_audit import _function_forwards_parameter

        source = (
            "def main(args):\n"
            "    return run_mesh_validation(args.implementation_id)\n"
        )
        self.assertTrue(
            _function_forwards_parameter(
                source, "main", "run_mesh_validation", "implementation_id", 0
            )
        )

    def test_run_report_must_use_the_resolved_implementation_id(self) -> None:
        from tools.verification.case_implementation_audit import (
            _function_reports_resolved_implementation_id,
        )

        good = (
            "def run_mesh_validation(mesh_execution):\n"
            "    write_run_report({'geometry_implementation_id': "
            "mesh_execution.get('_resolved_implementation_id')})\n"
        )
        bad = (
            "def run_mesh_validation(implementation_id, mesh_execution):\n"
            "    write_run_report({'geometry_implementation_id': implementation_id})\n"
        )
        self.assertTrue(_function_reports_resolved_implementation_id(good))
        self.assertFalse(_function_reports_resolved_implementation_id(bad))

    def test_resolver_must_be_called_inside_the_execution_helper(self) -> None:
        bad = "def build_case_command(case):\n    return case.implementations\n"
        good = (
            "def build_case_command(case, implementation_id=None):\n"
            "    return resolve_case_implementation(case.case_id, case.implementations, implementation_id)\n"
        )
        self.assertFalse(_function_uses_resolver(bad, "build_case_command"))
        self.assertTrue(_function_uses_resolver(good, "build_case_command"))


    def test_crawford_y_junction_core_languages_match_implementation_kind(self) -> None:
        implementations = [
            {"id": "python_reference", "kind": "python", "work_languages": ["python"]},
            {"id": "hybrid", "kind": "hybrid", "work_languages": ["python", "cpp"]},
            {"id": "native_cpp_geometry", "kind": "cpp", "work_languages": ["cpp"]},
        ]
        catalog = {
            "cases": [{
                "id": "stl_to_gmsh_pipe_y_junction_crawford_2005_occ_native",
                "benchmark_family": "pipe_y_junction",
                "geometry_variant": "crawford_2005_60_degree",
                "execution": {"implementations": implementations},
            }]
        }
        self.assertEqual(_catalog_issues(catalog), [])

        catalog["cases"][0]["execution"]["implementations"][1]["work_languages"] = ["python"]
        issues = _catalog_issues(catalog)
        self.assertTrue(any(
            "hybrid CORE must declare exactly ['cpp', 'python']" in issue
            for issue in issues
        ))

    def test_crawford_y_junction_all_routes_require_core_language_inventory(self) -> None:
        routes = ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut")
        catalog = {
            "cases": [{
                "id": f"stl_to_gmsh_pipe_y_junction_crawford_2005_{route}",
                "benchmark_family": "pipe_y_junction",
                "geometry_variant": "crawford_2005_60_degree",
                "execution": {"implementations": [
                    {"id": "python_reference", "kind": "python", "work_languages": ["python"]},
                    {"id": "hybrid", "kind": "hybrid", "work_languages": ["python", "cpp"]},
                    {"id": "native_cpp_geometry", "kind": "cpp", "work_languages": ["cpp"]},
                ]},
            } for route in routes]
        }
        self.assertEqual(_catalog_issues(catalog), [])

        del catalog["cases"][2]["execution"]["implementations"][2]["work_languages"]
        issues = _catalog_issues(catalog)
        self.assertTrue(any(
            "stl_to_gmsh_pipe_y_junction_crawford_2005_manual_stl/native_cpp_geometry" in issue
            and "work_languages is required" in issue
            for issue in issues
        ))

if __name__ == "__main__":
    unittest.main()
