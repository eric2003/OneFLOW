from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from tools.implementation_status import (
    format_implementation_label,
    implementation_is_executable,
    implementation_status_issues,
)
from tools.verification.case_status_audit import audit_case_status_contract
from tools.verification.preflight import (
    _changed_files,
    _cpp_test_target_diagnostic,
    _stale_cpp_evidence_diagnostic,
    find_cpp_test_candidates,
    find_python_test_candidates,
    format_report,
    _geometry_audit_diagnostics,
)


class ChangePreflightTest(unittest.TestCase):
    def test_implemented_and_not_verified_are_independent_valid_states(self):
        record = {
            "id": "python",
            "implementation_status": "Implemented",
            "verification_status": "Not Verified",
            "verification_reason": "Runtime acceptance is pending.",
            "script": "run_case.py",
        }
        self.assertEqual(implementation_status_issues(record), ())
        self.assertTrue(implementation_is_executable(record))
        self.assertEqual(format_implementation_label("Python", record), "Python (Not Verified)")

    def test_verified_requires_evidence_and_unimplemented_cannot_be_verified(self):
        missing_evidence = {
            "implementation_status": "Implemented",
            "verification_status": "Verified",
        }
        self.assertTrue(any("requires verification_evidence" in issue
                            for issue in implementation_status_issues(missing_evidence)))
        invalid_pair = {
            "implementation_status": "Not Implemented",
            "verification_status": "Verified",
            "verification_evidence": ["ci://run/1"],
            "reason": "Not implemented.",
        }
        self.assertTrue(any("requires verification_status 'Not Applicable'" in issue
                            for issue in implementation_status_issues(invalid_pair)))

    def test_legacy_combined_status_is_rejected(self):
        record = {
            "status": "Not Verified",
            "implementation_status": "Implemented",
            "verification_status": "Not Verified",
            "verification_reason": "Pending.",
        }
        self.assertTrue(any("legacy combined 'status'" in issue
                            for issue in implementation_status_issues(record)))

    def test_status_audit_requires_catalog_driven_gui_and_test(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "grid").mkdir()
            (root / "tools" / "oneflow_gui").mkdir(parents=True)
            (root / "grid" / "case_catalog.json").write_text(
                __import__("json").dumps({
                    "schema": "oneflow.case-catalog", "version": 1,
                    "cases": [{
                        "id": "fixture", "directory": "grid/fixture",
                        "execution": {"kind": "python", "implementations": [{
                            "id": "python", "kind": "python",
                            "script": "grid/fixture/run_case.py",
                            "implementation_status": "Implemented",
                            "verification_status": "Not Verified",
                            "verification_reason": "Pending acceptance.",
                        }]},
                    }],
                }), encoding="utf-8",
            )
            (root / "tools" / "oneflow_gui" / "mesh_validation.py").write_text(
                "def mesh_case_implementation_options(record):\n"
                "    return format_implementation_label('Python', record)\n",
                encoding="utf-8",
            )
            (root / "tools" / "oneflow_gui" / "test_mesh_validation.py").write_text(
                "def test_crawford_routes_are_registered_for_all_languages_in_route_order():\n"
                "    assert record['implementation_status'] == 'Implemented'\n"
                "    assert record['verification_status'] == 'Not Verified'\n"
                "    return format_implementation_label('Python', record)\n",
                encoding="utf-8",
            )
            (root / "tools" / "oneflow_gui" / "test_case_repository.py").write_text(
                "def test_multi_implementation_case_loads_without_case_level_script():\n"
                "    assert record['implementation_status'] == 'Implemented'\n"
                "    assert record['verification_status'] == 'Not Assessed'\n",
                encoding="utf-8",
            )
            (root / "grid" / "tests" / "python" / "stl_to_gmsh").mkdir(parents=True, exist_ok=True)
            (root / "grid" / "tests" / "python" / "stl_to_gmsh" / "test_y_junction_occ_to_stl.py").write_text(
                "def test_python_option_is_selectable_and_catalog_marks_it_implemented():\\n"
                "    assert record['implementation_status'] == 'Implemented'\\n"
                "    assert record['verification_status'] == 'Not Verified'\\n"
                "    return format_implementation_label('Python', record)\\n",
                encoding="utf-8",
            )
            self.assertEqual(audit_case_status_contract(root), ())
            catalog_path = root / "grid" / "case_catalog.json"
            data = __import__("json").loads(catalog_path.read_text(encoding="utf-8"))
            data["cases"][0]["execution"]["implementations"][0]["status"] = "Not Verified"
            catalog_path.write_text(__import__("json").dumps(data), encoding="utf-8")
            self.assertTrue(any("legacy combined 'status'" in issue
                                for issue in audit_case_status_contract(root)))

    def test_status_audit_rejects_route_id_status_mapping(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "grid").mkdir()
            (root / "tools" / "oneflow_gui").mkdir(parents=True)
            (root / "grid" / "case_catalog.json").write_text(
                __import__("json").dumps({
                    "schema": "oneflow.case-catalog", "version": 1,
                    "cases": [{
                        "id": "fixture", "directory": "grid/fixture",
                        "execution": {"kind": "python", "implementations": [{
                            "id": "python", "kind": "python",
                            "script": "grid/fixture/run_case.py",
                            "implementation_status": "Implemented",
                            "verification_status": "Not Verified",
                            "verification_reason": "Pending acceptance.",
                        }]},
                    }],
                }), encoding="utf-8",
            )
            (root / "tools" / "oneflow_gui" / "mesh_validation.py").write_text(
                "def mesh_case_implementation_options(record):\n"
                "    return format_implementation_label('Python', record)\n",
                encoding="utf-8",
            )
            (root / "tools" / "oneflow_gui" / "test_mesh_validation.py").write_text(
                "def test_crawford_routes_are_registered_for_all_languages_in_route_order():\n"
                "    if case_id in (route_ids[1], route_ids[2]):\n"
                "        assert 'Not Verified'\n"
                "    assert record['implementation_status'] == 'Implemented'\n"
                "    assert record['verification_status'] == 'Not Verified'\n"
                "    return format_implementation_label('Python', record)\n",
                encoding="utf-8",
            )
            (root / "tools" / "oneflow_gui" / "test_case_repository.py").write_text(
                "def test_multi_implementation_case_loads_without_case_level_script():\n"
                "    assert record['implementation_status'] == 'Implemented'\n"
                "    assert record['verification_status'] == 'Not Assessed'\n",
                encoding="utf-8",
            )
            (root / "grid" / "tests" / "python" / "stl_to_gmsh").mkdir(parents=True, exist_ok=True)
            (root / "grid" / "tests" / "python" / "stl_to_gmsh" / "test_y_junction_occ_to_stl.py").write_text(
                "def test_python_option_is_selectable_and_catalog_marks_it_implemented():\\n"
                "    assert record['implementation_status'] == 'Implemented'\\n"
                "    assert record['verification_status'] == 'Not Verified'\\n"
                "    return format_implementation_label('Python', record)\\n",
                encoding="utf-8",
            )
            issues = audit_case_status_contract(root)
            self.assertTrue(any("route-ID-to-status mapping" in issue for issue in issues))

    def test_report_lists_each_consistency_failure(self):
        report = format_report(
            ("missing contract source", "unregistered Python test"),
            ("tools/verification/preflight.py",),
        )
        self.assertIn("Changed files: 1", report)
        self.assertIn("FAIL: 2 issue(s)", report)
        self.assertIn("missing contract source", report)
        self.assertIn("unregistered Python test", report)

    def test_report_has_explicit_pass_state(self):
        self.assertIn("PASS:", format_report(()))

    def test_report_keeps_warnings_non_blocking(self):
        report = format_report((), warnings=("implementation is explicitly unavailable",))
        self.assertIn("WARN: 1 item(s)", report)
        self.assertIn("PASS:", report)
        self.assertNotIn("FAIL:", report)

    def test_geometry_audit_distinguishes_contract_errors_from_declared_gaps(self):
        errors, warnings = _geometry_audit_diagnostics({
            "summary": {"status": "INCOMPLETE"},
            "structural_issues": ["runner path is missing"],
            "formal_omissions": [{"case_id": "new_case", "kind": "hybrid"}],
            "build_registration_gaps": [],
            "unregistered_geometry_directories": [],
            "unimplemented": [{
                "case_id": "legacy_case",
                "implementation_id": "cpp",
                "reason": "migration is deferred",
            }],
        })
        self.assertEqual(len(errors), 2)
        self.assertTrue(any("runner path is missing" in item for item in errors))
        self.assertTrue(any("missing declaration" in item for item in errors))
        self.assertEqual(len(warnings), 1)
        self.assertIn("migration is deferred", warnings[0])

    def test_changed_file_discovery_includes_untracked_files(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            import subprocess
            subprocess.run(("git", "init", "-q"), cwd=root, check=True)
            subprocess.run(("git", "config", "user.email", "preflight@example.invalid"), cwd=root, check=True)
            subprocess.run(("git", "config", "user.name", "Preflight Test"), cwd=root, check=True)
            (root / "tracked.txt").write_text("base", encoding="utf-8")
            subprocess.run(("git", "add", "tracked.txt"), cwd=root, check=True)
            subprocess.run(("git", "commit", "-qm", "initial"), cwd=root, check=True)
            (root / "new.txt").write_text("new", encoding="utf-8")
            self.assertEqual(_changed_files(root), ("new.txt",))



    def test_stale_python_test_path_finds_exact_declaration_after_move(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            moved = root / "grid" / "tests" / "python" / "test_moved.py"
            moved.parent.mkdir(parents=True)
            moved.write_text(
                "class Stl2DGmshTest(unittest.TestCase):\n"
                "    def test_outer_domain_allows_shared_physical_group_for_multiple_sides(self):\n"
                "        pass\n",
                encoding="utf-8",
            )
            (root / "build").mkdir()
            (root / "build" / "ignored.py").write_text(
                "class Stl2DGmshTest:\n"
                "    def test_outer_domain_allows_shared_physical_group_for_multiple_sides(self): pass\n",
                encoding="utf-8",
            )
            self.assertEqual(
                find_python_test_candidates(
                    root,
                    "Stl2DGmshTest.test_outer_domain_allows_shared_physical_group_for_multiple_sides",
                ),
                ("grid/tests/python/test_moved.py",),
            )


    def test_stale_google_test_path_finds_declaration_after_move(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            moved = root / "tests" / "geometry" / "StlMeshIOTest.cpp"
            moved.parent.mkdir(parents=True)
            moved.write_text(
                "// TEST(OldSuite, MovedCase)\n"
                "TEST_F(StlMeshIOTest, PreservesBoundaryIdentity) { }\n"
                "const char* example = \"TEST(StlMeshIOTest, PreservesBoundaryIdentity)\";\n",
                encoding="utf-8",
            )
            build = root / "build"
            build.mkdir()
            (build / "generated.cpp").write_text(
                "TEST_F(StlMeshIOTest, PreservesBoundaryIdentity) { }\n",
                encoding="utf-8",
            )
            self.assertEqual(
                find_cpp_test_candidates(
                    root, "StlMeshIOTest.PreservesBoundaryIdentity"
                ),
                ("tests/geometry/StlMeshIOTest.cpp",),
            )
            diagnostic = _stale_cpp_evidence_diagnostic(
                root,
                "StlMeshIOTest.PreservesBoundaryIdentity",
                "missing repository file: tests/old/StlMeshIOTest.cpp",
            )
            self.assertIn(
                "matching GoogleTest declaration found at "
                "tests/geometry/StlMeshIOTest.cpp",
                diagnostic,
            )

    def test_google_test_target_without_ctest_discovery_is_reported(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            tests = root / "tests" / "geometry"
            tests.mkdir(parents=True)
            (tests / "StlMeshIOTest.cpp").write_text("TEST(StlMeshIOTest, ReadsSurface) {}", encoding="utf-8")
            (tests / "CMakeLists.txt").write_text("add_executable(StlMeshIOTest StlMeshIOTest.cpp)", encoding="utf-8")
            diagnostic = _cpp_test_target_diagnostic(root, "tests/geometry/StlMeshIOTest.cpp")
            self.assertIn("StlMeshIOTest", diagnostic)
            self.assertIn("gtest_discover_tests", diagnostic)

    def test_google_test_target_with_discovery_is_consistent(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            tests = root / "tests" / "geometry"
            tests.mkdir(parents=True)
            (tests / "StlMeshIOTest.cpp").write_text("TEST(StlMeshIOTest, ReadsSurface) {}", encoding="utf-8")
            (tests / "CMakeLists.txt").write_text(
                "add_executable(StlMeshIOTest StlMeshIOTest.cpp) "
                "gtest_discover_tests(StlMeshIOTest DISCOVERY_MODE PRE_TEST)",
                encoding="utf-8",
            )
            self.assertEqual(_cpp_test_target_diagnostic(root, "tests/geometry/StlMeshIOTest.cpp"), "")

    def test_stale_google_test_path_reports_ambiguous_candidates(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for folder in ("one", "two"):
                path = root / folder / "test_case.cc"
                path.parent.mkdir(parents=True)
                path.write_text(
                    "TEST(MovedSuite, MovedCase) { }\n", encoding="utf-8"
                )
            self.assertEqual(
                find_cpp_test_candidates(root, "MovedSuite.MovedCase"),
                ("one/test_case.cc", "two/test_case.cc"),
            )

    def test_stale_python_test_path_reports_all_ambiguous_candidates(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            identity = "MovedTest.test_identity"
            for folder in ("one", "two"):
                path = root / folder / "test_case.py"
                path.parent.mkdir(parents=True)
                path.write_text(
                    "class MovedTest:\n"
                    "    def test_identity(self): pass\n",
                    encoding="utf-8",
                )
            self.assertEqual(
                find_python_test_candidates(root, identity),
                ("one/test_case.py", "two/test_case.py"),
            )


if __name__ == "__main__":
    unittest.main()
