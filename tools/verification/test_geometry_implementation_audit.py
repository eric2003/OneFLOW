from __future__ import annotations
import json
import tempfile
import unittest
from pathlib import Path
from tools.verification.geometry_implementation_audit import audit_geometry_implementations

class GeometryImplementationAuditTest(unittest.TestCase):
    def _repository(self) -> Path:
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        root = Path(temporary.name)
        (root / "grid").mkdir()
        for directory in ("codes/geometry/core/include", "codes/geometry/core/src",
                          "codes/geometry/gmsh/include", "codes/geometry/gmsh/src",
                          "codes/geometry/stl/include", "codes/geometry/stl/src",
                          "codes/geometry/constructors/include", "codes/geometry/constructors/src",
                          "tools/geometry_cli",
                          "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/python",
                          "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/cpp"):
            (root / directory).mkdir(parents=True, exist_ok=True)
        for relative in (
            "codes/geometry/core/include/GridTypes.h", "codes/geometry/core/src/GridTypes.cpp",
            "codes/geometry/gmsh/include/GmshMeshReader.h", "codes/geometry/gmsh/src/GmshMeshReader.cpp",
            "codes/geometry/gmsh/include/NativeVolumeMeshPipeline.h", "codes/geometry/gmsh/src/NativeVolumeMeshPipeline.cpp",
            "codes/geometry/stl/include/StlSurfaceSweep.h", "codes/geometry/stl/src/StlSurfaceSweep.cpp",
            "codes/geometry/stl/include/StlSurfaceCut.h", "codes/geometry/stl/src/StlSurfaceCut.cpp",
            "codes/geometry/constructors/include/PipeGeometryConstructors.h",
            "codes/geometry/constructors/src/PipeGeometryConstructors.cpp",
            "codes/geometry/constructors/include/RectangularDuctGeometryConstructors.h",
            "codes/geometry/constructors/src/RectangularDuctGeometryConstructors.cpp",
            "tools/geometry_cli/RectangularDuctGeometryCLI.h",
            "tools/geometry_cli/RectangularDuctGeometryCLI.cpp"):
            (root / relative).write_text("// fixture\n", encoding="utf-8")
        (root / "codes/geometry/stl/include/GeometryHash.h").write_text(
            "ComputeSha256()\n", encoding="utf-8")
        (root / "codes/geometry/stl/src/GeometryHash.cpp").write_text(
            "ComputeSha256()\n", encoding="utf-8")
        (root / "codes/geometry/constructors/include/PipeGeometryConstructors.h").write_text(
            "BuildPipeBendSurface() BuildSBendCenterline() BuildSBendSurface() BuildCircularPipeSurface()\n",
            encoding="utf-8")
        (root / "codes/geometry/constructors/src/PipeGeometryConstructors.cpp").write_text(
            "BuildPipeBendSurface() BuildSBendCenterline() BuildSBendSurface() BuildCircularPipeSurface()\n",
            encoding="utf-8")
        (root / "codes/geometry/constructors/include/RectangularDuctGeometryConstructors.h").write_text(
            "BuildRectangularDuctSurface()\n", encoding="utf-8")
        (root / "codes/geometry/constructors/src/RectangularDuctGeometryConstructors.cpp").write_text(
            "BuildRectangularDuctSurface()\n", encoding="utf-8")
        (root / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").write_text(
            "BuildPipeBendSurface BuildSBendCenterline BuildSBendSurface "
            "BuildCircularPipeSurface occ-geo\n", encoding="utf-8")
        (root / "tools/geometry_cli/RectangularDuctGeometryCLI.cpp").write_text(
            "BuildRectangularDuctSurface\n", encoding="utf-8")
        (root / "codes/CMakeLists.txt").write_text(
            "GeometryHash.cpp RectangularDuctGeometryConstructors.cpp "
            "RectangularDuctGeometryCLI.cpp OneFLOW_Geometry_CLI.cpp StlSurfaceSweep.cpp StlSurfaceCut.cpp PipeGeometryConstructors.cpp\n"
            "add_library ( OneFLOW_Geometry\nadd_executable ( OneFLOW_Geometry_CLI\n"
            "target_link_libraries ( OneFLOW_Geometry_CLI PRIVATE OneFLOW_Geometry )\n", encoding="utf-8")
        py = "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/python/run_case.py"
        cpp = "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/cpp/run_case.py"
        (root / py).write_text("def main(): return 0\n", encoding="utf-8")
        (root / cpp).write_text("import subprocess\nsubprocess.run(['OneFLOW_Geometry_CLI', 's-bend'])\n", encoding="utf-8")
        catalog = {"cases": [{
            "id": "fixture_geometry",
            "directory": "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra",
            "required_implementation_kinds": ["python", "cpp"],
            "execution": {"implementations": [
                {"id": "python", "kind": "python", "script": py},
                {"id": "cpp", "kind": "cpp", "script": cpp},
            ]},
        }]}
        (root / "grid/case_catalog.json").write_text(json.dumps(catalog), encoding="utf-8")
        return root

    def test_complete_python_cpp_case_and_native_registration_pass(self):
        report = audit_geometry_implementations(self._repository())
        self.assertEqual(report["summary"]["status"], "PASS", report["structural_issues"])
        self.assertEqual(report["summary"]["formal_missing_declarations"], 0)
        self.assertEqual(report["summary"]["explicitly_unimplemented"], 0)
        self.assertEqual(report["native_kernel"]["status"], "CONNECTED")
        self.assertIn(
            "BuildRectangularDuctSurface",
            report["native_kernel"]["public_geometry_builders"],
        )

    def test_in_progress_cpp_migration_uses_only_exact_exemption(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        case = catalog["cases"][0]
        case["required_implementation_kinds"] = ["python", "cpp"]
        cpp = case["execution"]["implementations"][1]
        cpp.update({
            "kind": "hybrid",
            "workspace_component": "cpp",
            "target_kind": "cpp",
            "migration": {"status": "in_progress"},
            "work_languages": ["cpp", "python"],
        })
        path.write_text(json.dumps(catalog), encoding="utf-8")
        policy = {
            "schema": "oneflow.geometry-legacy-allowlist",
            "version": 1,
            "baseline_ref": None,
            "baseline_case_ids": [],
            "baseline_implementations": [],
            "entries": [],
            "cpp_migration_exemptions": [{
                "case_id": "fixture_geometry",
                "implementation_id": "cpp",
                "current_kind": "hybrid",
                "target_kind": "cpp",
                "reason": "Fixture migration.",
            }],
        }
        policy_path = root / "tools/verification/geometry_legacy_allowlist.json"
        policy_path.parent.mkdir(parents=True, exist_ok=True)
        policy_path.write_text(json.dumps(policy), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertEqual(report["summary"]["formal_missing_declarations"], 0)
        self.assertEqual(report["summary"]["status"], "PASS", report["structural_issues"])
        implementation = next(
            item for item in report["cases"][0]["implementations"]
            if item["id"] == "cpp"
        )
        self.assertEqual(implementation["kind"], "hybrid")
        self.assertEqual(implementation["target_kind"], "cpp")
        self.assertEqual(implementation["migration_status"], "in_progress")

    def test_cpp_target_workspace_is_selected_even_while_current_kind_is_hybrid(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        implementation = catalog["cases"][0]["execution"]["implementations"][1]
        implementation.update({
            "kind": "hybrid",
            "workspace_component": "cpp",
            "target_kind": "cpp",
            "migration": {"status": "in_progress"},
            "work_languages": ["cpp", "python"],
        })
        path.write_text(json.dumps(catalog), encoding="utf-8")
        policy = {
            "schema": "oneflow.geometry-legacy-allowlist",
            "version": 1,
            "baseline_ref": None,
            "baseline_case_ids": [],
            "baseline_implementations": [],
            "entries": [],
            "cpp_migration_exemptions": [{
                "case_id": "fixture_geometry",
                "implementation_id": "cpp",
                "current_kind": "hybrid",
                "target_kind": "cpp",
                "reason": "Fixture migration.",
            }],
        }
        policy_path = root / "tools/verification/geometry_legacy_allowlist.json"
        policy_path.parent.mkdir(parents=True, exist_ok=True)
        policy_path.write_text(json.dumps(policy), encoding="utf-8")

        report = audit_geometry_implementations(root)
        self.assertEqual(report["summary"]["status"], "PASS", report["structural_issues"])
        implementation_result = next(
            item for item in report["cases"][0]["implementations"]
            if item["id"] == "cpp"
        )
        self.assertEqual(implementation_result["kind"], "hybrid")
        self.assertEqual(implementation_result["target_kind"], "cpp")
        self.assertEqual(implementation_result["layout"], "LOCAL")

    def test_cpp_target_runner_in_hybrid_directory_is_rejected(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        implementation = catalog["cases"][0]["execution"]["implementations"][1]
        hybrid_runner = (
            "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/hybrid/run_case.py"
        )
        hybrid_path = root / hybrid_runner
        hybrid_path.parent.mkdir(parents=True, exist_ok=True)
        hybrid_path.write_text(
            "import subprocess\nsubprocess.run(['OneFLOW_Geometry_CLI', 's-bend'])\n",
            encoding="utf-8",
        )
        implementation.update({
            "kind": "hybrid",
            "workspace_component": "cpp",
            "target_kind": "cpp",
            "migration": {"status": "in_progress"},
            "work_languages": ["cpp", "python"],
            "script": hybrid_runner,
        })
        path.write_text(json.dumps(catalog), encoding="utf-8")
        policy = {
            "schema": "oneflow.geometry-legacy-allowlist",
            "version": 1,
            "baseline_ref": None,
            "baseline_case_ids": [],
            "baseline_implementations": [],
            "entries": [],
            "cpp_migration_exemptions": [{
                "case_id": "fixture_geometry",
                "implementation_id": "cpp",
                "current_kind": "hybrid",
                "target_kind": "cpp",
                "reason": "Fixture migration.",
            }],
        }
        policy_path = root / "tools/verification/geometry_legacy_allowlist.json"
        policy_path.parent.mkdir(parents=True, exist_ok=True)
        policy_path.write_text(json.dumps(policy), encoding="utf-8")

        report = audit_geometry_implementations(root)
        self.assertTrue(
            any(
                "runner does not match runner_directory" in issue
                for issue in report["structural_issues"]
            ),
            report["structural_issues"],
        )

    def test_workspace_component_must_match_declared_target(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        implementation = catalog["cases"][0]["execution"]["implementations"][1]
        implementation.update({
            "target_kind": "cpp",
            "workspace_component": "hybrid",
        })
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertTrue(
            any("workspace_component 'hybrid' must match intended target 'cpp'" in issue
                for issue in report["structural_issues"]),
            report["structural_issues"],
        )

    def test_declared_target_requires_an_explicit_workspace_component(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        implementation = catalog["cases"][0]["execution"]["implementations"][1]
        implementation["target_kind"] = "cpp"
        implementation.pop("workspace_component", None)
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertTrue(
            any("workspace_component is required for target_kind 'cpp'" in issue
                for issue in report["structural_issues"]),
            report["structural_issues"],
        )

    def test_cpp_work_language_completes_migration_without_status_flag(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        cpp = catalog["cases"][0]["execution"]["implementations"][1]
        cpp.update({
            "kind": "hybrid",
            "target_kind": "cpp",
            "workspace_component": "cpp",
            "migration": {"status": "in_progress"},
            "work_languages": ["cpp"],
        })
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertEqual(report["summary"]["status"], "PASS", report["structural_issues"])
        implementation = next(
            item for item in report["cases"][0]["implementations"]
            if item["id"] == "cpp"
        )
        self.assertEqual(implementation["kind"], "cpp")
        self.assertEqual(implementation["target_kind"], "cpp")

    def test_native_cpp_cli_is_registered_without_a_python_runner(self):
        root = self._repository()
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["implementations"].append({
            "id": "native_cli",
            "kind": "native_cpp_cli",
            "command": "s-bend",
        })
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        cli = root / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp"
        cli.write_text(
            cli.read_text(encoding="utf-8") + 'if (command == "s-bend") return run_s_bend();\n',
            encoding="utf-8",
        )
        report = audit_geometry_implementations(root)
        self.assertEqual(report["summary"]["status"], "PASS", report["structural_issues"])
        self.assertEqual(report["structural_issues"], [])

    def test_cpp_implementation_can_use_native_cli_without_python_runner(self):
        root = self._repository()
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["implementations"].append({
            "id": "native_cpp_geometry",
            "kind": "cpp",
            "runner": "native_cli",
            "command": "s-bend",
        })
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        cli = root / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp"
        cli.write_text(
            cli.read_text(encoding="utf-8") + 'if (command == "s-bend") return run_s_bend();\n',
            encoding="utf-8",
        )
        report = audit_geometry_implementations(root)
        self.assertEqual(report["summary"]["status"], "PASS", report["structural_issues"])
        native = next(
            item for item in report["cases"][0]["implementations"]
            if item["id"] == "native_cpp_geometry"
        )
        self.assertEqual(native["kind"], "cpp")
        self.assertEqual(native["runner"], "native_cli")
        self.assertEqual(native["layout"], "NATIVE_CLI")
        self.assertEqual(native["native_dispatch"], "CONNECTED")

    def test_hybrid_implementation_can_use_native_cli_runner(self):
        root = self._repository()
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["implementations"].append({
            "id": "hybrid_cli",
            "kind": "hybrid",
            "runner": "native_cli",
            "command": "s-bend",
        })
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        cli = root / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp"
        cli.write_text(
            cli.read_text(encoding="utf-8") + 'if (command == "s-bend") return run_s_bend();\n',
            encoding="utf-8",
        )
        report = audit_geometry_implementations(root)
        self.assertEqual(report["summary"]["status"], "PASS", report["structural_issues"])
        implementation = next(
            item for item in report["cases"][0]["implementations"]
            if item["id"] == "hybrid_cli"
        )
        self.assertEqual(implementation["kind"], "hybrid")
        self.assertEqual(implementation["runner"], "native_cli")
        self.assertEqual(implementation["layout"], "NATIVE_CLI")

    def test_missing_cpp_declaration_is_formal_omission(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["implementations"].pop()
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertEqual(report["summary"]["formal_missing_declarations"], 1)
        self.assertEqual(report["summary"]["explicitly_unimplemented"], 0)
        self.assertEqual(report["formal_omissions"][0]["kind"], "cpp")
        self.assertEqual(report["summary"]["status"], "INCOMPLETE")

    def test_language_directories_discover_missing_declaration_without_catalog_policy(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        catalog["cases"][0].pop("required_implementation_kinds")
        catalog["cases"][0]["execution"]["implementations"].pop()
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertEqual(report["formal_omissions"], [
            {"case_id": "fixture_geometry", "kind": "cpp"}
        ])
        self.assertEqual(report["summary"]["status"], "INCOMPLETE")

    def test_explicit_not_implemented_is_separate_from_missing_declaration(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["implementations"][1] = {
            "id": "cpp", "kind": "cpp",
            "implementation_status": "Not Implemented",
            "verification_status": "Not Applicable",
            "reason": "Native route is not implemented yet.",
        }
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertEqual(report["summary"]["formal_missing_declarations"], 0)
        self.assertEqual(report["summary"]["explicitly_unimplemented"], 1)
        self.assertEqual(report["summary"]["status"], "INCOMPLETE")

    def test_declared_shared_runner_is_not_reported_as_unregistered(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        shared = root / "grid/stl_to_gmsh/3d/shared_runner/run_shared_case.py"
        shared.parent.mkdir(parents=True)
        shared.write_text("def main(): return 0\n", encoding="utf-8")
        catalog["cases"][0]["execution"]["implementations"][0]["script"] = (
            "grid/stl_to_gmsh/3d/shared_runner/run_shared_case.py"
        )
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertNotIn(
            "grid/stl_to_gmsh/3d/shared_runner",
            report["unregistered_geometry_directories"],
        )

    def test_execution_shared_runner_scripts_are_registered_explicitly(self):
        root = self._repository()
        shared = root / "grid/stl_to_gmsh/3d/shared_runner/run_shared_case.py"
        shared.parent.mkdir(parents=True)
        shared.write_text("def main(): return 0\n", encoding="utf-8")
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["shared_runner_scripts"] = [
            "grid/stl_to_gmsh/3d/shared_runner/run_shared_case.py"
        ]
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertNotIn(
            "grid/stl_to_gmsh/3d/shared_runner",
            report["unregistered_geometry_directories"],
        )

    def test_nested_runner_is_discovered_without_known_route_or_stage_names(self):
        root = self._repository()
        unregistered = root / "grid/stl_to_gmsh/3d/new_shape/new_generation_method/run_case.py"
        unregistered.parent.mkdir(parents=True)
        unregistered.write_text("def main(): return 0\n", encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertIn(
            "grid/stl_to_gmsh/3d/new_shape/new_generation_method",
            report["unregistered_geometry_directories"],
        )

    def test_case_without_execution_but_language_directory_is_a_formal_omission(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        catalog["cases"][0] = {
            "id": "fixture_cpp_without_execution",
            "directory": "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/cpp",
        }
        (root / "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/cpp/run_case.py").write_text(
            "import subprocess\nsubprocess.run(['OneFLOW_Geometry_CLI'])\n", encoding="utf-8")
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertEqual(report["formal_omissions"], [
            {"case_id": "fixture_cpp_without_execution", "kind": "cpp"}
        ])

    def test_native_solver_case_without_geometry_runner_is_not_a_missing_producer(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        catalog["cases"][0] = {
            "id": "fixture_native_solver_case",
            "directory": "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/cpp",
        }
        (root / "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/cpp/run_case.py").unlink()
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertEqual(report["formal_omissions"], [])
        self.assertEqual(report["summary"]["catalog_records_without_execution"], 1)
        self.assertEqual(
            report["cases"][0]["classification"],
            "NATIVE_ONEFLOW_CASE_NO_GEOMETRY_RUNNER",
        )

    def test_unregistered_geometry_runner_directory_is_discovered(self):
        root = self._repository()
        unregistered = root / "grid/stl_to_gmsh/3d/unregistered/automatic_tetrahedra"
        unregistered.mkdir(parents=True)
        (unregistered / "run_case.py").write_text("def main(): return 0\n", encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertEqual(
            report["unregistered_geometry_directories"],
            ["grid/stl_to_gmsh/3d/unregistered/automatic_tetrahedra"],
        )
        self.assertEqual(report["summary"]["status"], "INCOMPLETE")

    def test_not_applicable_is_not_counted_as_unimplemented(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["implementations"][1] = {
            "id": "cpp", "kind": "cpp",
            "implementation_status": "Not Applicable",
            "verification_status": "Not Applicable",
            "reason": "This case is a Python-only reference entry.",
        }
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertEqual(report["summary"]["explicitly_unimplemented"], 0)
        self.assertEqual(report["summary"]["not_applicable"], 1)
        self.assertEqual(report["summary"]["status"], "PASS")

    def test_missing_runner_is_structural_failure(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["implementations"][1]["script"] = "missing.py"
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertEqual(report["summary"]["status"], "FAIL")
        self.assertTrue(any("runner is missing" in item for item in report["structural_issues"]))

    def test_cpp_runner_without_native_dispatch_is_detected(self):
        root = self._repository()
        runner = root / "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/cpp/run_case.py"
        runner.write_text("print('placeholder')\n", encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertTrue(any("no recognizable native dispatch" in item for item in report["structural_issues"]))

    def test_cpp_source_filename_mention_is_not_native_dispatch(self):
        root = self._repository()
        runner = root / "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/cpp/run_case.py"
        runner.write_text("# implementation is planned in generate_case.cpp\n", encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertTrue(any("no recognizable native dispatch" in item
                            for item in report["structural_issues"]))

    def test_public_builder_added_to_header_is_audited_without_geometry_name_rules(self):
        root = self._repository()
        header = root / "codes/geometry/constructors/include/PipeGeometryConstructors.h"
        header.write_text(header.read_text(encoding="utf-8") + "BuildFixtureDuctSurface()\n", encoding="utf-8")
        source = root / "codes/geometry/constructors/src/PipeGeometryConstructors.cpp"
        source.write_text(source.read_text(encoding="utf-8") + "BuildFixtureDuctSurface()\n", encoding="utf-8")
        cli = root / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp"
        cli.write_text(cli.read_text(encoding="utf-8") + "BuildFixtureDuctSurface\n", encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertIn("BuildFixtureDuctSurface", report["native_kernel"]["public_geometry_builders"])
        self.assertEqual(report["native_kernel"]["status"], "CONNECTED")

    def test_declared_geometry_must_match_case_directory(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["implementations"][1]["geometry"] = "another-shape"
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertTrue(any("declared geometry" in item for item in report["structural_issues"]))

    def test_unregistered_cli_command_source_is_detected(self):
        root = self._repository()
        path = root / "codes/CMakeLists.txt"
        path.write_text(
            path.read_text(encoding="utf-8").replace(
                "RectangularDuctGeometryCLI.cpp", ""
            ),
            encoding="utf-8",
        )
        report = audit_geometry_implementations(root)
        self.assertIn(
            "tools/geometry_cli/RectangularDuctGeometryCLI.cpp",
            report["native_kernel"]["unregistered_kernel_sources"],
        )
        self.assertEqual(report["native_kernel"]["status"], "INCOMPLETE")

    def test_missing_cmake_registration_is_detected(self):
        root = self._repository()
        (root / "codes/CMakeLists.txt").write_text("add_executable ( OneFLOW_Geometry_CLI )\n", encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertEqual(report["native_kernel"]["status"], "INCOMPLETE")
        self.assertTrue(any("CMake build registration missing" in item for item in report["structural_issues"]))

    def test_language_subdirectory_mismatch_is_detected_automatically(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["implementations"][1]["script"] = (
            "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/python/run_case.py")
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertTrue(any("runner does not match" in item
                            for item in report["structural_issues"]))

    def test_cpp_target_cannot_use_python_workspace_even_with_cpp_dispatch(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        shared_script = "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/python/run_case.py"
        (root / shared_script).write_text(
            "import argparse\nimport subprocess\n"
            "parser.add_argument('--implementation', choices=('python', 'cpp'))\n"
            "if implementation == 'cpp': subprocess.run(['OneFLOW_Geometry_CLI'])\n",
            encoding="utf-8",
        )
        implementation = catalog["cases"][0]["execution"]["implementations"][1]
        implementation.update({
            "target_kind": "cpp",
            "workspace_component": "cpp",
            "script": shared_script,
        })
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertTrue(
            any("runner does not match runner_directory" in item
                for item in report["structural_issues"]),
            report["structural_issues"],
        )

    def test_runner_directory_contract_is_checked_when_declared(self):
        root = self._repository()
        path = root / "grid/case_catalog.json"
        catalog = json.loads(path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["implementations"][1]["runner_directory"] = (
            "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/python")
        path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertTrue(any("does not match runner_directory" in item for item in report["structural_issues"]))

    def test_shared_route_adapter_to_cpp_geometry_is_recognized(self):
        root = self._repository()
        runner = root / "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/cpp/run_case.py"
        runner.write_text(
            "from run_pipe_bend_route import main\n"
            "raise SystemExit(main('occ_native', use_cpp_geometry=True))\n",
            encoding="utf-8",
        )
        report = audit_geometry_implementations(root)
        self.assertFalse(any("no recognizable native dispatch" in item
                             for item in report["structural_issues"]))
        cpp = report["cases"][0]["implementations"][1]
        self.assertEqual(cpp["native_dispatch"], "CONNECTED")
        self.assertEqual(cpp["native_build_status"], "REGISTERED_SHARED_KERNEL")

    def test_crawford_generic_planar_cut_cpp_core_is_recognized(self):
        root = self._repository()
        runner = root / "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/cpp/run_case.py"
        runner.write_text(
            "from run_case import main\\n"
            "raise SystemExit(main(use_cpp_core=True))\\n",
            encoding="utf-8",
        )
        report = audit_geometry_implementations(root)
        self.assertFalse(any("no recognizable native dispatch" in item
                             for item in report["structural_issues"]))
        cpp = report["cases"][0]["implementations"][1]
        self.assertEqual(cpp["native_dispatch"], "CONNECTED")
        self.assertEqual(cpp["native_build_status"], "REGISTERED_SHARED_KERNEL")

    def test_per_case_cpp_compile_is_reported_as_build_registration_gap(self):
        root = self._repository()
        runner = root / "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/cpp/run_case.py"
        runner.write_text("from native_builder import run_case\n", encoding="utf-8")
        (root / "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra/cpp/native_builder.py").write_text(
            "from pathlib import Path\nimport subprocess\n"
            "SOURCE = Path('fixture.cpp')\n"
            "def discover_compiler(): return 'c++'\n"
            "def build():\n"
            "    compiler = discover_compiler()\n"
            "    subprocess.run([compiler, '-std=c++17', str(SOURCE)])\n",
            encoding="utf-8",
        )
        report = audit_geometry_implementations(root)
        self.assertEqual(report["summary"]["status"], "INCOMPLETE")
        self.assertEqual(report["summary"]["native_build_registration_gaps"], 1)
        self.assertEqual(report["build_registration_gaps"][0]["case_id"], "fixture_geometry")
        self.assertEqual(report["cases"][0]["implementations"][1]["native_build_status"],
                         "COMPILED_AT_RUNTIME")


    def test_fixture_case_is_classified_without_disabling_runner_validation(self):
        root = self._repository()
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        case = catalog["cases"][0]
        policy = {
            "schema": "oneflow.geometry-legacy-allowlist",
            "version": 1,
            "baseline_ref": None,
            "baseline_case_ids": [case["id"]],
            "fixture_case_ids": [case["id"]],
            "baseline_implementations": [
                {
                    "case_id": case["id"],
                    "implementation_id": item["id"],
                    "kind": item["kind"],
                    "script": item["script"],
                }
                for item in case["execution"]["implementations"]
            ],
            "entries": [],
            "cpp_migration_exemptions": [],
        }
        policy_path = root / "tools/verification/geometry_legacy_allowlist.json"
        policy_path.parent.mkdir(parents=True, exist_ok=True)
        policy_path.write_text(json.dumps(policy), encoding="utf-8")
        report = audit_geometry_implementations(root)
        self.assertEqual(report["cases"][0]["classification"], "FIXTURE")
        self.assertEqual(report["summary"]["fixture_cases"], 1)
        self.assertEqual(report["summary"]["status"], "PASS", report["structural_issues"])

        (root / case["execution"]["implementations"][0]["script"]).unlink()
        failed = audit_geometry_implementations(root)
        self.assertEqual(failed["summary"]["status"], "FAIL")
        self.assertTrue(any("runner is missing" in issue for issue in failed["structural_issues"]))
    def test_runpy_run_path_resolves_indexed_parent_shared_runner(self):
        root = self._repository()
        case_root = root / "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra"
        shared_runner = case_root / "run_cpp_case.py"
        shared_runner.write_text(
            "import subprocess\nsubprocess.run(['OneFLOW_Geometry_CLI', 's-bend'])\n",
            encoding="utf-8",
        )
        wrapper = case_root / "cpp" / "run_case.py"
        wrapper.write_text(
            "from pathlib import Path\n"
            "import runpy\n"
            "RUNNER_PATH = Path(__file__).resolve().parents[1] / 'run_cpp_case.py'\n"
            "runpy.run_path(str(RUNNER_PATH), run_name='__main__')\n",
            encoding="utf-8",
        )
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["implementations"][1]["script"] = wrapper.relative_to(root).as_posix()
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")

        report = audit_geometry_implementations(root)
        self.assertEqual(report["summary"]["status"], "PASS", report["structural_issues"])
        cpp = next(item for item in report["cases"][0]["implementations"] if item["id"] == "cpp")
        self.assertEqual(cpp["native_dispatch"], "CONNECTED")

    def test_runpy_run_path_resolves_repository_root_shared_runner(self):
        root = self._repository()
        case_root = root / "grid/stl_to_gmsh/3d/fixture/automatic_tetrahedra"
        shared_runner = root / "grid/stl_to_gmsh/shared_native_runner.py"
        shared_runner.parent.mkdir(parents=True, exist_ok=True)
        shared_runner.write_text(
            "import subprocess\nsubprocess.run(['OneFLOW_Geometry_CLI', 's-bend'])\n",
            encoding="utf-8",
        )
        wrapper = case_root / "cpp" / "run_case.py"
        wrapper.write_text(
            "from pathlib import Path\n"
            "import runpy\n"
            "REPOSITORY_ROOT = Path(__file__).resolve().parents[6]\n"
            "RUNNER_PATH = REPOSITORY_ROOT / 'grid/stl_to_gmsh/shared_native_runner.py'\n"
            "runpy.run_path(str(RUNNER_PATH), run_name='__main__')\n",
            encoding="utf-8",
        )
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["implementations"][1]["script"] = wrapper.relative_to(root).as_posix()
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")

        report = audit_geometry_implementations(root)
        self.assertEqual(report["summary"]["status"], "PASS", report["structural_issues"])
        cpp = next(item for item in report["cases"][0]["implementations"] if item["id"] == "cpp")
        self.assertEqual(cpp["native_dispatch"], "CONNECTED")


if __name__ == "__main__":
    unittest.main()
