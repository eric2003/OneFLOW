from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from tools.verification.geometry_audit import audit_repository


class GeometryAuditTest(unittest.TestCase):
    def _repository(self, *, cpp_script: str = "cases/python_runner.py") -> Path:
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        root = Path(temporary.name)
        (root / "grid/stl/geometry").mkdir(parents=True)
        (root / "cases").mkdir()
        (root / "cases/python_runner.py").write_text(
            "def main():\n    return 0\n", encoding="utf-8"
        )
        (root / "cases/cpp_runner.py").write_text(
            "def main():\n    return 0\n", encoding="utf-8"
        )
        (root / "geometry.md").write_text("Geometry docs\n", encoding="utf-8")
        asset = {
            "id": "geometry.fixture",
            "definition": {"kind": "parametric", "parameters": {"radius": 1.0}},
            "provenance": {"generator": {"source": "cases/python_runner.py"}},
            "tutorials": ["geometry.md"],
        }
        implementations = [
            {"id": "python", "kind": "python", "script": "cases/python_runner.py"},
            {"id": "cpp", "kind": "cpp", "script": cpp_script},
        ]
        case = {
            "id": "case.fixture",
            "directory": "cases",
            "execution": {"kind": "python", "script": "cases/python_runner.py",
                          "implementations": implementations},
        }
        (root / "grid/stl/geometry/catalog.json").write_text(
            json.dumps({"assets": [asset]}), encoding="utf-8"
        )
        (root / "grid/case_catalog.json").write_text(
            json.dumps({"cases": [case]}), encoding="utf-8"
        )
        return root

    def test_valid_distinct_python_and_cpp_adapters_pass(self) -> None:
        report = audit_repository(self._repository(cpp_script="cases/cpp_runner.py"))
        self.assertEqual(report["summary"]["status"], "PASS")
        self.assertEqual(report["issues"], [])

    def test_hybrid_kind_can_use_cpp_script_dispatch_mode(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        hybrid = catalog["cases"][0]["execution"]["implementations"][1]
        hybrid.update({"kind": "hybrid", "implementation": "cpp"})
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertEqual(report["summary"]["status"], "PASS", report["issues"])
        self.assertEqual(report["issues"], [])

    def test_native_cpp_cli_is_a_cpp_implementation_without_a_runner_script(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["implementations"].append({
            "id": "native_cli",
            "kind": "cpp",
            "runner": "native_cli",
            "command": "mesh-volume",
        })
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        cli_directory = root / "tools/geometry_cli"
        cli_directory.mkdir(parents=True)
        (cli_directory / "OneFLOW_Geometry_CLI.cpp").write_text(
            'if (command == "mesh-volume") return run_mesh_volume();\\n',
            encoding="utf-8",
        )
        report = audit_repository(root)
        self.assertEqual(report["summary"]["status"], "PASS", report["issues"])
        self.assertEqual(report["issues"], [])

    def test_native_cli_runner_does_not_determine_implementation_kind(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        implementation = catalog["cases"][0]["execution"]["implementations"][1]
        implementation.update({
            "kind": "hybrid",
            "runner": "native_cli",
            "command": "mesh-volume",
        })
        implementation.pop("script")
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        cli_directory = root / "tools/geometry_cli"
        cli_directory.mkdir(parents=True)
        (cli_directory / "OneFLOW_Geometry_CLI.cpp").write_text(
            'if (command == "mesh-volume") return run_mesh_volume();\\n',
            encoding="utf-8",
        )
        report = audit_repository(root)
        self.assertEqual(report["summary"]["status"], "PASS", report["issues"])
        self.assertEqual(report["issues"], [])

    def test_unknown_runner_is_rejected(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"]["implementations"][1]["runner"] = "unknown"
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any("unsupported runner 'unknown'" in issue for issue in report["issues"]))

    def test_shared_runner_with_explicit_cpp_dispatch_passes(self) -> None:
        root = self._repository()
        (root / "cases/python_runner.py").write_text(
            "import argparse\n"
            "import subprocess\n"
            "def run_case(implementation):\n"
            "    if implementation == 'cpp':\n"
            "        subprocess.run(['OneFLOWGeometry', 'cut'], check=True)\n"
            "def main():\n"
            "    parser = argparse.ArgumentParser()\n"
            "    parser.add_argument('--implementation', choices=('python', 'cpp'))\n",
            encoding="utf-8",
        )
        report = audit_repository(root)
        self.assertEqual(report["summary"]["status"], "PASS")
        self.assertEqual(report["issues"], [])

    def test_cpp_implementation_reusing_python_runner_fails(self) -> None:
        report = audit_repository(self._repository())
        self.assertEqual(report["summary"]["status"], "FAIL")
        self.assertTrue(any(
            "shares a Python runner without an explicit --implementation cpp dispatch" in item
            for item in report["issues"]
        ), report["issues"])

    def test_missing_runner_fails(self) -> None:
        report = audit_repository(self._repository(cpp_script="cases/missing.py"))
        self.assertTrue(any("referenced file does not exist" in item
                            for item in report["issues"]))

    def test_not_implemented_entry_without_runner_is_a_valid_declaration(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        implementations = catalog["cases"][0]["execution"]["implementations"]
        implementations.append({
            "id": "cpp_reserved",
            "kind": "cpp",
            "implementation_status": "Not Implemented",
            "verification_status": "Not Applicable",
            "reason": "Native implementation is planned but not available yet.",
        })
        catalog["cases"][0]["required_implementation_kinds"] = ["python", "cpp"]
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertEqual(report["summary"]["status"], "PASS", report["issues"])

    def test_required_implementation_kind_cannot_be_silently_omitted(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"][0]["required_implementation_kinds"] = ["python", "cpp"]
        catalog["cases"][0]["execution"]["implementations"] = [
            catalog["cases"][0]["execution"]["implementations"][0]
        ]
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(
            any("missing required implementation kinds: cpp" in issue
                for issue in report["issues"]),
            report["issues"],
        )

    def test_not_implemented_entry_requires_reason_and_no_script(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        implementations = catalog["cases"][0]["execution"]["implementations"]
        implementations.append({
            "id": "cpp_reserved",
            "kind": "cpp",
            "implementation_status": "Not Implemented",
            "verification_status": "Not Applicable",
            "script": "cases/cpp_runner.py",
        })
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(
            any("must not declare an executable script" in issue
                for issue in report["issues"]),
            report["issues"],
        )
        self.assertTrue(
            any("must explain why it is unavailable" in issue
                for issue in report["issues"]),
            report["issues"],
        )



    def test_geometry_catalog_validates_all_declared_generator_sources(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/stl/geometry/catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["assets"][0]["provenance"]["generators"] = [
            {"name": "missing-generator", "source": "cases/missing_generator.py"}
        ]
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any(
            "geometry.fixture generator: referenced file does not exist" in issue
            for issue in report["issues"]
        ), report["issues"])

    def test_case_geometry_asset_reference_must_resolve(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        case_dir = root / "grid/stl_to_gmsh/3d/fixture"
        case_dir.mkdir(parents=True)
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"][0]["directory"] = "grid/stl_to_gmsh/3d/fixture"
        catalog["cases"][0]["geometry_asset_ids"] = ["geometry.missing"]
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any(
            "references unknown geometry asset 'geometry.missing'" in issue
            for issue in report["issues"]
        ), report["issues"])

    def test_executable_stl_case_requires_geometry_asset_reference(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        case_dir = root / "grid/stl_to_gmsh/2d/square"
        case_dir.mkdir(parents=True)
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"][0]["directory"] = "grid/stl_to_gmsh/2d/square"
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any(
            "must declare geometry_asset_ids" in issue
            for issue in report["issues"]
        ), report["issues"])


    def test_non_executable_geometry_catalog_entry_also_requires_asset_reference(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        case_dir = root / "grid/stl_to_gmsh/3d/fixture"
        case_dir.mkdir(parents=True)
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"] = [{
            "id": "catalog_only_geometry",
            "directory": "grid/stl_to_gmsh/3d/fixture",
        }]
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any(
            "must declare geometry_asset_ids" in issue
            for issue in report["issues"]
        ), report["issues"])

    def test_mesh_layout_case_does_not_require_stl_geometry_asset_reference(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"][0]["directory"] = "grid/mesh-layout/2d/minimal_rectangle"
        catalog["cases"][0]["group"] = "Mesh Layout"
        (root / "grid/mesh-layout/2d/minimal_rectangle").mkdir(parents=True)
        catalog["cases"][0].pop("geometry_asset_ids", None)
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertEqual(report["summary"]["status"], "PASS", report["issues"])
        self.assertEqual(report["issues"], [])

    def test_mesh_layout_case_cannot_reference_stl_geometry_asset(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        (root / "grid/mesh-layout/2d/minimal_rectangle").mkdir(parents=True)
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"][0]["directory"] = "grid/mesh-layout/2d/minimal_rectangle"
        catalog["cases"][0]["group"] = "Mesh Layout"
        catalog["cases"][0]["geometry_asset_ids"] = ["geometry.fixture"]
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any(
            "Mesh Layout Cases must not reference the STL geometry asset catalog" in issue
            for issue in report["issues"]
        ), report["issues"])

    def test_duplicate_case_geometry_asset_reference_fails(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"][0]["geometry_asset_ids"] = ["geometry.fixture", "geometry.fixture"]
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any(
            "geometry_asset_ids contains duplicate references" in issue
            for issue in report["issues"]
        ), report["issues"])

    def test_geometry_generation_parameters_are_separate_from_definition(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/stl/geometry/catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["assets"][0]["generation"] = {
            "surface_mesh": {"parameters": {"axial_divisions": 16}}
        }
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertEqual(report["summary"]["status"], "PASS", report["issues"])

    def test_invalid_geometry_generation_parameters_fail(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/stl/geometry/catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["assets"][0]["generation"] = {
            "surface_mesh": {"parameters": []}
        }
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any(
            "generation.surface_mesh.parameters must be an object" in issue
            for issue in report["issues"]
        ), report["issues"])

    def test_geometry_parameter_set_paths_are_audited(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/stl/geometry/catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["assets"][0]["parameter_sets"] = [{
            "id": "generic",
            "path": "cases/missing-geometry-parameters.json",
        }]
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any(
            "parameter set generic: referenced file does not exist" in issue
            for issue in report["issues"]
        ), report["issues"])

    def test_duplicate_geometry_parameter_set_ids_fail(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/stl/geometry/catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["assets"][0]["parameter_sets"] = [
            {"id": "generic", "path": "geometry.md"},
            {"id": "generic", "path": "geometry.md"},
        ]
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any(
            "duplicate parameter set id generic" in issue
            for issue in report["issues"]
        ), report["issues"])

    def test_duplicate_asset_id_fails(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/stl/geometry/catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["assets"].append(catalog["assets"][0])
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any("duplicate id geometry.fixture" in item
                            for item in report["issues"]))


    def test_non_executable_catalog_records_are_skipped(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"].append({
            "id": "workflow.fixture",
            "directory": "cases",
            "group": "Workflow",
        })
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertEqual(report["summary"]["status"], "PASS")
        self.assertEqual(report["summary"]["cases_checked"], 1)
        self.assertEqual(report["summary"]["cases_skipped_without_execution"], 1)

    def test_legacy_execution_without_implementation_id_passes(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["cases"][0]["execution"] = {
            "kind": "python",
            "script": "cases/python_runner.py",
        }
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertEqual(report["summary"]["status"], "PASS")
        self.assertEqual(report["issues"], [])

    def test_cpp_only_implementation_uses_its_declared_kind(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        execution = catalog["cases"][0]["execution"]
        execution["script"] = "cases/cpp_runner.py"
        execution["implementations"] = [{
            "id": "native_cpp",
            "kind": "cpp",
            "script": "cases/cpp_runner.py",
        }]
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertEqual(report["summary"]["status"], "PASS")
        self.assertEqual(report["issues"], [])

    def test_duplicate_implementation_id_fails(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/case_catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        implementations = catalog["cases"][0]["execution"]["implementations"]
        implementations[1]["id"] = implementations[0]["id"]
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any("duplicate id python" in item for item in report["issues"]))

    def test_python_syntax_error_fails(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        (root / "cases/python_runner.py").write_text("def broken(:\n", encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any("invalid Python runner" in item for item in report["issues"]))


    def test_legacy_geometry_catalog_path_is_not_accepted(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/stl/geometry/catalog.json"
        legacy_path = root / "grid/geometry/catalog.json"
        legacy_path.parent.mkdir(parents=True)
        legacy_path.write_text(catalog_path.read_text(encoding="utf-8"), encoding="utf-8")
        catalog_path.unlink()

        report = audit_repository(root)

        self.assertTrue(
            any("geometry catalog: cannot read valid JSON" in issue for issue in report["issues"]),
            report["issues"],
        )

if __name__ == "__main__":
    unittest.main()
