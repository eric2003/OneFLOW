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
        (root / "grid/geometry").mkdir(parents=True)
        (root / "cases").mkdir()
        (root / "docs").mkdir()
        (root / "cases/python_runner.py").write_text(
            "def main():\\n    return 0\\n", encoding="utf-8"
        )
        (root / "cases/cpp_runner.py").write_text(
            "def main():\\n    return 0\\n", encoding="utf-8"
        )
        (root / "docs/geometry.md").write_text("Geometry docs\\n", encoding="utf-8")
        asset = {
            "id": "geometry.fixture",
            "definition": {"kind": "parametric", "parameters": {"radius": 1.0}},
            "provenance": {"generator": {"source": "cases/python_runner.py"}},
            "tutorials": ["docs/geometry.md"],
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
        (root / "grid/geometry/catalog.json").write_text(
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

    def test_cpp_implementation_reusing_python_runner_fails(self) -> None:
        report = audit_repository(self._repository())
        self.assertEqual(report["summary"]["status"], "FAIL")
        self.assertTrue(any("same runner as a Python implementation" in item
                            for item in report["issues"]))

    def test_missing_runner_fails(self) -> None:
        report = audit_repository(self._repository(cpp_script="cases/missing.py"))
        self.assertTrue(any("referenced file does not exist" in item
                            for item in report["issues"]))

    def test_duplicate_asset_id_fails(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        catalog_path = root / "grid/geometry/catalog.json"
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        catalog["assets"].append(catalog["assets"][0])
        catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any("duplicate id geometry.fixture" in item
                            for item in report["issues"]))

    def test_python_syntax_error_fails(self) -> None:
        root = self._repository(cpp_script="cases/cpp_runner.py")
        (root / "cases/python_runner.py").write_text("def broken(:\\n", encoding="utf-8")
        report = audit_repository(root)
        self.assertTrue(any("invalid Python runner" in item for item in report["issues"]))


if __name__ == "__main__":
    unittest.main()
