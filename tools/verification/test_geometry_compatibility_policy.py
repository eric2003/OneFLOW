from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from tools.verification.geometry_compatibility_policy import (
    implementation_is_legacy,
    is_exempt,
    load_geometry_compatibility_policy,
)


class GeometryCompatibilityPolicyTests(unittest.TestCase):
    def _load(self, root: Path, entries: list[dict] | None = None) -> dict:
        path = root / "tools/verification/geometry_legacy_allowlist.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps({
            "schema": "oneflow.geometry-legacy-allowlist",
            "version": 1,
            "baseline_ref": "test-baseline",
            "baseline_case_ids": ["old_case"],
            "baseline_implementations": [{
                "case_id": "old_case",
                "implementation_id": "legacy_python",
                "kind": "python",
                "script": "old_case/run.py",
            }],
            "entries": entries or [],
        }), encoding="utf-8")
        return load_geometry_compatibility_policy(root)

    def test_existing_backend_is_legacy_but_new_backend_on_same_case_is_strict(self):
        with tempfile.TemporaryDirectory() as temporary:
            policy = self._load(Path(temporary))
            self.assertTrue(implementation_is_legacy(policy, "old_case", {
                "id": "python_reference", "kind": "python", "script": "old_case/run.py"
            }))
            self.assertFalse(implementation_is_legacy(policy, "old_case", {
                "id": "native_cpp_geometry", "kind": "cpp", "script": "old_case/cpp/run.py"
            }))
            self.assertFalse(implementation_is_legacy(policy, "new_case", {
                "id": "python_reference", "kind": "python", "script": "new_case/run.py"
            }))

    def test_exemption_is_rule_and_implementation_scoped(self):
        with tempfile.TemporaryDirectory() as temporary:
            policy = self._load(Path(temporary), [{
                "case_id": "old_case",
                "implementation_id": "legacy_python",
                "exemptions": ["RUNNER_LAYOUT"],
                "reason": "Retain the historical runner layout during migration.",
                "introduced_on": "2026-12-05", "review_required": True,
                "migration_target": "Move the old runner into the shared geometry backend.",
            }])
            self.assertTrue(is_exempt(policy, "old_case", "legacy_python", "RUNNER_LAYOUT",
                                      kind="python", script="old_case/run.py"))
            self.assertFalse(is_exempt(policy, "old_case", "legacy_python", "CPP_NATIVE_DISPATCH"))
            self.assertFalse(is_exempt(policy, "old_case", "native_cpp_geometry", "RUNNER_LAYOUT",
                                       kind="cpp", script="old_case/cpp/run.py"))
            self.assertFalse(is_exempt(policy, "new_case", "legacy_python", "RUNNER_LAYOUT"))

    def test_unknown_exemption_is_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            with self.assertRaises(ValueError):
                self._load(Path(temporary), [{
                    "case_id": "old_case", "implementation_id": "legacy_python",
                    "exemptions": ["SKIP_EVERYTHING"], "reason": "Invalid bypass.",
                    "introduced_on": "2026-12-05",
                }])


if __name__ == "__main__":
    unittest.main()
