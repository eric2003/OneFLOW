"""Contract tests for the CPP-target Manual STL migration ledger."""
from __future__ import annotations

import json
import unittest
from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
LEDGER_PATH = (
    REPOSITORY_ROOT
    / "tools"
    / "verification"
    / "data"
    / "cpp_manual_stl_migration.json"
)
EXPECTED_CASES = {
    "rectangular_c_bend_diffuser",
    "rectangular_straight_diffuser",
    "straight_circular_diffuser",
    "hexagonal_duct",
    "rectangular_duct",
    "pipe_bend/90_degree",
    "pipe_bend/s_bend",
    "pipe_tee/circular_duct",
    "pipe_tee/oecd_nea_vattenfall",
    "pipe_tee/square_duct",
}
VALID_CASE_STATUSES = {"NOT_ASSESSED", "PARTIAL", "VERIFIED"}


class CPPManualSTLMigrationLedgerTest(unittest.TestCase):
    def test_ledger_scope_and_status_contract(self) -> None:
        ledger = json.loads(LEDGER_PATH.read_text(encoding="utf-8"))

        self.assertEqual(ledger["schema_version"], 1)
        self.assertEqual(ledger["batch_id"], "CPP_MANUAL_STL")
        self.assertEqual(ledger["target_language"], "cpp")
        self.assertEqual(ledger["route"], "manual_stl")
        self.assertIn(ledger["status"], {"IN_PROGRESS", "COMPLETED"})

        cases = ledger["cases"]
        self.assertIsInstance(cases, list)
        self.assertEqual(len(cases), len(EXPECTED_CASES))
        self.assertEqual({case["id"] for case in cases}, EXPECTED_CASES)

        for case in cases:
            with self.subTest(case=case["id"]):
                self.assertIn(case["status"], VALID_CASE_STATUSES)
                self.assertIsInstance(case["known_cpp_pass_stages"], list)
                self.assertIsInstance(case["notes"], str)
                self.assertTrue(case["notes"].strip())

    def test_batch_cannot_be_completed_with_unverified_cases(self) -> None:
        ledger = json.loads(LEDGER_PATH.read_text(encoding="utf-8"))
        if ledger["status"] == "COMPLETED":
            self.assertTrue(
                all(case["status"] == "VERIFIED" for case in ledger["cases"])
            )


if __name__ == "__main__":
    unittest.main()
