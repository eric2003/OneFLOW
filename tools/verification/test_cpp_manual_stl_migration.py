"""Contract tests for the CPP-target Manual STL migration ledger."""
from __future__ import annotations

import copy
import unittest

from tools.verification.cpp_manual_stl_migration import (
    EXPECTED_CASES,
    load_ledger,
    render_progress_report,
    validate_ledger,
)


class CPPManualSTLMigrationLedgerTest(unittest.TestCase):
    def test_ledger_scope_and_status_contract(self) -> None:
        ledger = load_ledger()
        self.assertEqual(ledger["schema_version"], 1)
        self.assertEqual(ledger["batch_id"], "CPP_MANUAL_STL")
        self.assertEqual(ledger["target_language"], "cpp")
        self.assertEqual(ledger["route"], "manual_stl")
        self.assertEqual(len(ledger["cases"]), len(EXPECTED_CASES))
        self.assertEqual({case["id"] for case in ledger["cases"]}, EXPECTED_CASES)
        self.assertEqual(validate_ledger(ledger), [])

    def test_verified_does_not_mean_human_approved(self) -> None:
        ledger = load_ledger()
        ledger["cases"][0]["status"] = "VERIFIED"
        self.assertEqual(ledger["cases"][0]["approval_status"], "PENDING")
        self.assertEqual(validate_ledger(ledger), [])
        ledger["status"] = "COMPLETED"
        errors = validate_ledger(ledger)
        self.assertTrue(any("batch COMPLETED requires all ten cases" in e for e in errors))

    def test_approved_requires_verified_status_and_metadata(self) -> None:
        ledger = load_ledger()
        case = ledger["cases"][0]
        case["approval_status"] = "APPROVED"
        case["approval"] = {
            "approved_by": "reviewer",
            "approved_at": "2026-12-23T10:00:00Z",
            "evidence_commit": "a" * 40,
        }
        errors = validate_ledger(ledger)
        self.assertTrue(any("approval requires technical status VERIFIED" in e for e in errors))

    def test_completed_requires_all_cases_verified_and_approved(self) -> None:
        ledger = load_ledger()
        ledger["status"] = "COMPLETED"
        errors = validate_ledger(ledger)
        self.assertTrue(any("batch COMPLETED requires all ten cases" in e for e in errors))

    def test_pending_entries_cannot_carry_approval_metadata(self) -> None:
        ledger = load_ledger()
        ledger["cases"][0]["approval"]["approved_by"] = "someone"
        errors = validate_ledger(ledger)
        self.assertTrue(any("pending approval must not contain" in e for e in errors))

    def test_report_is_read_only_and_separates_statuses(self) -> None:
        ledger = load_ledger()
        before = copy.deepcopy(ledger)
        report = render_progress_report(ledger)
        self.assertEqual(ledger, before)
        self.assertIn("Technical status", report)
        self.assertIn("Human approval", report)
        self.assertIn("Automated verification cannot approve", report)


if __name__ == "__main__":
    unittest.main()
