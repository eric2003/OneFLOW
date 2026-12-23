"""Validation and reporting for the CPP Manual STL migration ledger."""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any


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
VALID_APPROVAL_STATUSES = {"PENDING", "APPROVED"}


def load_ledger(path: Path = LEDGER_PATH) -> dict[str, Any]:
    """Load the authoritative migration ledger."""
    return json.loads(path.read_text(encoding="utf-8"))


def validate_ledger(ledger: dict[str, Any]) -> list[str]:
    """Return contract violations without changing or promoting ledger state."""
    errors: list[str] = []
    if ledger.get("schema_version") != 1:
        errors.append("schema_version must be 1")
    if ledger.get("batch_id") != "CPP_MANUAL_STL":
        errors.append("batch_id must be CPP_MANUAL_STL")
    if ledger.get("target_language") != "cpp":
        errors.append("target_language must be cpp")
    if ledger.get("route") != "manual_stl":
        errors.append("route must be manual_stl")
    if ledger.get("status") not in {"IN_PROGRESS", "COMPLETED"}:
        errors.append("invalid batch status")

    cases = ledger.get("cases")
    if not isinstance(cases, list):
        return errors + ["cases must be a list"]
    ids = [case.get("id") for case in cases if isinstance(case, dict)]
    if len(cases) != len(EXPECTED_CASES) or set(ids) != EXPECTED_CASES:
        errors.append("case inventory does not match the ten expected cases")

    for case in cases:
        if not isinstance(case, dict):
            errors.append("each case entry must be an object")
            continue
        case_id = case.get("id", "<unknown>")
        if case.get("status") not in VALID_CASE_STATUSES:
            errors.append(f"{case_id}: invalid technical status")
        if not isinstance(case.get("known_cpp_pass_stages"), list):
            errors.append(f"{case_id}: known_cpp_pass_stages must be a list")
        if not isinstance(case.get("notes"), str) or not case["notes"].strip():
            errors.append(f"{case_id}: notes must be non-empty")
        approval_status = case.get("approval_status")
        approval = case.get("approval")
        if approval_status not in VALID_APPROVAL_STATUSES:
            errors.append(f"{case_id}: invalid approval_status")
            continue
        if not isinstance(approval, dict):
            errors.append(f"{case_id}: approval metadata must be an object")
            continue
        fields = ("approved_by", "approved_at", "evidence_commit")
        populated = [bool(approval.get(field)) for field in fields]
        if approval_status == "PENDING" and any(populated):
            errors.append(f"{case_id}: pending approval must not contain approval metadata")
        if approval_status == "APPROVED":
            if case.get("status") != "VERIFIED":
                errors.append(f"{case_id}: approval requires technical status VERIFIED")
            if not all(populated):
                errors.append(f"{case_id}: approved entry requires approver, timestamp, and evidence commit")
            timestamp = approval.get("approved_at")
            if timestamp and not re.match(r"^\\d{4}-\\d{2}-\\d{2}T", str(timestamp)):
                errors.append(f"{case_id}: approved_at must be an ISO-8601 timestamp")
            commit = approval.get("evidence_commit")
            if commit and not re.match(r"^(?:[0-9a-f]{40}|[0-9a-f]{7,39})$", str(commit)):
                errors.append(f"{case_id}: evidence_commit must be a Git commit SHA")

    if ledger.get("status") == "COMPLETED":
        if len(cases) != len(EXPECTED_CASES) or not all(
            isinstance(case, dict)
            and case.get("status") == "VERIFIED"
            and case.get("approval_status") == "APPROVED"
            for case in cases
        ):
            errors.append("batch COMPLETED requires all ten cases VERIFIED and APPROVED")
    return errors


def render_progress_report(ledger: dict[str, Any]) -> str:
    """Render a read-only progress summary; never mutate the ledger."""
    counts = {status: 0 for status in VALID_CASE_STATUSES}
    approved = 0
    lines = [
        f"# {ledger.get('batch_id', 'CPP_MANUAL_STL')} migration progress",
        "",
        f"Batch status: **{ledger.get('status', 'UNKNOWN')}**",
        "",
        "| Case | Technical status | Human approval | Known CPP/PASS stages |",
        "|---|---|---|---:|",
    ]
    for case in ledger.get("cases", []):
        status = case.get("status", "UNKNOWN")
        if status in counts:
            counts[status] += 1
        if case.get("approval_status") == "APPROVED":
            approved += 1
        lines.append(
            f"| {case.get('id', 'unknown')} | {status} | "
            f"{case.get('approval_status', 'UNKNOWN')} | "
            f"{len(case.get('known_cpp_pass_stages', []))} |"
        )
    lines.extend(
        [
            "",
            "## Totals",
            "",
            f"- NOT_ASSESSED: {counts['NOT_ASSESSED']}",
            f"- PARTIAL: {counts['PARTIAL']}",
            f"- VERIFIED: {counts['VERIFIED']}",
            f"- Human-approved: {approved}",
            "",
            "This report is read-only. Automated verification cannot approve or complete a case.",
        ]
    )
    return "\n".join(lines) + "\n"


def main() -> int:
    ledger = load_ledger()
    errors = validate_ledger(ledger)
    print(render_progress_report(ledger), end="")
    if errors:
        for error in errors:
            print(f"ERROR: {error}")
        return 1
    print("Ledger contract: PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
