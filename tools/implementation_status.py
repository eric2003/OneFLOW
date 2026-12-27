"""Independent implementation and verification status semantics for Case Catalog entries."""
from __future__ import annotations
from typing import Any

IMPLEMENTATION_STATUSES = frozenset({"Implemented", "Not Implemented", "Not Applicable"})
VERIFICATION_STATUSES = frozenset({"Not Assessed", "Not Verified", "Verified", "Failed", "Blocked", "Not Applicable"})


def implementation_status_issues(record: dict[str, Any], context: str = "implementation") -> tuple[str, ...]:
    """Validate independent status dimensions and their evidence requirements."""
    issues: list[str] = []
    if "status" in record:
        issues.append(f"{context}: legacy combined 'status' is not allowed; declare implementation_status and verification_status")
    implementation = record.get("implementation_status")
    verification = record.get("verification_status")
    if implementation not in IMPLEMENTATION_STATUSES:
        issues.append(f"{context}: unsupported or missing implementation_status {implementation!r}")
    if verification not in VERIFICATION_STATUSES:
        issues.append(f"{context}: unsupported or missing verification_status {verification!r}")
    if implementation not in IMPLEMENTATION_STATUSES or verification not in VERIFICATION_STATUSES:
        return tuple(issues)
    unavailable = implementation in {"Not Implemented", "Not Applicable"}
    if unavailable and verification != "Not Applicable":
        issues.append(f"{context}: {implementation} requires verification_status 'Not Applicable'")
    if implementation == "Implemented" and verification == "Not Applicable":
        issues.append(f"{context}: Implemented requires an independently declared verification status")
    evidence = record.get("verification_evidence", [])
    if not isinstance(evidence, list) or any(not isinstance(item, (str, dict)) or not item for item in evidence):
        issues.append(f"{context}: verification_evidence must be a list of non-empty references")
        evidence = []
    if verification == "Verified" and not evidence:
        issues.append(f"{context}: Verified requires verification_evidence")
    if verification in {"Not Verified", "Failed", "Blocked"}:
        reason = record.get("verification_reason")
        if not isinstance(reason, str) or not reason.strip():
            issues.append(f"{context}: {verification} requires a non-empty verification_reason")
    if unavailable:
        reason = record.get("reason")
        if not isinstance(reason, str) or not reason.strip():
            issues.append(f"{context}: {implementation} requires a non-empty implementation reason")
    return tuple(issues)


def implementation_is_executable(record: dict[str, Any]) -> bool:
    """Verification maturity does not determine whether code is implemented."""
    return record.get("implementation_status") == "Implemented"


def format_implementation_label(label: str, record: dict[str, Any]) -> str:
    """Add an availability or pending-verification suffix without conflating states."""
    implementation = record.get("implementation_status")
    verification = record.get("verification_status")
    suffix = implementation if implementation in {"Not Implemented", "Not Applicable"} else ("Not Verified" if verification == "Not Verified" else None)
    if suffix and f"({suffix.lower()})" not in label.lower():
        return f"{label} ({suffix})"
    return label
