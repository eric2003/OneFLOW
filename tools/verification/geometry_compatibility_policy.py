"""Rule-scoped compatibility policy for the geometry implementation audit."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

ALLOWLIST_RELATIVE_PATH = Path("tools/verification/geometry_legacy_allowlist.json")
ALLOWED_EXEMPTIONS = {
    "IMPLEMENTATION_DECLARATION",
    "RUNNER_LAYOUT",
    "CPP_NATIVE_DISPATCH",
    "CASE_ROUTE_DECLARATION",
}


def load_geometry_compatibility_policy(repository_root: Path) -> dict[str, Any]:
    path = Path(repository_root) / ALLOWLIST_RELATIVE_PATH
    try:
        policy = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        # Synthetic audit fixtures and standalone repositories without a
        # migration baseline are strict by default; absence never grants
        # compatibility exemptions.
        return {
            "baseline_ref": None, "baseline_case_ids": [], "baseline_implementations": [],
            "entries": [], "allowlist_missing": True,
            "_baseline_case_ids": set(), "_fixture_case_ids": set(), "_baseline_implementations": set(),
            "_entries_by_identity": {},
        }
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError(f"cannot read geometry compatibility allowlist {path}: {error}") from error
    if not isinstance(policy, dict) or policy.get("schema") != "oneflow.geometry-legacy-allowlist":
        raise ValueError(f"{path}: unsupported geometry compatibility allowlist schema")
    if policy.get("version") != 1:
        raise ValueError(f"{path}: unsupported geometry compatibility allowlist version")
    case_ids = policy.get("baseline_case_ids")
    fixture_case_ids = policy.get("fixture_case_ids", [])
    if not isinstance(fixture_case_ids, list) or not all(isinstance(item, str) and item for item in fixture_case_ids):
        raise ValueError(f"{path}: fixture_case_ids must be a list of non-empty IDs")
    if len(fixture_case_ids) != len(set(fixture_case_ids)):
        raise ValueError(f"{path}: duplicate fixture case ID")
    implementations = policy.get("baseline_implementations")
    entries = policy.get("entries")
    cpp_migrations = policy.get("cpp_migration_exemptions", [])
    if not isinstance(case_ids, list) or not all(isinstance(item, str) and item for item in case_ids):
        raise ValueError(f"{path}: baseline_case_ids must be a list of non-empty IDs")
    if len(case_ids) != len(set(case_ids)):
        raise ValueError(f"{path}: duplicate baseline case ID")
    if not isinstance(implementations, list) or not isinstance(entries, list):
        raise ValueError(f"{path}: baseline_implementations and entries must be arrays")
    if not isinstance(cpp_migrations, list):
        raise ValueError(f"{path}: cpp_migration_exemptions must be an array")
    baseline = set()
    for item in implementations:
        if not isinstance(item, dict) or not all(
            isinstance(item.get(key), str) and item[key]
            for key in ("case_id", "implementation_id", "kind", "script")
        ):
            raise ValueError(f"{path}: malformed baseline implementation identity")
        identity = (item["case_id"], item["kind"], item["script"])
        if identity in baseline:
            raise ValueError(f"{path}: duplicate baseline implementation identity {identity}")
        baseline.add(identity)
    seen = set()
    for entry in entries:
        if not isinstance(entry, dict):
            raise ValueError(f"{path}: each allowlist entry must be an object")
        case_id = entry.get("case_id")
        implementation_id = entry.get("implementation_id", "*")
        if not isinstance(case_id, str) or not case_id or not isinstance(implementation_id, str):
            raise ValueError(f"{path}: allowlist entry requires case_id and optional implementation_id")
        if case_id not in case_ids:
            raise ValueError(f"{path}: only baseline legacy cases may appear in the exemption allowlist: {case_id}")
        key = (case_id, implementation_id)
        if key in seen:
            raise ValueError(f"{path}: duplicate allowlist entry {key}")
        seen.add(key)
        exemptions = entry.get("exemptions")
        if not isinstance(exemptions, list) or not exemptions:
            raise ValueError(f"{path}: {key} requires at least one explicit exemption")
        unknown = set(exemptions) - ALLOWED_EXEMPTIONS
        if unknown:
            raise ValueError(f"{path}: unsupported exemption rules for {key}: {sorted(unknown)}")
        if not isinstance(entry.get("reason"), str) or not entry["reason"].strip():
            raise ValueError(f"{path}: {key} requires a non-empty reason")
        if not isinstance(entry.get("introduced_on"), str) or not entry["introduced_on"]:
            raise ValueError(f"{path}: {key} requires introduced_on")
        if entry.get("review_required") is not True:
            raise ValueError(f"{path}: {key} must require periodic review")
        if not isinstance(entry.get("migration_target"), str) or not entry["migration_target"].strip():
            raise ValueError(f"{path}: {key} requires a migration_target")

    cpp_migration_by_identity = {}
    for item in cpp_migrations:
        if not isinstance(item, dict) or not all(
            isinstance(item.get(key), str) and item[key].strip()
            for key in ("case_id", "implementation_id", "current_kind", "target_kind", "reason")
        ):
            raise ValueError(f"{path}: malformed C++ migration exemption")
        if item["target_kind"] != "cpp" or item["current_kind"] not in {"python", "hybrid"}:
            raise ValueError(f"{path}: C++ migration exemptions must target cpp from python or hybrid")
        key = (item["case_id"], item["implementation_id"])
        if key in cpp_migration_by_identity:
            raise ValueError(f"{path}: duplicate C++ migration exemption {key}")
        cpp_migration_by_identity[key] = item
    policy["_cpp_migration_by_identity"] = cpp_migration_by_identity

    policy["_baseline_case_ids"] = set(case_ids)
    policy["_fixture_case_ids"] = set(fixture_case_ids)
    policy["_baseline_implementations"] = baseline
    policy["_entries_by_identity"] = {
        (entry["case_id"], entry.get("implementation_id", "*")): set(entry["exemptions"])
        for entry in entries
    }
    return policy


def implementation_is_legacy(
    policy: dict[str, Any], case_id: str, implementation: dict[str, Any]
) -> bool:
    identity = (
        case_id,
        str(implementation.get("kind", "")),
        str(implementation.get("script", "")),
    )
    return identity in policy["_baseline_implementations"]


def is_exempt(
    policy: dict[str, Any], case_id: str, implementation_id: str, rule: str,
    *, kind: str | None = None, script: str | None = None,
) -> bool:
    # Exemptions can only apply to implementations that existed at the
    # migration baseline. A new backend on an old case is always strict.
    baseline = policy["_baseline_implementations"]
    if kind is not None and script is not None:
        if (case_id, kind, script) not in baseline:
            return False
    elif kind is not None:
        if not any(item[0] == case_id and item[1] == kind for item in baseline):
            return False
    specific = policy["_entries_by_identity"].get((case_id, implementation_id), set())
    case_wide = policy["_entries_by_identity"].get((case_id, "*"), set())
    return rule in specific or rule in case_wide

    
def cpp_migration_is_exempt(policy: dict[str, Any], case_id: str,
                            implementation_id: str, current_kind: str,
                            target_kind: str) -> bool:
    item = policy.get("_cpp_migration_by_identity", {}).get((case_id, implementation_id))
    return bool(item and item.get("current_kind") == current_kind
                and item.get("target_kind") == target_kind == "cpp")
