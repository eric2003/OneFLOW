"""Runtime implementation-language detection from execution-stage event logs.

Directory names are used only to group evidence. They never determine language.
"""
from __future__ import annotations

import argparse
import json
from collections import defaultdict
from pathlib import Path

from tools.oneflow_gui.path_utils import relative_path_within
from typing import Any

EVENT_SCHEMA = "oneflow.execution-stage-event"
EVENT_VERSIONS = {1, 2}
LANGUAGES = {"cpp", "python", "external", "unknown"}
ROLES = {"core", "orchestration", "verification", "dependency"}


def inspect_event_file(path: Path) -> dict[str, Any]:
    """Validate one JSONL event file and summarize trustworthy core evidence."""
    issues: list[str] = []
    languages: set[str] = set()
    modes: set[str] = set()
    identities: set[str] = set()
    modules: set[str] = set()
    stages: set[str] = set()
    lifecycle_events: dict[str, list[str]] = defaultdict(list)
    failed_stages: set[str] = set()
    interrupted_stages: set[str] = set()
    execution_contexts: dict[str, dict[str, str]] = {}
    hard_invalid = False
    missing_contract = False
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except OSError as error:
        return {"path": str(path), "status": "INVALID", "languages": [],
                "issues": [f"cannot read event file: {error}"], "events": 0}
    if not lines:
        issues.append("event file is empty")
        missing_contract = True
    event_count = 0
    for line_number, line in enumerate(lines, 1):
        if not line.strip():
            continue
        try:
            event = json.loads(line)
        except json.JSONDecodeError as error:
            issues.append(f"line {line_number}: invalid JSON: {error.msg}")
            hard_invalid = True
            continue
        if not isinstance(event, dict):
            issues.append(f"line {line_number}: event must be a JSON object")
            hard_invalid = True
            continue
        version = event.get("version")
        if event.get("schema") != EVENT_SCHEMA or version not in EVENT_VERSIONS:
            issues.append(f"line {line_number}: unsupported event schema/version")
            hard_invalid = True
            continue
        event_count += 1
        if version == 2:
            fields = ("pipeline_definition_id", "execution_id",
                      "parent_execution_id", "root_execution_id", "component_id")
            context = {field: event.get(field) for field in fields}
            missing = [field for field in fields
                       if field != "parent_execution_id" and
                       (not isinstance(context[field], str) or not context[field].strip())]
            if not isinstance(context["parent_execution_id"], str):
                missing.append("parent_execution_id")
            if missing:
                issues.append(f"line {line_number}: incomplete execution identity fields: {', '.join(sorted(set(missing)))}")
                missing_contract = True
            else:
                execution_id = context["execution_id"]
                previous = execution_contexts.get(execution_id)
                if previous is not None and previous != context:
                    issues.append(f"line {line_number}: conflicting context for execution_id {execution_id}")
                    hard_invalid = True
                execution_contexts[execution_id] = context
        mode = event.get("mode")
        if mode is not None:
            if not isinstance(mode, str) or mode not in {"PYTHON", "HYBRID", "CPP"}:
                issues.append(f"line {line_number}: invalid implementation mode {mode!r}")
                hard_invalid = True
            else:
                modes.add(mode)
        language = event.get("language")
        module = event.get("module")
        role = event.get("role")
        implementation_id = event.get("implementation_id")
        stage = event.get("stage_id", event.get("stage"))
        event_kind = event.get("event")
        if event_kind is not None:
            if event_kind not in {"stage_start", "stage_event", "stage_end"}:
                issues.append(f"line {line_number}: invalid event kind {event_kind!r}")
                hard_invalid = True
            elif event_kind in {"stage_start", "stage_end"}:
                lifecycle_stage = event.get("stage_id", event.get("stage"))
                outcome = event.get("status")
                if event_kind == "stage_start" and outcome != "RUNNING":
                    issues.append(
                        f"line {line_number}: stage_start must have status RUNNING"
                    )
                    hard_invalid = True
                elif event_kind == "stage_end" and outcome not in {"PASS", "FAIL", "INTERRUPTED"}:
                    issues.append(
                        f"line {line_number}: stage_end has invalid terminal status {outcome!r}"
                    )
                    hard_invalid = True
                if isinstance(lifecycle_stage, str) and lifecycle_stage.strip():
                    lifecycle_events[lifecycle_stage].append(event_kind)
                    if event_kind == "stage_end":
                        if outcome == "FAIL":
                            failed_stages.add(lifecycle_stage)
                        elif outcome == "INTERRUPTED":
                            interrupted_stages.add(lifecycle_stage)
                else:
                    issues.append(f"line {line_number}: lifecycle event has no stage identity")
                    missing_contract = True
        if not isinstance(language, str) or language not in LANGUAGES:
            issues.append(f"line {line_number}: missing or invalid language")
            missing_contract = True
        if not isinstance(module, str) or not module.strip():
            issues.append(f"line {line_number}: missing or invalid module")
            missing_contract = True
        else:
            modules.add(module)
        if not isinstance(role, str) or role not in ROLES:
            issues.append(f"line {line_number}: missing or invalid role")
            missing_contract = True
        if not isinstance(implementation_id, str) or not implementation_id.strip():
            issues.append(f"line {line_number}: missing implementation_id")
            missing_contract = True
        if not isinstance(stage, str) or not stage.strip():
            issues.append(f"line {line_number}: missing stage/stage_id")
            missing_contract = True
        if not isinstance(event.get("status"), str) or not event["status"].strip():
            issues.append(f"line {line_number}: missing status")
            missing_contract = True
        if language in LANGUAGES and role == "core":
            languages.add(language)
        # Only core implementation stages identify the selected route.
        # Orchestrators and external dependencies may carry their own IDs
        # (for example, "gmsh") and must not conflict with the route identity.
        if role == "core" and isinstance(implementation_id, str) and implementation_id.strip():
            identities.add(implementation_id)
        if isinstance(stage, str) and stage.strip():
            stages.add(stage)
    if len(execution_contexts) > 1:
        issues.append("event file contains multiple execution identities")
        hard_invalid = True
    for lifecycle_stage, events in sorted(lifecycle_events.items()):
        starts = events.count("stage_start")
        ends = events.count("stage_end")
        if starts != 1 or ends != 1:
            issues.append(
                f"stage {lifecycle_stage!r} lifecycle is incomplete or duplicated "
                f"(stage_start={starts}, stage_end={ends})"
            )
            missing_contract = True
        elif events.index("stage_end") < events.index("stage_start"):
            issues.append(f"stage {lifecycle_stage!r} ends before it starts")
            hard_invalid = True
    if len(modes) > 1:
        issues.append("conflicting implementation mode values in one event file")
        hard_invalid = True
    if len(identities) > 1:
        issues.append("conflicting implementation_id values in one event file")
        hard_invalid = True
    for stage in sorted(failed_stages):
        issues.append(f"stage {stage!r} ended with FAIL")
    for stage in sorted(interrupted_stages):
        issues.append(f"stage {stage!r} ended with INTERRUPTED")
    if hard_invalid:
        status = "INVALID"
    elif missing_contract or failed_stages or interrupted_stages or not event_count:
        status = "LEGACY_NO_TRACE" if not languages else "INCOMPLETE"
    else:
        status = "VALID"
    return {
        "path": str(path), "status": status,
        "languages": sorted(languages), "modes": sorted(modes),
        "modules": sorted(modules), "implementation_ids": sorted(identities),
        "stages": sorted(stages), "failed_stages": sorted(failed_stages),
        "interrupted_stages": sorted(interrupted_stages),
        "events": event_count, "issues": issues,
        "execution_contexts": list(execution_contexts.values()),
    }


def classify_languages(languages: set[str]) -> str:
    core = languages & {"cpp", "python"}
    if not core:
        return "INCOMPLETE"
    if core == {"cpp"}:
        return "C++"
    if core == {"python"}:
        return "Python"
    return "Hybrid"


def scan_implementation_logs(root: Path, expected_stages: set[str] | None = None) -> dict[str, Any]:
    """Scan event logs and optionally verify a caller-declared route stage contract."""
    root = Path(root).expanduser().resolve()
    if not root.is_dir():
        return {"root": str(root), "status": "INVALID", "implementations": [],
                "event_file_count": 0,
                "diagnostics": [f"scan root does not exist or is not a directory: {root}"]}
    files = sorted(root.rglob("*.events.jsonl"))
    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    execution_roots: dict[str, str] = {}
    cross_root_execution_ids: set[str] = set()
    for path in files:
        report = inspect_event_file(path)
        root_ids = {
            node["root_execution_id"]
            for node in report.get("execution_contexts", [])
        }
        for node in report.get("execution_contexts", []):
            execution_id = node["execution_id"]
            root_id = node["root_execution_id"]
            previous_root = execution_roots.get(execution_id)
            if previous_root is not None and previous_root != root_id:
                cross_root_execution_ids.add(execution_id)
            else:
                execution_roots[execution_id] = root_id
        if len(root_ids) == 1:
            group = "execution-root:" + next(iter(root_ids))
        elif len(root_ids) > 1:
            group = str(path.parent)
            report["issues"].append("event file contains multiple root execution identities")
            report["status"] = "INVALID"
        else:
            relative_parts = relative_path_within(path, root).parts
            implementation_parts = {"cpp", "hybrid", "python"}
            matching = [
                index for index, part in enumerate(relative_parts[:-1])
                if part.lower() in implementation_parts
            ]
            if matching:
                # The first implementation marker establishes the route root.
                # Later markers may be ordinary nested stage/component folders
                # (for example cpp/stl_to_gmsh/hybrid) and must not reclassify
                # a C++ implementation as a nested Hybrid implementation.
                directory = root.joinpath(*relative_parts[:matching[0] + 1])
            else:
                directory = path.parent
            group = str(directory)
        grouped[group].append(report)
    for reports in grouped.values():
        for report in reports:
            reused = sorted({
                node["execution_id"]
                for node in report.get("execution_contexts", [])
                if node["execution_id"] in cross_root_execution_ids
            })
            if reused:
                report["issues"].append(
                    "execution_id is reused across different root executions: "
                    + ", ".join(reused)
                )
                report["status"] = "INVALID"

    results = []
    for directory, reports in sorted(grouped.items(), key=lambda item: str(item[0])):
        all_languages = {language for report in reports for language in report["languages"]}
        all_modes = {mode for report in reports for mode in report.get("modes", [])}
        invalid = [report for report in reports if report["status"] == "INVALID"]
        if len(all_modes) > 1:
            invalid.append({"reason": "conflicting implementation modes across event files"})
        incomplete = [report for report in reports
                      if report["status"] in {"INCOMPLETE", "LEGACY_NO_TRACE"}]
        incomplete.extend(
            {"reason": f"CORE stage {stage} failed"}
            for report in reports for stage in report.get("failed_stages", [])
        )
        incomplete.extend(
            {"reason": f"CORE stage {stage} was interrupted"}
            for report in reports for stage in report.get("interrupted_stages", [])
        )
        if "CPP" in all_modes and "python" in all_languages:
            incomplete.append({
                "reason": "CPP mode still has Python CORE stages; native C++ migration is partial"
            })
        implementation_ids = {
            identifier for report in reports
            for identifier in report.get("implementation_ids", [])
        }
        execution_nodes: dict[str, dict[str, str]] = {}
        for report in reports:
            for node in report.get("execution_contexts", []):
                execution_id = node["execution_id"]
                if execution_id in execution_nodes:
                    invalid.append({
                        "reason": f"execution_id is repeated across event files: {execution_id}"
                    })
                else:
                    execution_nodes[execution_id] = node
        component_slots: dict[tuple[str, str], str] = {}
        for execution_id, node in execution_nodes.items():
            parent_id = node.get("parent_execution_id") or ""
            component_id = node.get("component_id", "")
            if parent_id and component_id:
                slot = (parent_id, component_id)
                previous_execution = component_slots.get(slot)
                if previous_execution is not None and previous_execution != execution_id:
                    invalid.append({
                        "reason": (
                            "duplicate component_id under one parent execution: "
                            f"parent={parent_id}, component_id={component_id}"
                        )
                    })
                else:
                    component_slots[slot] = execution_id
            root_id = node["root_execution_id"]
            if root_id not in execution_nodes:
                incomplete.append({
                    "reason": f"root execution is absent from scanned evidence: {root_id}"
                })
            if parent_id and parent_id not in execution_nodes:
                incomplete.append({
                    "reason": f"parent execution is absent from scanned evidence: {parent_id}"
                })
            if not parent_id and root_id != execution_id:
                invalid.append({
                    "reason": f"root execution must reference itself: {execution_id}"
                })
            if parent_id and parent_id in execution_nodes:
                if execution_nodes[parent_id]["root_execution_id"] != root_id:
                    invalid.append({
                        "reason": f"parent/root execution mismatch: {execution_id}"
                    })
            visited: set[str] = set()
            current_id = execution_id
            while current_id in execution_nodes:
                if current_id in visited:
                    invalid.append({
                        "reason": f"cycle detected in parent execution chain: {execution_id}"
                    })
                    break
                visited.add(current_id)
                next_parent = execution_nodes[current_id].get("parent_execution_id") or ""
                if not next_parent:
                    break
                current_id = next_parent
        if len(implementation_ids) > 1 and not execution_nodes:
            invalid.append({"reason": "conflicting implementation_id values across legacy stage logs"})
        observed_stages = {stage for report in reports for stage in report.get("stages", [])}
        missing_stages = sorted((expected_stages or set()) - observed_stages)
        incomplete.extend(
            {"reason": f"required CORE stage has no event evidence: {stage}"}
            for stage in missing_stages
        )
        classification = classify_languages(all_languages)
        implementation_mode = next(iter(all_modes)) if len(all_modes) == 1 else None
        if implementation_mode == "CPP":
            migration_status = (
                "CPP_PARTIAL" if "python" in all_languages
                else "CPP_CORE_LANGUAGE_CLEAN" if "cpp" in all_languages
                else "CORE_EVIDENCE_INCOMPLETE"
            )
        elif implementation_mode == "HYBRID":
            migration_status = "HYBRID"
        elif implementation_mode == "PYTHON":
            migration_status = "PYTHON"
        else:
            migration_status = None
        if invalid:
            status = "INVALID"
            classification = "UNDETERMINED"
        elif incomplete:
            status = "INCOMPLETE" if all_languages else "LEGACY_NO_TRACE"
        else:
            status = classification
        results.append({
            "implementation_directory": str(directory),
            "classification": classification,
            "implementation_mode": implementation_mode,
            "migration_status": migration_status,
            "status": status,
            "languages": sorted(all_languages),
            "modules": sorted({module for report in reports for module in report.get("modules", [])}),
            "implementation_ids": sorted(implementation_ids),
            "observed_stages": sorted(observed_stages),
            "missing_stages": missing_stages,
            "required_stages": sorted(expected_stages or set()),
            "event_files": reports,
            "execution_graph": bool(execution_nodes),
            "execution_graph_issues": [
                item["reason"] for item in invalid + incomplete
                if isinstance(item, dict) and "reason" in item
            ],
        })
    diagnostics = [
        f"{item['implementation_directory']}: {item['status']}"
        for item in results if item["status"] != item["classification"]
    ]
    if not files:
        diagnostics.append(f"No *.events.jsonl files found under {root}")
        diagnostics.extend(
            f"required CORE stage has no event evidence: {stage}"
            for stage in sorted(expected_stages or set())
        )
    for item in results:
        diagnostics.extend(
            f"{item['implementation_directory']}: {issue}"
            for issue in item.get("execution_graph_issues", [])
        )
        if len(item["implementation_ids"]) > 1 and not item.get("execution_graph"):
            diagnostics.append(
                f"{item['implementation_directory']}: conflicting implementation_id values "
                + ", ".join(item["implementation_ids"])
            )
    return {
        "root": str(root),
        "status": "PASS" if results and all(item["status"] not in {
            "INVALID", "INCOMPLETE", "LEGACY_NO_TRACE"
        } for item in results) else "DIAGNOSTICS_REQUIRED",
        "event_file_count": len(files),
        "implementations": results,
        "diagnostics": diagnostics,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Diagnose runtime implementation languages from *.events.jsonl logs."
    )
    parser.add_argument("root", type=Path, help="Run-output or project directory to scan recursively")
    parser.add_argument("--json", action="store_true", help="Print machine-readable JSON")
    parser.add_argument("--expected-stage", action="append", default=[],
                        help="Required CORE stage; repeat for each stage in the route contract")
    args = parser.parse_args(argv)
    report = scan_implementation_logs(args.root, set(args.expected_stage))
    if args.json:
        print(json.dumps(report, indent=2, ensure_ascii=False))
    else:
        print(f"Implementation detection: {report['status']}")
        print(f"Root: {report['root']}")
        print(f"Event files: {report['event_file_count']}")
        for item in report["implementations"]:
            print(f"- {item['implementation_directory']}: {item['status']} "
                  f"(languages={','.join(item['languages']) or 'none'})")
            for event_file in item["event_files"]:
                for issue in event_file["issues"]:
                    print(f"    DIAGNOSTIC {event_file['path']}: {issue}")
        for diagnostic in report["diagnostics"]:
            print(f"DIAGNOSTIC {diagnostic}")
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
