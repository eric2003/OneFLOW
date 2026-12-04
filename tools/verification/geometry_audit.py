"""Deterministic static audit for geometry assets and executable mesh cases.

This first-stage auditor checks repository references and implementation declarations.
It does not claim that a geometry generator or mesher has been executed.
"""
from __future__ import annotations

import argparse
import ast
import json
import sys
from pathlib import Path
from typing import Any


IGNORED_OUTPUT_PREFIXES = ("~/.oneflow/",)


def _load_json(path: Path, label: str, issues: list[str]) -> dict[str, Any] | None:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as error:
        issues.append(f"{label}: cannot read valid JSON at {path}: {error}")
        return None
    if not isinstance(value, dict):
        issues.append(f"{label}: root must be a JSON object: {path}")
        return None
    return value


def _repository_file(root: Path, relative: str, label: str, issues: list[str]) -> Path | None:
    if not isinstance(relative, str) or not relative.strip():
        issues.append(f"{label}: expected a non-empty repository-relative path")
        return None
    candidate = (root / relative).resolve()
    try:
        candidate.relative_to(root)
    except ValueError:
        issues.append(f"{label}: path escapes repository: {relative}")
        return None
    if not candidate.is_file():
        issues.append(f"{label}: referenced file does not exist: {relative}")
        return None
    return candidate


def _unique_ids(items: list[Any], label: str, issues: list[str]) -> None:
    seen: set[str] = set()
    for index, item in enumerate(items):
        if not isinstance(item, dict):
            issues.append(f"{label}[{index}]: entry must be an object")
            continue
        identity = item.get("id")
        if not isinstance(identity, str) or not identity.strip():
            issues.append(f"{label}[{index}]: missing non-empty id")
        elif identity in seen:
            issues.append(f"{label}: duplicate id {identity}")
        else:
            seen.add(identity)


def _audit_asset_catalog(root: Path, issues: list[str], selected: str | None) -> int:
    path = root / "grid/geometry/catalog.json"
    catalog = _load_json(path, "geometry catalog", issues)
    if catalog is None:
        return 0
    assets = catalog.get("assets")
    if not isinstance(assets, list):
        issues.append("geometry catalog: 'assets' must be an array")
        return 0
    _unique_ids(assets, "geometry assets", issues)
    checked = 0
    for asset in assets:
        if not isinstance(asset, dict):
            continue
        asset_id = str(asset.get("id", "<missing-id>"))
        if selected and selected not in asset_id:
            continue
        checked += 1
        generator = asset.get("provenance", {}).get("generator", {})
        source = generator.get("source") if isinstance(generator, dict) else None
        if source:
            _repository_file(root, source, f"{asset_id} generator", issues)
        for doc in asset.get("tutorials", []):
            if isinstance(doc, str) and not doc.startswith(IGNORED_OUTPUT_PREFIXES):
                _repository_file(root, doc, f"{asset_id} documentation", issues)
        definition = asset.get("definition")
        if not isinstance(definition, dict):
            issues.append(f"{asset_id}: missing definition object")
        elif not isinstance(definition.get("parameters"), dict):
            issues.append(f"{asset_id}: definition.parameters must be an object")
    return checked


def _audit_case_catalog(root: Path, issues: list[str], selected: str | None) -> int:
    path = root / "grid/case_catalog.json"
    catalog = _load_json(path, "case catalog", issues)
    if catalog is None:
        return 0
    cases = catalog.get("cases")
    if not isinstance(cases, list):
        issues.append("case catalog: 'cases' must be an array")
        return 0
    _unique_ids(cases, "mesh cases", issues)
    checked = 0
    for case in cases:
        if not isinstance(case, dict):
            continue
        case_id = str(case.get("id", "<missing-id>"))
        if selected and selected not in case_id:
            continue
        checked += 1
        directory = case.get("directory")
        if not isinstance(directory, str) or not (root / directory).is_dir():
            issues.append(f"{case_id}: case directory does not exist: {directory!r}")
        execution = case.get("execution")
        if not isinstance(execution, dict):
            issues.append(f"{case_id}: execution must be an object")
            continue
        implementations = execution.get("implementations")
        if not isinstance(implementations, list) or not implementations:
            implementations = [execution]
        _unique_ids(implementations, f"{case_id} implementations", issues)
        python_scripts: set[str] = set()
        for implementation in implementations:
            if not isinstance(implementation, dict):
                continue
            kind = implementation.get("kind", execution.get("kind"))
            script = implementation.get("script")
            if kind not in ("python", "cpp"):
                issues.append(f"{case_id}: unsupported implementation kind {kind!r}")
                continue
            resolved = _repository_file(
                root, script, f"{case_id} {kind} runner", issues
            )
            if resolved is None:
                continue
            normalized = str(script).replace("\\", "/")
            if kind == "python":
                python_scripts.add(normalized)
                try:
                    ast.parse(resolved.read_text(encoding="utf-8"), filename=normalized)
                except (OSError, UnicodeDecodeError, SyntaxError) as error:
                    issues.append(f"{case_id}: invalid Python runner {normalized}: {error}")
        for implementation in implementations:
            if not isinstance(implementation, dict) or implementation.get("kind") != "cpp":
                continue
            cpp_script = str(implementation.get("script", "")).replace("\\", "/")
            if cpp_script in python_scripts:
                issues.append(
                    f"{case_id}: C++ implementation {implementation.get('id', '<unknown>')} "
                    f"points to the same runner as a Python implementation: {cpp_script}"
                )
    return checked


def audit_repository(repository_root: Path, geometry: str | None = None) -> dict[str, Any]:
    """Return a stable, machine-readable static audit result."""
    root = Path(repository_root).resolve()
    issues: list[str] = []
    asset_count = _audit_asset_catalog(root, issues, geometry)
    case_count = _audit_case_catalog(root, issues, geometry)
    return {
        "schema": "oneflow.geometry-audit",
        "version": 1,
        "repository": str(root),
        "scope": "static",
        "summary": {
            "assets_checked": asset_count,
            "cases_checked": case_count,
            "issue_count": len(issues),
            "status": "FAIL" if issues else "PASS",
        },
        "issues": sorted(set(issues)),
        "limitations": [
            "Static audit does not execute Python geometry generators or C++ binaries.",
            "C++ command registration and CMake target tracing are reserved for the next audit layer.",
            "A present runner is not evidence that its geometry or mesh output is numerically valid.",
        ],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository-root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--geometry", help="only audit assets/cases whose IDs contain this text")
    parser.add_argument("--format", choices=("text", "json"), default="text")
    parser.add_argument("--output", type=Path, help="write report to this path")
    args = parser.parse_args(argv)
    report = audit_repository(args.repository_root, args.geometry)
    if args.format == "json":
        rendered = json.dumps(report, indent=2, ensure_ascii=False) + "\\n"
    else:
        summary = report["summary"]
        lines = [
            "OneFLOW Geometry Audit (static)",
            f"Status: {summary['status']}",
            f"Assets checked: {summary['assets_checked']}",
            f"Cases checked: {summary['cases_checked']}",
            f"Issues: {summary['issue_count']}",
        ]
        lines.extend(f"  FAIL: {item}" for item in report["issues"])
        rendered = "\\n".join(lines) + "\\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered, encoding="utf-8")
    else:
        sys.stdout.write(rendered)
    return 1 if report["issues"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
