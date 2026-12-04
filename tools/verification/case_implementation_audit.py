"""Static audit for explicit Case implementation selection."""
from __future__ import annotations

import argparse
import ast
import json
from pathlib import Path
from typing import Any


def _catalog_issues(catalog: dict[str, Any]) -> list[str]:
    issues: list[str] = []
    for section in ("cases", "mesh_validation_inputs"):
        entries = catalog.get(section, [])
        if not isinstance(entries, list):
            issues.append(f"catalog {section} must be an array")
            continue
        for entry in entries:
            if not isinstance(entry, dict):
                continue
            implementations = (entry.get("execution") or {}).get("implementations", [])
            if not isinstance(implementations, list) or len(implementations) < 2:
                continue
            defaults = [
                item.get("id", "<unknown>")
                for item in implementations
                if isinstance(item, dict) and item.get("default") is True
            ]
            if defaults:
                issues.append(
                    f"{entry.get('id', '<unknown>')}: multi-implementation Case "
                    f"must not declare default implementation(s): {', '.join(defaults)}"
                )
    return issues


def _selection_source_issues(path: str, source: str) -> list[str]:
    issues: list[str] = []
    try:
        tree = ast.parse(source, filename=path)
    except SyntaxError as error:
        return [f"{path}: Python syntax error: {error}"]
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Subscript)
            and isinstance(node.value, ast.Name)
            and node.value.id == "choices"
            and isinstance(node.slice, ast.Constant)
            and node.slice.value == 0
        ):
            issues.append(
                f"{path}:{node.lineno}: choices[0] is an implicit implementation fallback"
            )
        if isinstance(node, ast.BoolOp) and isinstance(node.op, ast.Or):
            names = {child.id for child in ast.walk(node) if isinstance(child, ast.Name)}
            attributes = {
                child.attr for child in ast.walk(node) if isinstance(child, ast.Attribute)
            }
            if "implementation_id" in names and "default_implementation" in attributes:
                issues.append(
                    f"{path}:{node.lineno}: implementation_id must not fall back to default_implementation"
                )
    return issues


def _function_uses_resolver(source: str, function_name: str) -> bool:
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return False
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name == function_name:
            return any(
                isinstance(call, ast.Call)
                and isinstance(call.func, ast.Name)
                and call.func.id == "resolve_case_implementation"
                for call in ast.walk(node)
            )
    return False


def audit_repository(repository_root: Path) -> dict[str, Any]:
    root = Path(repository_root).resolve()
    issues: list[str] = []
    try:
        catalog = json.loads(
            (root / "grid/case_catalog.json").read_text(encoding="utf-8")
        )
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as error:
        catalog = {}
        issues.append(f"cannot read Case catalog: {error}")
    if isinstance(catalog, dict):
        issues.extend(_catalog_issues(catalog))
    else:
        issues.append("Case catalog root must be an object")

    source_paths = (
        root / "tools/oneflow_gui/case_repository.py",
        root / "tools/oneflow_gui/mesh_validation.py",
        root / "tools/oneflow_gui/test_dialog.py",
    )
    source_text: dict[str, str] = {}
    for path in source_paths:
        relative = path.relative_to(root).as_posix()
        try:
            source = path.read_text(encoding="utf-8")
        except OSError as error:
            issues.append(f"cannot read {relative}: {error}")
            continue
        source_text[relative] = source
        issues.extend(_selection_source_issues(relative, source))

    required_functions = {
        "tools/oneflow_gui/case_repository.py": ("build_case_command",),
        "tools/oneflow_gui/mesh_validation.py": (
            "_resolve_mesh_execution", "mesh_validation_workspace",
        ),
    }
    for relative, names in required_functions.items():
        source = source_text.get(relative, "")
        for name in names:
            if not _function_uses_resolver(source, name):
                issues.append(f"{relative}: {name} must use resolve_case_implementation")

    unique = sorted(set(issues))
    return {
        "schema": "oneflow.case-implementation-audit",
        "version": 1,
        "summary": {"issue_count": len(unique), "status": "FAIL" if unique else "PASS"},
        "issues": unique,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repository-root", type=Path,
        default=Path(__file__).resolve().parents[2],
    )
    parser.add_argument("--format", choices=("text", "json"), default="text")
    args = parser.parse_args(argv)
    report = audit_repository(args.repository_root)
    if args.format == "json":
        print(json.dumps(report, indent=2, ensure_ascii=False))
    else:
        print("OneFLOW Case Implementation Audit")
        print(f"Status: {report['summary']['status']}")
        print(f"Issues: {report['summary']['issue_count']}")
        for issue in report["issues"]:
            print(f"  FAIL: {issue}")
    return 1 if report["issues"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
