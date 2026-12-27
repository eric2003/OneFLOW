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
            if not isinstance(implementations, list):
                continue
            implementation_id_prefixes = (
                "stl_to_gmsh_pipe_tee_circular_duct_",
                "stl_to_gmsh_rectangular_straight_diffuser_",
            )
            requires_work_languages = str(entry.get("id", "")).startswith(
                implementation_id_prefixes
            ) or (
                entry.get("benchmark_family") == "pipe_y_junction"
                and entry.get("geometry_variant") == "crawford_2005_60_degree"
            )
            for implementation in implementations:
                if not isinstance(implementation, dict):
                    continue
                languages = implementation.get("work_languages")
                implementation_id = implementation.get("id", "<unknown>")
                if languages is None:
                    if requires_work_languages:
                        issues.append(
                            f"{entry.get('id', '<unknown>')}/{implementation_id}: "
                            "work_languages is required to describe the CORE language inventory"
                        )
                elif (
                    not isinstance(languages, list)
                    or not languages
                    or not all(
                        isinstance(language, str) and language in {"python", "cpp"}
                        for language in languages
                    )
                    or len(set(languages)) != len(languages)
                ):
                    issues.append(
                        f"{entry.get('id', '<unknown>')}/{implementation_id}: "
                        "work_languages must be a non-empty unique list containing only python/cpp"
                    )
                elif set(languages) not in ({"python"}, {"cpp"}, {"python", "cpp"}):
                    issues.append(
                        f"{entry.get('id', '<unknown>')}/{implementation_id}: "
                        f"unsupported work_languages combination: {languages}"
                    )
                elif (
                    entry.get("benchmark_family") == "pipe_y_junction"
                    and entry.get("geometry_variant") == "crawford_2005_60_degree"
                ):
                    expected_languages = {
                        "python": {"python"},
                        "hybrid": {"python", "cpp"},
                        "cpp": {"cpp"},
                    }.get(implementation.get("kind"))
                    if expected_languages is not None and set(languages) != expected_languages:
                        issues.append(
                            f"{entry.get('id', '<unknown>')}/{implementation_id}: "
                            f"{implementation.get('kind')} CORE must declare exactly "
                            f"{sorted(expected_languages)} in work_languages; got {sorted(set(languages))}"
                        )

                target_kind = implementation.get("target_kind")
                if target_kind is not None and target_kind not in {"python", "hybrid", "cpp"}:
                    issues.append(
                        f"{entry.get('id', '<unknown>')}/{implementation_id}: "
                        f"unsupported target_kind: {target_kind!r}"
                    )
                workspace_component = implementation.get("workspace_component")
                expected_component = target_kind or implementation.get("kind")
                if target_kind is not None and workspace_component is None:
                    issues.append(
                        f"{entry.get('id', '<unknown>')}/{implementation_id}: "
                        "workspace_component is required when target_kind is declared"
                    )
                elif workspace_component is not None:
                    if workspace_component not in {"python", "hybrid", "cpp"}:
                        issues.append(
                            f"{entry.get('id', '<unknown>')}/{implementation_id}: "
                            f"unsupported workspace_component: {workspace_component!r}"
                        )
                    elif workspace_component != expected_component:
                        issues.append(
                            f"{entry.get('id', '<unknown>')}/{implementation_id}: "
                            f"workspace_component={workspace_component!r}; "
                            f"expected target workspace {expected_component!r}"
                        )
            if len(implementations) < 2:
                continue
            defaults = [
                item.get("id", "<unknown>")
                for item in implementations
                if isinstance(item, dict) and item.get("default") is True
            ]
            legacy_default = (entry.get("execution") or {}).get("default_implementation")
            if defaults or legacy_default is not None:
                declared = [*defaults]
                if legacy_default is not None:
                    declared.append(str(legacy_default))
                issues.append(
                    f"{entry.get('id', '<unknown>')}: multi-implementation Case "
                    f"must not declare default implementation(s): {', '.join(declared)}"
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
            and node.value.id in {"choices", "implementations", "variants"}
            and isinstance(node.slice, ast.Constant)
            and node.slice.value == 0
        ):
            issues.append(
                f"{path}:{node.lineno}: {node.value.id}[0] is an implicit implementation-order dependency"
            )
        if isinstance(node, ast.BoolOp) and isinstance(node.op, ast.Or):
            names = {child.id for child in ast.walk(node) if isinstance(child, ast.Name)}
            attributes = {
                child.attr for child in ast.walk(node) if isinstance(child, ast.Attribute)
            }
            constants = {
                child.value for child in ast.walk(node)
                if isinstance(child, ast.Constant) and isinstance(child.value, str)
            }
            if (
                "implementation_id" in names
                and ("default_implementation" in attributes or "default" in constants)
            ):
                issues.append(
                    f"{path}:{node.lineno}: implementation_id must not fall back to default_implementation (catalog default)"
                )
        if isinstance(node, ast.Compare) and any(
            isinstance(value, ast.Constant) and value.value is True
            for value in node.comparators
        ):
            left = node.left
            if (
                isinstance(left, ast.Call)
                and isinstance(left.func, ast.Attribute)
                and left.func.attr == "get"
                and left.args
                and isinstance(left.args[0], ast.Constant)
                and left.args[0].value == "default"
            ):
                issues.append(
                    f"{path}:{node.lineno}: execution/report code must not re-select a catalog default"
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


def _function_forwards_parameter(
    source: str,
    function_name: str,
    callee_name: str,
    parameter_name: str,
    positional_index: int,
) -> bool:
    """Check that a caller forwards its implementation ID to a named helper."""
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return False
    for function in ast.walk(tree):
        if not isinstance(function, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        if function.name != function_name:
            continue
        for call in ast.walk(function):
            if not isinstance(call, ast.Call):
                continue
            called_name = (
                call.func.id if isinstance(call.func, ast.Name)
                else call.func.attr if isinstance(call.func, ast.Attribute)
                else None
            )
            if called_name != callee_name:
                continue
            def is_parameter_reference(value: ast.expr) -> bool:
                return (
                    isinstance(value, ast.Name) and value.id == parameter_name
                ) or (
                    isinstance(value, ast.Attribute) and value.attr == parameter_name
                )
            if any(
                keyword.arg == parameter_name and is_parameter_reference(keyword.value)
                for keyword in call.keywords
            ):
                return True
            if (
                len(call.args) > positional_index
                and is_parameter_reference(call.args[positional_index])
            ):
                return True
    return False


def _call_has_keyword_expression(
    source: str, function_name: str, callee_name: str,
    keyword_name: str, expression_fragment: str,
) -> bool:
    """Check a boundary call forwards the selected value from its GUI state."""
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return False
    for function in ast.walk(tree):
        if not isinstance(function, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        if function.name != function_name:
            continue
        for call in ast.walk(function):
            if not isinstance(call, ast.Call):
                continue
            called_name = (
                call.func.id if isinstance(call.func, ast.Name)
                else call.func.attr if isinstance(call.func, ast.Attribute)
                else None
            )
            if called_name != callee_name:
                continue
            for keyword in call.keywords:
                if keyword.arg == keyword_name:
                    if expression_fragment in ast.unparse(keyword.value):
                        return True
    return False


def _function_passes_cli_option(
    source: str, function_name: str, option: str, variable_name: str,
) -> bool:
    """Check a CLI argument vector carries the selected implementation ID."""
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return False
    for function in ast.walk(tree):
        if not isinstance(function, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        if function.name != function_name:
            continue
        for call in ast.walk(function):
            if not isinstance(call, ast.Call):
                continue
            if not isinstance(call.func, ast.Attribute) or call.func.attr != "extend":
                continue
            if not call.args or not isinstance(call.args[0], (ast.List, ast.Tuple)):
                continue
            values = call.args[0].elts
            if (
                len(values) >= 2
                and isinstance(values[0], ast.Constant)
                and values[0].value == option
                and isinstance(values[1], ast.Name)
                and values[1].id == variable_name
            ):
                return True
    return False


def _function_reports_resolved_implementation_id(source: str) -> bool:
    """Require the run report to record the resolver's actual selection."""
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return False
    for function in ast.walk(tree):
        if not isinstance(function, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        if function.name != "run_mesh_validation":
            continue
        for node in ast.walk(function):
            if not isinstance(node, ast.Dict):
                continue
            for key, value in zip(node.keys, node.values):
                if not (
                    isinstance(key, ast.Constant)
                    and key.value == "geometry_implementation_id"
                    and isinstance(value, ast.Call)
                    and isinstance(value.func, ast.Attribute)
                    and value.func.attr == "get"
                    and isinstance(value.func.value, ast.Name)
                    and value.func.value.id == "mesh_execution"
                    and value.args
                    and isinstance(value.args[0], ast.Constant)
                    and value.args[0].value == "_resolved_implementation_id"
                ):
                    continue
                return True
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
        root / "tools/oneflow_gui/mesh_validation_dialog.py",
        root / "tools/mesh_cases.py",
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

    required_resolver_edges = (
        ("tools/oneflow_gui/case_repository.py", "build_case_command",
         "resolve_case_implementation", "implementation_id", 2),
        ("tools/oneflow_gui/mesh_validation.py", "_resolve_mesh_execution",
         "resolve_case_implementation", "implementation_id", 2),
        ("tools/oneflow_gui/mesh_validation.py", "mesh_validation_workspace",
         "resolve_case_implementation", "implementation_id", 2),
    )
    for relative, caller, callee, parameter, index in required_resolver_edges:
        source = source_text.get(relative, "")
        if not _function_forwards_parameter(source, caller, callee, parameter, index):
            issues.append(
                f"{relative}: {caller} must forward {parameter} to {callee}"
            )

    required_forwarding_edges = (
        ("tools/oneflow_gui/mesh_validation.py", "mesh_case_requires_oneflow_executable",
         "build_mesh_validation_cases", "implementation_id", 3),
        ("tools/oneflow_gui/mesh_validation.py", "mesh_case_requires_oneflow_executable",
         "_resolve_mesh_execution", "implementation_id", 1),
        ("tools/oneflow_gui/mesh_validation.py", "build_mesh_validation_cases",
         "_resolve_mesh_execution", "implementation_id", 1),
        ("tools/oneflow_gui/mesh_validation.py", "_mesh_case_command",
         "_resolve_mesh_execution", "implementation_id", 1),
        ("tools/oneflow_gui/mesh_validation.py", "run_mesh_validation",
         "_resolve_mesh_execution", "implementation_id", 1),
        ("tools/oneflow_gui/mesh_validation.py", "run_mesh_validation",
         "mesh_validation_workspace", "implementation_id", 3),
    )
    for relative, caller, callee, parameter, index in required_forwarding_edges:
        source = source_text.get(relative, "")
        if not _function_forwards_parameter(source, caller, callee, parameter, index):
            issues.append(
                f"{relative}: {caller} drops {parameter} when calling {callee}"
            )

    additional_forwarding_edges = (
        ("tools/oneflow_gui/mesh_validation_dialog.py", "_start",
         "mesh_case_requires_oneflow_executable", "implementation_id", 2),
        ("tools/oneflow_gui/mesh_validation.py", "main",
         "run_mesh_validation", "implementation_id", 9),
    )
    for relative, caller, callee, parameter, index in additional_forwarding_edges:
        source = source_text.get(relative, "")
        if not _function_forwards_parameter(source, caller, callee, parameter, index):
            issues.append(
                f"{relative}: {caller} drops {parameter} when calling {callee}"
            )

    dialog_source = source_text.get("tools/oneflow_gui/mesh_validation_dialog.py", "")
    if not _function_passes_cli_option(
        dialog_source, "_start", "--implementation-id", "implementation_id"
    ):
        issues.append(
            "tools/oneflow_gui/mesh_validation_dialog.py: _start must pass the "
            "selected implementation ID to the Mesh Validation CLI"
        )

    mesh_source = source_text.get("tools/oneflow_gui/mesh_validation.py", "")
    if not _function_reports_resolved_implementation_id(mesh_source):
        issues.append(
            "tools/oneflow_gui/mesh_validation.py: run_mesh_validation must record "
            "the resolved geometry implementation ID in its run report"
        )

    gui_source = source_text.get("tools/oneflow_gui/test_dialog.py", "")
    if not _call_has_keyword_expression(
        gui_source, "_launch_database_cases", "build_case_command",
        "implementation_id", "_selected_implementation_by_case",
    ):
        issues.append(
            "tools/oneflow_gui/test_dialog.py: Development Tests must forward the "
            "selected implementation ID to build_case_command"
        )

    scanned_roots = (
        root / "tools/oneflow_gui",
        root / "grid/stl_to_gmsh",
    )
    scanned_python_files = 0
    for source_root in scanned_roots:
        if not source_root.is_dir():
            continue
        for path in source_root.rglob("*.py"):
            if path.name.startswith("test_") or path.name == "implementation_selection.py":
                continue
            try:
                source = path.read_text(encoding="utf-8")
            except (OSError, UnicodeDecodeError):
                continue
            scanned_python_files += 1
            issues.extend(
                _selection_source_issues(path.relative_to(root).as_posix(), source)
            )

    unique = sorted(set(issues))
    return {
        "schema": "oneflow.case-implementation-audit",
        "version": 1,
        "summary": {
            "issue_count": len(unique),
            "python_files_scanned": scanned_python_files,
            "status": "FAIL" if unique else "PASS",
        },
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
