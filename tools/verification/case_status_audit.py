"""Preflight audit for independent Case implementation and verification status."""
from __future__ import annotations
import ast
from pathlib import Path
from tools.implementation_status import implementation_status_issues
from tools.mesh_cases import load_repository_catalog


def _function_calls(source: str, function_name: str, caller_name: str) -> bool:
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return False
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name == caller_name:
            return any(
                isinstance(call, ast.Call)
                and ((isinstance(call.func, ast.Name) and call.func.id == function_name)
                     or (isinstance(call.func, ast.Attribute) and call.func.attr == function_name))
                for call in ast.walk(node)
            )
    return False


def _function_string_keys(source: str, function_name: str) -> set[str]:
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name == function_name:
            return {item.value for item in ast.walk(node)
                    if isinstance(item, ast.Constant) and isinstance(item.value, str)}
    return set()


def audit_case_status_contract(repository_root: Path) -> tuple[str, ...]:
    """Check catalog status pairs and ensure GUI/test status flow remains catalog-driven."""
    root = Path(repository_root).resolve()
    issues: list[str] = []
    try:
        catalog = load_repository_catalog(root)
    except (OSError, ValueError, TypeError) as error:
        return (f"Case status catalog could not be loaded: {error}",)
    for section in ("cases", "mesh_validation_inputs"):
        entries = catalog.get(section, [])
        if not isinstance(entries, list):
            issues.append(f"Case status catalog {section} must be an array")
            continue
        for entry in entries:
            if not isinstance(entry, dict):
                continue
            case_id = str(entry.get("id", "<unknown>"))
            implementations = (entry.get("execution") or {}).get("implementations", [])
            if not isinstance(implementations, list):
                continue
            for implementation in implementations:
                if isinstance(implementation, dict):
                    implementation_id = str(implementation.get("id", "<unknown>"))
                    issues.extend(implementation_status_issues(
                        implementation, f"{case_id}/{implementation_id}"
                    ))
    gui_path = root / "tools/oneflow_gui/mesh_validation.py"
    try:
        gui_source = gui_path.read_text(encoding="utf-8")
    except OSError as error:
        issues.append(f"Case status GUI source is unavailable: {error}")
    else:
        if not _function_calls(gui_source, "format_implementation_label", "mesh_case_implementation_options"):
            issues.append("Mesh Validation GUI must format implementation labels from the shared implementation/verification status model")
    test_path = root / "tools/oneflow_gui/test_mesh_validation.py"
    try:
        test_source = test_path.read_text(encoding="utf-8")
    except OSError as error:
        issues.append(f"Case status GUI test source is unavailable: {error}")
    else:
        keys = _function_string_keys(test_source, "test_crawford_routes_are_registered_for_all_languages_in_route_order")
        if not {"implementation_status", "verification_status"} <= keys:
            issues.append("Crawford GUI status test must derive both status dimensions from the Case Catalog rather than maintain a route-specific status list")
    return tuple(dict.fromkeys(issues))
