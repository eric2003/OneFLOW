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


def _has_case_id_status_tuple_branch(source: str, function_name: str) -> bool:
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return True
    for function in ast.walk(tree):
        if isinstance(function, (ast.FunctionDef, ast.AsyncFunctionDef)) and function.name == function_name:
            for branch in ast.walk(function):
                if not isinstance(branch, ast.If):
                    continue
                for comparison in ast.walk(branch.test):
                    if (
                        isinstance(comparison, ast.Compare)
                        and isinstance(comparison.left, ast.Name)
                        and comparison.left.id == "case_id"
                        and any(isinstance(operator, ast.In) for operator in comparison.ops)
                        and any(isinstance(value, (ast.Tuple, ast.List)) for value in comparison.comparators)
                    ):
                        return True
    return False


def _has_legacy_status_access(source: str) -> bool:
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return True
    implementation_names = {"cpp", "hybrid", "implementation", "variant"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Subscript) and isinstance(node.value, ast.Name):
            if (
                node.value.id in implementation_names
                and isinstance(node.slice, ast.Constant)
                and node.slice.value == "status"
            ):
                return True
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            if (
                isinstance(node.func.value, ast.Name)
                and node.func.value.id in implementation_names
                and node.func.attr == "get"
                and node.args
                and isinstance(node.args[0], ast.Constant)
                and node.args[0].value == "status"
            ):
                return True
    return False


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
        test_function = "test_crawford_routes_are_registered_for_all_languages_in_route_order"
        if not {"implementation_status", "verification_status"} <= keys:
            issues.append("Crawford GUI status test must derive both status dimensions from the Case Catalog rather than maintain a route-specific status list")
        if not _function_calls(test_source, "format_implementation_label", test_function):
            issues.append("Crawford GUI status test must use the shared status formatter")
        if _has_case_id_status_tuple_branch(test_source, test_function):
            issues.append("Crawford GUI status test must not maintain a route-ID-to-status mapping")
        if _has_legacy_status_access(test_source):
            issues.append("Mesh Validation tests must not read the legacy combined implementation status field")
    repository_test_path = root / "tools/oneflow_gui/test_case_repository.py"
    try:
        repository_test_source = repository_test_path.read_text(encoding="utf-8")
    except OSError as error:
        issues.append(f"Case repository test source is unavailable: {error}")
    else:
        repository_keys = _function_string_keys(
            repository_test_source,
            "test_multi_implementation_case_loads_without_case_level_script",
        )
        if not {"implementation_status", "verification_status"} <= repository_keys:
            issues.append(
                "Case repository multi-implementation fixture must declare both "
                "implementation_status and verification_status"
            )
    occ_route_test_path = root / "grid/tests/python/stl_to_gmsh/test_y_junction_occ_to_stl.py"
    try:
        occ_route_test_source = occ_route_test_path.read_text(encoding="utf-8")
    except OSError as error:
        issues.append(f"Crawford OCC-to-STL status test source is unavailable: {error}")
    else:
        occ_test_function = "test_python_option_is_selectable_and_catalog_marks_it_implemented"
        occ_test_keys = _function_string_keys(occ_route_test_source, occ_test_function)
        if not {"implementation_status", "verification_status"} <= occ_test_keys:
            issues.append("Crawford OCC-to-STL GUI option test must read both status dimensions from the Case Catalog")
        if not _function_calls(occ_route_test_source, "format_implementation_label", occ_test_function):
            issues.append("Crawford OCC-to-STL GUI option test must derive its expected label from the shared status formatter")
    return tuple(dict.fromkeys(issues))
