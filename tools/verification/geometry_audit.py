"""Deterministic static audit for geometry assets and executable mesh cases.

This first-stage auditor checks repository references and implementation declarations.
It does not claim that a geometry generator or mesher has been executed.
"""
from __future__ import annotations

import argparse
import ast
import json
import sys
from pathlib import Path, PureWindowsPath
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
    path = root / "grid/stl/geometry/catalog.json"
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
        provenance = asset.get("provenance", {})
        if not isinstance(provenance, dict):
            issues.append(f"{asset_id}: provenance must be an object")
            provenance = {}
        generators = []
        legacy_generator = provenance.get("generator")
        if legacy_generator is not None:
            generators.append(legacy_generator)
        declared_generators = provenance.get("generators", [])
        if not isinstance(declared_generators, list):
            issues.append(f"{asset_id}: provenance.generators must be an array")
        else:
            generators.extend(declared_generators)
        for index, generator in enumerate(generators):
            if not isinstance(generator, dict):
                issues.append(f"{asset_id}: generator entry {index} must be an object")
                continue
            source = generator.get("source")
            if source:
                _repository_file(root, source, f"{asset_id} generator", issues)
        representations = asset.get("representations", [])
        if not isinstance(representations, list):
            issues.append(f"{asset_id}: representations must be an array")
        else:
            for index, representation in enumerate(representations):
                if not isinstance(representation, dict):
                    issues.append(f"{asset_id}: representation entry {index} must be an object")
                    continue
                representation_path = representation.get("path")
                if (
                    isinstance(representation_path, str)
                    and representation_path
                    and not representation_path.startswith(IGNORED_OUTPUT_PREFIXES)
                ):
                    _repository_file(
                        root, representation_path,
                        f"{asset_id} representation {index}", issues
                    )
        parameter_sets = asset.get("parameter_sets", [])
        if not isinstance(parameter_sets, list):
            issues.append(f"{asset_id}: parameter_sets must be an array")
        else:
            parameter_set_ids: set[str] = set()
            for index, parameter_set in enumerate(parameter_sets):
                if not isinstance(parameter_set, dict):
                    issues.append(f"{asset_id}: parameter_sets entry {index} must be an object")
                    continue
                parameter_set_id = parameter_set.get("id")
                if not isinstance(parameter_set_id, str) or not parameter_set_id.strip():
                    issues.append(f"{asset_id}: parameter_sets entry {index} requires a non-empty id")
                elif parameter_set_id in parameter_set_ids:
                    issues.append(f"{asset_id}: duplicate parameter set id {parameter_set_id}")
                else:
                    parameter_set_ids.add(parameter_set_id)
                parameter_set_path = parameter_set.get("path")
                if parameter_set_path:
                    _repository_file(root, parameter_set_path, f"{asset_id} parameter set {parameter_set_id}", issues)
        for doc in asset.get("tutorials", []):
            if isinstance(doc, str) and not doc.startswith(IGNORED_OUTPUT_PREFIXES):
                _repository_file(root, doc, f"{asset_id} documentation", issues)
        definition = asset.get("definition")
        if not isinstance(definition, dict):
            issues.append(f"{asset_id}: missing definition object")
        elif not isinstance(definition.get("parameters"), dict):
            issues.append(f"{asset_id}: definition.parameters must be an object")
        generation = asset.get("generation")
        if generation is not None:
            if not isinstance(generation, dict):
                issues.append(f"{asset_id}: generation must be an object")
            else:
                surface_mesh = generation.get("surface_mesh")
                if surface_mesh is not None:
                    if not isinstance(surface_mesh, dict):
                        issues.append(f"{asset_id}: generation.surface_mesh must be an object")
                    elif not isinstance(surface_mesh.get("parameters", {}), dict):
                        issues.append(f"{asset_id}: generation.surface_mesh.parameters must be an object")
    return checked


def _repository_directory(root: Path, relative: str, label: str, issues: list[str]) -> Path | None:
    if not isinstance(relative, str) or not relative.strip():
        issues.append(f"{label}: expected a non-empty repository-relative directory")
        return None
    normalized = relative.replace("\\", "/")
    windows_path = PureWindowsPath(normalized)
    candidate_path = Path(normalized)
    if candidate_path.is_absolute() or windows_path.is_absolute() or ".." in candidate_path.parts:
        issues.append(f"{label}: directory must stay inside repository: {relative}")
        return None
    candidate = (root / candidate_path).resolve()
    try:
        candidate.relative_to(root.resolve())
    except ValueError:
        issues.append(f"{label}: directory escapes repository: {relative}")
        return None
    if not candidate.is_dir():
        issues.append(f"{label}: case directory does not exist: {relative}")
        return None
    return candidate



def _supports_cpp_mode(tree: ast.AST) -> bool:
    """Check that a shared Python adapter explicitly dispatches to native C++."""
    declares_both_modes = False
    has_cpp_dispatch = False
    has_subprocess_in_cpp_branch = False
    has_implementation_parameter = False

    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            arguments = node.args.posonlyargs + node.args.args + node.args.kwonlyargs
            if any(argument.arg == "implementation" for argument in arguments):
                has_implementation_parameter = True

        if isinstance(node, ast.Call):
            function = node.func
            if (
                isinstance(function, ast.Attribute)
                and function.attr == "add_argument"
                and any(
                    isinstance(argument, ast.Constant)
                    and argument.value == "--implementation"
                    for argument in node.args
                )
            ):
                choices = next(
                    (keyword.value for keyword in node.keywords if keyword.arg == "choices"),
                    None,
                )
                try:
                    declares_both_modes = {"python", "cpp"}.issubset(
                        set(ast.literal_eval(choices))
                    )
                except (ValueError, TypeError):
                    pass

        if isinstance(node, ast.If):
            test = node.test
            is_cpp_branch = (
                isinstance(test, ast.Compare)
                and isinstance(test.left, ast.Name)
                and test.left.id == "implementation"
                and any(
                    isinstance(value, ast.Constant) and value.value == "cpp"
                    for value in test.comparators
                )
            )
            if is_cpp_branch:
                has_cpp_dispatch = True
                for branch_node in node.body:
                    for descendant in ast.walk(branch_node):
                        if (
                            isinstance(descendant, ast.Call)
                            and isinstance(descendant.func, ast.Attribute)
                            and isinstance(descendant.func.value, ast.Name)
                            and descendant.func.value.id == "subprocess"
                            and descendant.func.attr == "run"
                        ):
                            has_subprocess_in_cpp_branch = True

    return (
        declares_both_modes
        and has_cpp_dispatch
        and has_subprocess_in_cpp_branch
        and has_implementation_parameter
    )

def _audit_case_catalog(
    root: Path, issues: list[str], selected: str | None
) -> tuple[int, int]:
    path = root / "grid/case_catalog.json"
    catalog = _load_json(path, "case catalog", issues)
    if catalog is None:
        return 0, 0
    cases = catalog.get("cases")
    if not isinstance(cases, list):
        issues.append("case catalog: 'cases' must be an array")
        return 0, 0
    _unique_ids(cases, "mesh cases", issues)
    checked = 0
    skipped = 0
    for case in cases:
        if not isinstance(case, dict):
            continue
        case_id = str(case.get("id", "<missing-id>"))
        if selected and selected not in case_id:
            continue

        # The catalog also contains navigation/workflow records that are not
        # directly executable mesh cases. They are intentionally outside this
        # runner audit and must not be reported as missing implementations.
        if "execution" not in case:
            skipped += 1
            continue

        checked += 1
        _repository_directory(root, case.get("directory"), f"{case_id}", issues)
        execution = case.get("execution")
        if not isinstance(execution, dict):
            issues.append(f"{case_id}: execution must be an object")
            continue

        declared = execution.get("implementations")
        explicit_implementations = isinstance(declared, list) and bool(declared)
        if declared is not None and not isinstance(declared, list):
            issues.append(f"{case_id}: execution.implementations must be an array")
            continue
        implementations = declared if explicit_implementations else [execution]
        if explicit_implementations:
            _unique_ids(implementations, f"{case_id} implementations", issues)

        python_scripts: set[str] = set()
        python_runner_trees: dict[str, ast.AST] = {}

        def check_script_runner(kind: Any, script: Any, label: str) -> str | None:
            if kind not in ("python", "hybrid", "cpp"):
                issues.append(f"{case_id}: unsupported {label} implementation kind {kind!r}")
                return None
            resolved = _repository_file(root, script, f"{case_id} {label} runner", issues)
            if resolved is None:
                return None
            normalized = str(script).replace("\\", "/")
            if kind == "python":
                key = normalized.casefold()
                python_scripts.add(key)
                try:
                    python_runner_trees[key] = ast.parse(
                        resolved.read_text(encoding="utf-8"), filename=normalized
                    )
                except (OSError, UnicodeDecodeError, SyntaxError) as error:
                    issues.append(f"{case_id}: invalid Python runner {normalized}: {error}")
            return normalized

        if explicit_implementations and execution.get("script"):
            _repository_file(root, execution.get("script"), f"{case_id} default runner", issues)

        cpp_scripts: list[tuple[str, str]] = []
        declared_kinds: set[str] = set()
        allowed_statuses = {
            "Not Implemented", "Implemented", "Not Verified", "Blocked",
            "Ready", "Not Applicable",
        }
        for implementation in implementations:
            if not isinstance(implementation, dict):
                issues.append(f"{case_id}: implementation entry must be an object")
                continue
            kind = implementation.get("kind", execution.get("kind"))
            status = implementation.get("status", "Implemented")
            implementation_id = str(implementation.get("id", "<unknown>"))
            if kind in ("python", "hybrid", "cpp"):
                declared_kinds.add(kind)
            target_kind = implementation.get("target_kind")
            if target_kind in ("python", "hybrid", "cpp"):
                declared_kinds.add(target_kind)
            if status not in allowed_statuses:
                issues.append(f"{case_id}: implementation {implementation_id} has unsupported status {status!r}")
                continue
            implementation_mode = implementation.get("implementation")
            if implementation_mode is not None and implementation_mode not in {"python", "cpp"}:
                issues.append(
                    f"{case_id}: implementation {implementation_id} declares "
                    f"unsupported script dispatch mode {implementation_mode!r}"
                )
            script = implementation.get("script")
            command = implementation.get("command")
            runner = implementation.get("runner", "script")
            if runner not in ("script", "native_cli"):
                issues.append(f"{case_id}: implementation {implementation_id} has unsupported runner {runner!r}")
                continue
            if status in {"Not Implemented", "Not Applicable"}:
                if script is not None:
                    issues.append(f"{case_id}: {status} implementation {implementation_id} must not declare an executable script")
                if command is not None:
                    issues.append(f"{case_id}: {status} implementation {implementation_id} must not declare an executable command")
                reason = implementation.get("reason")
                if not isinstance(reason, str) or not reason.strip():
                    issues.append(f"{case_id}: {status} implementation {implementation_id} must explain why it is unavailable")
                if kind not in ("python", "hybrid", "cpp"):
                    issues.append(f"{case_id}: unsupported implementation kind {kind!r}")
                continue
            if runner == "native_cli":
                # Runner and kind are independent; the executable may host
                # substantive Python work as part of a Hybrid implementation.
                if script is not None:
                    issues.append(f"{case_id}: native_cli implementation {implementation_id} must not declare a runner script")
                if not isinstance(command, str) or not command or any(not (character.islower() or character.isdigit() or character == "-") for character in command):
                    issues.append(f"{case_id}: native_cli implementation {implementation_id} must declare a valid command")
                    continue
                cli_source = _repository_file(root, "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp", f"{case_id} native C++ CLI dispatch", issues)
                if cli_source is not None and f'"{command}"' not in cli_source.read_text(encoding="utf-8", errors="replace"):
                    issues.append(f"{case_id}: native C++ CLI command {command!r} is not registered in OneFLOW_Geometry_CLI.cpp")
                continue
            if command is not None:
                issues.append(f"{case_id}: script runner implementation {implementation_id} must not declare a native CLI command")
            normalized = check_script_runner(kind, script, implementation_id)
            if normalized is not None and kind == "cpp":
                cpp_scripts.append((implementation_id, normalized))

        required_kinds = case.get("required_implementation_kinds")
        if required_kinds is not None:
            if (
                not isinstance(required_kinds, list)
                or not required_kinds
                or any(kind not in ("python", "hybrid", "cpp") for kind in required_kinds)
                or len(required_kinds) != len(set(required_kinds))
            ):
                issues.append(f"{case_id}: required_implementation_kinds must be a unique python/hybrid/cpp list")
            else:
                missing_kinds = sorted(set(required_kinds) - declared_kinds)
                if missing_kinds:
                    issues.append(
                        f"{case_id}: missing required implementation kinds: "
                        + ", ".join(missing_kinds)
                    )

        for implementation_id, cpp_script in cpp_scripts:
            key = cpp_script.casefold()
            if key in python_scripts and not _supports_cpp_mode(
                python_runner_trees.get(key, ast.Module(body=[], type_ignores=[]))
            ):
                issues.append(
                    f"{case_id}: C++ implementation {implementation_id} shares a Python "
                    f"runner without an explicit --implementation cpp dispatch: {cpp_script}"
                )
    return checked, skipped



def _audit_case_geometry_references(root: Path, issues: list[str]) -> int:
    """Validate the shared Geometry Asset -> Case Catalog reference contract."""
    geometry_path = root / "grid/stl/geometry/catalog.json"
    case_path = root / "grid/case_catalog.json"
    geometry_catalog = _load_json(geometry_path, "geometry catalog", issues)
    case_catalog = _load_json(case_path, "case catalog", issues)
    if geometry_catalog is None or case_catalog is None:
        return 0
    assets = geometry_catalog.get("assets", [])
    cases = case_catalog.get("cases", [])
    asset_ids = {
        asset.get("id") for asset in assets
        if isinstance(asset, dict) and isinstance(asset.get("id"), str)
    }
    checked = 0
    for case in cases:
        if not isinstance(case, dict):
            continue
        directory = case.get("directory", "")
        normalized_directory = (
            directory.replace("\\", "/") if isinstance(directory, str) else ""
        )
        is_stl_geometry_case = normalized_directory.startswith(
            ("grid/stl_to_gmsh/2d/", "grid/stl_to_gmsh/3d/")
        )
        is_mesh_layout_case = (
            normalized_directory.startswith("grid/mesh-layout/")
            or case.get("group") == "Mesh Layout"
        )
        references = case.get("geometry_asset_ids")
        case_id = str(case.get("id", "<missing-id>"))
        if is_mesh_layout_case and references is not None:
            issues.append(
                f"{case_id}: Mesh Layout Cases must not reference the STL geometry asset catalog"
            )
            continue
        if is_stl_geometry_case and references is None:
            issues.append(
                f"{case_id}: STL-to-Gmsh geometry Case must declare geometry_asset_ids"
            )
            continue
        if references is None:
            continue
        if not isinstance(references, list) or not references:
            issues.append(f"{case_id}: geometry_asset_ids must be a non-empty array")
            continue
        if any(not isinstance(item, str) or not item.strip() for item in references):
            issues.append(f"{case_id}: geometry_asset_ids entries must be non-empty strings")
            continue
        if len(references) != len(set(references)):
            issues.append(f"{case_id}: geometry_asset_ids contains duplicate references")
        for asset_id in references:
            checked += 1
            if asset_id not in asset_ids:
                issues.append(
                    f"{case_id}: references unknown geometry asset {asset_id!r}"
                )
    return checked


def audit_repository(repository_root: Path, geometry: str | None = None) -> dict[str, Any]:
    """Return a stable, machine-readable static audit result."""
    root = Path(repository_root).resolve()
    issues: list[str] = []
    asset_count = _audit_asset_catalog(root, issues, geometry)
    case_count, cases_skipped = _audit_case_catalog(root, issues, geometry)
    geometry_references_checked = _audit_case_geometry_references(root, issues)
    return {
        "schema": "oneflow.geometry-audit",
        "version": 1,
        "repository": str(root),
        "scope": "static",
        "summary": {
            "assets_checked": asset_count,
            "cases_checked": case_count,
            "cases_skipped_without_execution": cases_skipped,
            "geometry_references_checked": geometry_references_checked,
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
        rendered = json.dumps(report, indent=2, ensure_ascii=False) + "\n"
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
        rendered = "\n".join(lines) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered, encoding="utf-8")
    else:
        sys.stdout.write(rendered)
    return 1 if report["issues"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
