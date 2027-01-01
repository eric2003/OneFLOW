"""Repository-wide static inventory of geometry implementation completeness."""
from __future__ import annotations
import argparse
import ast
import json
import sys
from pathlib import Path
from typing import Any

_REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
if str(_REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPOSITORY_ROOT))

from tools.oneflow_gui.path_utils import is_path_within, relative_path_within

try:
    from .geometry_compatibility_policy import (
        implementation_is_legacy, is_exempt, cpp_migration_is_exempt, load_geometry_compatibility_policy,
    )
except ImportError:  # Direct script execution from tools/verification.
    from geometry_compatibility_policy import (
        implementation_is_legacy, is_exempt, cpp_migration_is_exempt, load_geometry_compatibility_policy,
    )

GEOMETRY_CASE_PREFIX = "grid/stl_to_gmsh/3d/"
NATIVE_DISPATCH_MARKERS = (
    "OneFLOW_Geometry_CLI", "run_pipe_geometry_case", "ONEFLOW_GEOMETRY_EXECUTABLE",
    "geometry_cli", "discover_geometry_executable", "use_cpp_geometry=True",
    "use_cpp_core=True",
)

def _read_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError(f"cannot read {path}: {error}") from error
    if not isinstance(value, dict):
        raise ValueError(f"expected JSON object in {path}")
    return value

def _repo_file(root: Path, relative: Any) -> Path | None:
    if not isinstance(relative, str) or not relative.strip():
        return None
    candidate = (root / relative.replace("\\", "/")).resolve()
    try:
        relative_path_within(candidate, root)
    except ValueError:
        return None
    return candidate if candidate.is_file() else None

def _native_kernel_status(root: Path) -> dict[str, Any]:
    """Inspect the shared geometry kernel without naming individual geometries."""
    required_files = (
        "codes/geometry/core/include/GridTypes.h",
        "codes/geometry/core/src/GridTypes.cpp",
        "codes/geometry/gmsh/include/GmshMeshReader.h",
        "codes/geometry/gmsh/src/GmshMeshReader.cpp",
        "codes/geometry/gmsh/include/NativeVolumeMeshPipeline.h",
        "codes/geometry/gmsh/src/NativeVolumeMeshPipeline.cpp",
        "codes/geometry/stl/include/StlSurfaceSweep.h",
        "codes/geometry/stl/src/StlSurfaceSweep.cpp",
        "codes/geometry/stl/include/StlSurfaceCut.h",
        "codes/geometry/stl/src/StlSurfaceCut.cpp",
        "codes/geometry/constructors/include/PipeGeometryConstructors.h",
        "codes/geometry/constructors/src/PipeGeometryConstructors.cpp",
        "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp",
    )
    missing = [item for item in required_files if not (root / item).is_file()]
    cmake_path = root / "codes/CMakeLists.txt"
    cmake_text = cmake_path.read_text(encoding="utf-8-sig") if cmake_path.is_file() else ""
    cli_directory = root / "tools/geometry_cli"
    cli_sources = sorted(cli_directory.glob("*.cpp")) if cli_directory.is_dir() else []
    cli_text = "\n".join(
        path.read_text(encoding="utf-8", errors="replace")
        for path in cli_sources
    )

    source_directories = (
        root / "codes/geometry/core/src",
        root / "codes/geometry/gmsh/src",
        root / "codes/geometry/stl/src",
        root / "codes/geometry/constructors/src",
    )
    kernel_sources = sorted(
        source for directory in source_directories if directory.is_dir()
        for source in directory.rglob("*.cpp")
    )
    discovered_source_roots = (
        (root / "codes/geometry/core/src").resolve(),
        (root / "codes/geometry/gmsh/src").resolve(),
    )
    unregistered_sources = [
        relative_path_within(source, root).as_posix()
        for source in [*kernel_sources, *cli_sources]
        if source.name not in cmake_text
        and not any(
            source.resolve().as_posix().startswith(directory.as_posix() + "/")
            for directory in discovered_source_roots
        )
    ]
    target_requirements = (
        "add_library ( OneFLOW_Geometry",
        "add_executable ( OneFLOW_Geometry_CLI",
        "target_link_libraries ( OneFLOW_Geometry_CLI PRIVATE OneFLOW_Geometry )",
    )
    missing_targets = [item for item in target_requirements if item not in cmake_text]

    # Discover public algorithm declarations from the shared geometry headers.
    # New APIs are automatically included; no per-geometry symbol list exists.
    import re
    public_algorithms: set[str] = set()
    missing_definitions: list[str] = []
    for include_root, source_root in (
        (root / "codes/geometry/core/include", root / "codes/geometry/core/src"),
        (root / "codes/geometry/gmsh/include", root / "codes/geometry/gmsh/src"),
        (root / "codes/geometry/stl/include", root / "codes/geometry/stl/src"),
        (root / "codes/geometry/constructors/include", root / "codes/geometry/constructors/src"),
    ):
        source_texts = [
            source.read_text(encoding="utf-8", errors="replace")
            for source in source_root.rglob("*.cpp")
        ] if source_root.is_dir() else []
        for header in include_root.rglob("*.h") if include_root.is_dir() else ():
            header_text = header.read_text(encoding="utf-8", errors="replace")
            for name in re.findall(r"\b((?:Build|Cut)[A-Za-z0-9_]+)\s*\(", header_text):
                public_algorithms.add(name)
                if not any(name in source_text for source_text in source_texts):
                    missing_definitions.append(name)

    constructor_include = root / "codes/geometry/constructors/include"
    constructor_text = "\n".join(
        header.read_text(encoding="utf-8", errors="replace")
        for header in constructor_include.rglob("*.h")
    ) if constructor_include.is_dir() else ""
    public_builders = sorted(set(re.findall(r"\b(Build[A-Za-z0-9_]+)\s*\(", constructor_text)))
    missing_cli_dispatch = [name for name in public_builders if name not in cli_text]
    if "occ-geo" not in cli_text:
        missing_cli_dispatch.append("geometry CLI operation: occ-geo")

    missing_build_registration = unregistered_sources + missing_targets
    return {
        "status": "CONNECTED" if not (
            missing or missing_build_registration or missing_definitions or missing_cli_dispatch
        ) else "INCOMPLETE",
        "missing_files": missing,
        "missing_build_registrations": missing_build_registration,
        "unregistered_kernel_sources": unregistered_sources,
        "missing_public_algorithm_definitions": sorted(set(missing_definitions)),
        "missing_cli_algorithm_dispatch": missing_cli_dispatch,
        "public_geometry_algorithms": sorted(public_algorithms),
        "public_geometry_builders": public_builders,
        "build_target": "OneFLOW_Geometry_CLI", "kernel_target": "OneFLOW_Geometry",
    }

def _implementation_records(case: dict[str, Any]) -> list[dict[str, Any]]:
    execution = case.get("execution")
    if not isinstance(execution, dict):
        return []
    declared = execution.get("implementations")
    if isinstance(declared, list) and declared:
        return [item for item in declared if isinstance(item, dict)]
    kind, script = execution.get("kind"), execution.get("script")
    if kind in {"python", "hybrid", "cpp"} and script:
        return [{"id": f"legacy_{kind}", "kind": kind, "script": script,
                 "implementation_status": "Implemented", "verification_status": "Not Assessed", "declaration_source": "legacy execution.kind/script"}]
    command = execution.get("command")
    if kind == "native_cpp_cli" and isinstance(command, str) and command:
        return [{"id": "legacy_native_cpp_cli", "kind": kind, "command": command,
                 "implementation_status": "Implemented", "verification_status": "Not Assessed", "declaration_source": "legacy execution.kind/command"}]
    return []

def _expected_kinds(case: dict[str, Any], root: Path) -> list[str]:
    required = case.get("required_implementation_kinds")
    if isinstance(required, list) and required:
        return sorted({"cpp" if kind == "native_cpp_cli" else kind for kind in required if kind in {"python", "hybrid", "cpp", "native_cpp_cli"}})
    directory = case.get("directory")
    if not isinstance(directory, str):
        return []
    normalized = directory.replace("\\", "/").strip("/")
    tail = normalized.rsplit("/", 1)[-1].lower()
    if tail in {"python", "hybrid", "cpp"}:
        return [tail]
    case_dir = root / normalized
    if case_dir.is_dir():
        children = [kind for kind in ("python", "hybrid", "cpp") if (case_dir / kind).is_dir()]
        if children:
            return children
    parts = normalized.lower().split("/")
    return [kind for kind in ("python", "hybrid", "cpp") if kind in parts]

def _discovered_runner_kinds(case_directory: Path) -> list[str]:
    """Infer producer languages only from actual route runner files.

    A directory named cpp can also be a native OneFLOW solver case with
    checked-in mesh inputs and no geometry producer. Such a directory alone
    must not be mistaken for a missing geometry-generation declaration.
    """
    kinds: set[str] = set()
    if not case_directory.is_dir():
        return []
    case_parts = {part.lower() for part in case_directory.parts}
    for runner in case_directory.rglob("*.py"):
        if runner.name != "run_case.py" and not (
            runner.name.startswith("run_") and runner.name.endswith("_case.py")
        ):
            continue
        parts = case_parts | {part.lower() for part in relative_path_within(runner, case_directory).parts}
        if "hybrid" in parts:
            kinds.add("hybrid")
        elif "cpp" in parts:
            kinds.add("cpp")
        elif "python" in parts:
            kinds.add("python")
        elif "_cpp_" in runner.name or runner.name.endswith("_cpp_case.py"):
            kinds.add("cpp")
        else:
            kinds.add("python")
    return sorted(kinds)


def _runner_layout(root: Path, case: dict[str, Any], implementation: dict[str, Any],
                   script_path: str, script_file: Path) -> str:
    declared_directory = implementation.get("runner_directory")
    if isinstance(declared_directory, str) and declared_directory.strip():
        expected = (root / declared_directory.replace("\\", "/")).resolve()
        try:
            relative_path_within(script_file, expected)
        except ValueError:
            return "MISMATCH"

    case_directory = case.get("directory")
    if isinstance(case_directory, str):
        case_root = (root / case_directory.replace("\\", "/")).resolve()
        try:
            relative_to_case = relative_path_within(script_file, case_root)
        except ValueError:
            relative_to_case = None

        if relative_to_case is not None:
            kind = implementation.get("kind")
            target_kind = implementation.get("target_kind")
            component = (
                implementation.get("workspace_component")
                or target_kind
                or ("cpp" if kind == "native_cpp_cli" else kind)
            )
            if component in {"python", "hybrid", "cpp"}:
                component_root = (
                    case_root if case_root.name == component else case_root / component
                )
                try:
                    relative_path_within(script_file, component_root)
                    return "LOCAL"
                except ValueError:
                    pass

                # A sibling language directory is never a valid substitute
                # for the selected target workspace. Shared adapters may live
                # at the Case root, but must not be mistaken for another route.
                if relative_to_case.parts and relative_to_case.parts[0].lower() in {
                    "python", "hybrid", "cpp"
                }:
                    return "MISMATCH"
                if implementation.get("shared_runner") is True or script_path.startswith(
                    "grid/stl_to_gmsh/"
                ):
                    return "SHARED"
                source = script_file.read_text(encoding="utf-8", errors="replace")
                if component == "cpp" and _supports_shared_cpp_mode(source):
                    return "SHARED_LANGUAGE_DISPATCH"
                return "MISMATCH"
            return "LOCAL"

    if implementation.get("shared_runner") is True or script_path.startswith("grid/stl_to_gmsh/"):
        return "SHARED"
    return "EXTERNAL"


def _supports_shared_cpp_mode(source: str) -> bool:
    return (
        "--implementation" in source
        and "implementation" in source
        and "cpp" in source
        and "subprocess.run" in source
    )




def _resolve_runpy_path(
    root: Path, current_file: Path, expression: ast.expr,
    assigned_path_expressions: dict[str, ast.expr],
) -> Path | None:
    """Resolve the common local Path(...) / runpy.run_path wrapper forms."""
    if (
        isinstance(expression, ast.Call)
        and isinstance(expression.func, ast.Name)
        and expression.func.id == "str"
        and expression.args
    ):
        expression = expression.args[0]
    if isinstance(expression, ast.Name):
        expression = assigned_path_expressions.get(expression.id, expression)
    if not (
        isinstance(expression, ast.BinOp)
        and isinstance(expression.op, ast.Div)
        and isinstance(expression.right, ast.Constant)
        and isinstance(expression.right.value, str)
    ):
        return None

    base_expression = expression.left
    base: Path | None = None
    if isinstance(base_expression, ast.Name) and base_expression.id in {"ROOT", "REPOSITORY_ROOT"}:
        base = root
    elif (
        isinstance(base_expression, ast.Subscript)
        and isinstance(base_expression.value, ast.Attribute)
        and base_expression.value.attr == "parents"
        and isinstance(base_expression.slice, ast.Constant)
        and isinstance(base_expression.slice.value, int)
    ):
        try:
            base = current_file.resolve().parents[base_expression.slice.value]
        except IndexError:
            return None
    if base is None:
        return None
    resolved = (base / expression.right.value).resolve()
    return resolved if is_path_within(resolved, root) and resolved.is_file() else None


def _imported_python_sources(root: Path, entry: Path) -> list[str]:
    """Resolve local Python imports to inspect shared runner call chains."""
    pending = [entry.resolve()]
    visited: set[Path] = set()
    sources: list[str] = []
    while pending:
        path = pending.pop()
        if path in visited or not path.is_file():
            continue
        visited.add(path)
        source = path.read_text(encoding="utf-8", errors="replace")
        sources.append(source)
        try:
            tree = ast.parse(source)
        except SyntaxError:
            continue
        modules: set[str] = set()
        dynamic_imports: list[tuple[str, ...]] = []
        assigned_path_literals: dict[str, tuple[str, ...]] = {}
        assigned_path_expressions: dict[str, ast.expr] = {}
        for assignment in ast.walk(tree):
            if isinstance(assignment, ast.Assign):
                targets = assignment.targets
                value = assignment.value
            elif isinstance(assignment, ast.AnnAssign):
                targets = [assignment.target]
                value = assignment.value
            else:
                continue
            if value is None:
                continue
            literals = tuple(
                item.value for item in ast.walk(value)
                if isinstance(item, ast.Constant)
                and isinstance(item.value, str)
                and item.value.strip()
            )
            for target in targets:
                if isinstance(target, ast.Name):
                    assigned_path_expressions[target.id] = value
                    if literals:
                        assigned_path_literals[target.id] = literals

        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                modules.update(alias.name for alias in node.names)
            elif isinstance(node, ast.ImportFrom) and node.module:
                modules.add(node.module)
            elif (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and isinstance(node.func.value, ast.Name)
                and node.func.value.id == "runpy"
                and node.func.attr == "run_path"
                and node.args
            ):
                # Route wrappers commonly delegate to a shared implementation
                # with runpy.run_path(str(RUNNER_PATH)). Follow that local file
                # so native-dispatch validation sees the actual CORE runner.
                resolved = _resolve_runpy_path(
                    root, path, node.args[0], assigned_path_expressions
                )
                if resolved is not None and resolved not in visited:
                    pending.append(resolved)
            elif (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == "spec_from_file_location"
                and len(node.args) >= 2
            ):
                # Resolve explicit importlib file loaders as well as ordinary
                # imports. Compatibility wrappers use this form when a local
                # module has the same basename as the shared runner.
                path_expression = node.args[1]
                path_literals = tuple(
                    item.value for item in ast.walk(path_expression)
                    if isinstance(item, ast.Constant)
                    and isinstance(item.value, str)
                    and item.value.strip()
                )
                if isinstance(path_expression, ast.Name):
                    path_literals += assigned_path_literals.get(path_expression.id, ())
                    assigned_expression = assigned_path_expressions.get(path_expression.id)
                    # Resolve the common pathlib form used by compatibility
                    # wrappers: Path(__file__).resolve().parents[N] / "runner.py".
                    # Resolving the indexed parent is more precise than trying
                    # every ancestor with the filename alone.
                    if assigned_expression is not None:
                        for candidate in ast.walk(assigned_expression):
                            if not (
                                isinstance(candidate, ast.BinOp)
                                and isinstance(candidate.op, ast.Div)
                                and isinstance(candidate.right, ast.Constant)
                                and isinstance(candidate.right.value, str)
                                and isinstance(candidate.left, ast.Subscript)
                                and isinstance(candidate.left.value, ast.Attribute)
                                and candidate.left.value.attr == "parents"
                                and isinstance(candidate.left.slice, ast.Constant)
                                and isinstance(candidate.left.slice.value, int)
                            ):
                                continue
                            parent_index = candidate.left.slice.value
                            try:
                                base = path.resolve().parents[parent_index]
                            except IndexError:
                                continue
                            resolved = (base / candidate.right.value).resolve()
                            try:
                                relative_path_within(resolved, root)
                            except ValueError:
                                continue
                            if resolved.is_file() and resolved not in visited:
                                pending.append(resolved)
                if path_literals:
                    dynamic_imports.append(path_literals)
        for module in modules:
            module_path = Path(*module.split("."))
            for base in (path.parent, *path.parents):
                try:
                    relative_path_within(base, root)
                except ValueError:
                    continue
                candidates = (
                    base / module_path.with_suffix(".py"),
                    base / module_path / "__init__.py",
                )
                match = next((item.resolve() for item in candidates if item.is_file()), None)
                if match is not None and match not in visited:
                    pending.append(match)
                    break
        for literals in dynamic_imports:
            for literal in literals:
                relative_path = Path(literal)
                bases = (Path(relative_path.anchor),) if relative_path.is_absolute() else (path.parent, *path.parents)
                match = next(
                    (
                        (base / relative_path).resolve()
                        for base in bases
                        if (base / relative_path).is_file()
                    ),
                    None,
                )
                if match is not None and match not in visited:
                    pending.append(match)
                    break
    return sources


def _uses_per_case_compiler(sources: list[str]) -> bool:
    """Detect adapters that compile a case-specific C++ source at run time."""
    return any(
        ("def build(" in source or "def build_" in source)
        and ("discover_compiler" in source or "CXX" in source or "compiler" in source)
        and ".cpp" in source
        and ("-std=c++" in source or "/std:c++" in source)
        for source in sources
    )



def _discover_geometry_runner_directories(root: Path, catalog: dict[str, Any]) -> list[str]:
    """Find route runners not covered by Case directories or declared runner paths."""
    geometry_root = root / GEOMETRY_CASE_PREFIX
    if not geometry_root.is_dir():
        return []
    catalog_directories: set[Path] = set()
    declared_runner_files: set[Path] = set()
    declared_runner_directories: set[Path] = set()
    for case in catalog.get("cases", []):
        if not isinstance(case, dict):
            continue
        directory = case.get("directory")
        if isinstance(directory, str) and directory.replace("\\", "/").startswith(GEOMETRY_CASE_PREFIX):
            catalog_directories.add((root / directory.replace("\\", "/")).resolve())
        execution = case.get("execution")
        if isinstance(execution, dict):
            shared_scripts = execution.get("shared_runner_scripts", [])
            if isinstance(shared_scripts, list):
                for shared_script in shared_scripts:
                    script = _repo_file(root, shared_script)
                    if script is not None:
                        declared_runner_files.add(script.resolve())
        for implementation in _implementation_records(case):
            script = _repo_file(root, implementation.get("script"))
            if script is not None:
                declared_runner_files.add(script.resolve())
            runner_directory = implementation.get("runner_directory")
            if isinstance(runner_directory, str) and runner_directory.strip():
                declared_runner_directories.add(
                    (root / runner_directory.replace("\\", "/")).resolve()
                )

    discovered: set[Path] = set()
    geometry_root_resolved = geometry_root.resolve()
    for runner in geometry_root.rglob("*.py"):
        if runner.name != "run_case.py" and not (
            runner.name.startswith("run_") and runner.name.endswith("_case.py")
        ):
            continue
        if runner.resolve() in declared_runner_files:
            continue
        if any(
            runner.resolve() == directory or directory in runner.resolve().parents
            for directory in declared_runner_directories
        ):
            continue
        current = runner.parent.resolve()
        covered = False
        while current != geometry_root_resolved and geometry_root_resolved in current.parents:
            if current in catalog_directories:
                covered = True
                break
            current = current.parent
        if not covered:
            candidate = runner.parent.resolve()
            if candidate.name in {"python", "cpp"}:
                candidate = candidate.parent
            discovered.add(candidate)
    return sorted(relative_path_within(item, root).as_posix() for item in discovered)


def audit_geometry_implementations(repository_root: Path) -> dict[str, Any]:
    root = Path(repository_root).resolve()
    catalog = _read_json(root / "grid/case_catalog.json")
    compatibility = load_geometry_compatibility_policy(root)
    cases = catalog.get("cases")
    if not isinstance(cases, list):
        raise ValueError("grid/case_catalog.json: 'cases' must be an array")
    inventory, formal_omissions, unimplemented, not_applicable, structural_issues = [], [], [], [], []
    active_cpp_migration_exemptions: set[tuple[str, str]] = set()
    build_registration_gaps: list[dict[str, str]] = []
    kernel = _native_kernel_status(root)
    unregistered_directories = _discover_geometry_runner_directories(root, catalog)
    skipped = 0
    for case in cases:
        if not isinstance(case, dict):
            continue
        directory = case.get("directory")
        if not isinstance(directory, str) or not directory.replace("\\", "/").startswith(GEOMETRY_CASE_PREFIX):
            continue
        case_id = str(case.get("id", "<missing-id>"))
        case_classification = (
            "FIXTURE" if case_id in compatibility["_fixture_case_ids"]
            else ("LEGACY" if case_id in compatibility["_baseline_case_ids"] else "STRICT_NEW")
        )
        case_dir = (root / directory.replace("\\", "/")).resolve()
        try:
            relative_path_within(case_dir, root)
        except ValueError:
            structural_issues.append(f"{case_id}: case directory escapes repository: {directory}")
            continue
        directory_exists = case_dir.is_dir()
        if not directory_exists:
            structural_issues.append(f"{case_id}: case directory does not exist: {directory}")
        execution_value = case.get("execution")
        if not isinstance(execution_value, dict):
            discovered_kinds = _discovered_runner_kinds(case_dir)
            if discovered_kinds:
                for kind in discovered_kinds:
                    formal_omissions.append({"case_id": case_id, "kind": kind})
                inventory.append({
                    "case_id": case_id, "directory": directory.replace("\\", "/"),
                    "classification": case_classification,
                    "directory_exists": directory_exists,
                    "expected_kinds": discovered_kinds, "declared_kinds": [],
                    "missing_declarations": discovered_kinds, "implementations": [],
                })
            else:
                # No producer runner exists: this is a native OneFLOW solver
                # Case, not an undeclared Python/C++ geometry generator.
                skipped += 1
                inventory.append({
                    "case_id": case_id, "directory": directory.replace("\\", "/"),
                    "classification": "NATIVE_ONEFLOW_CASE_NO_GEOMETRY_RUNNER",
                    "directory_exists": directory_exists,
                    "expected_kinds": [], "declared_kinds": [],
                    "missing_declarations": [], "implementations": [],
                    "case_type": "NATIVE_ONEFLOW_CASE_NO_GEOMETRY_RUNNER",
                })
            continue
        implementations = _implementation_records(case)
        declared_kinds = {
            "cpp" if item.get("kind") == "native_cpp_cli" else item.get("kind")
            for item in implementations
        }
        declared_kinds.update(
            item.get("target_kind") for item in implementations
            if item.get("target_kind") in {"python", "hybrid", "cpp"}
        )
        expected_kinds = _expected_kinds(case, root)
        missing_kinds = sorted(set(expected_kinds) - declared_kinds)
        for kind in missing_kinds:
            if not is_exempt(compatibility, case_id, "*", "IMPLEMENTATION_DECLARATION", kind=kind):
                formal_omissions.append({"case_id": case_id, "kind": kind})
        implementation_results = []
        for implementation in implementations:
            implementation_id = str(implementation.get("id", "<missing-id>"))
            kind = implementation.get("kind")
            implementation_status = implementation.get("implementation_status", "Implemented")
            script = implementation.get("script")
            if kind not in {"python", "hybrid", "cpp", "native_cpp_cli"}:
                structural_issues.append(f"{case_id}/{implementation_id}: unsupported implementation kind {kind!r}")
                continue
            if implementation_status not in {"Not Implemented", "Implemented", "Not Applicable"}:
                structural_issues.append(
                    f"{case_id}/{implementation_id}: unsupported implementation_status "
                    f"{implementation_status!r}"
                )
                continue
            target_kind = implementation.get("target_kind")
            migration = implementation.get("migration")
            work_languages = implementation.get("work_languages")
            workspace_component = implementation.get("workspace_component")
            expected_component = target_kind or (
                "cpp" if kind == "native_cpp_cli" else kind
            )
            if target_kind is not None and workspace_component is None:
                structural_issues.append(
                    f"{case_id}/{implementation_id}: workspace_component is required "
                    f"for target_kind {target_kind!r}"
                )
            elif workspace_component is not None:
                if workspace_component not in {"python", "hybrid", "cpp"}:
                    structural_issues.append(
                        f"{case_id}/{implementation_id}: unsupported workspace_component "
                        f"{workspace_component!r}"
                    )
                elif workspace_component != expected_component:
                    structural_issues.append(
                        f"{case_id}/{implementation_id}: workspace_component "
                        f"{workspace_component!r} must match intended target "
                        f"{expected_component!r}"
                    )
            language_set = set(work_languages) if isinstance(work_languages, list) else set()
            if target_kind == "cpp" and language_set == {"cpp"}:
                kind = "cpp"
            if target_kind is not None:
                if target_kind not in {"python", "hybrid", "cpp"}:
                    structural_issues.append(f"{case_id}/{implementation_id}: unsupported target_kind {target_kind!r}")
                elif target_kind != kind:
                    if target_kind != "cpp":
                        structural_issues.append(f"{case_id}/{implementation_id}: only migrations targeting cpp may differ from the current implementation kind")
                    elif cpp_migration_is_exempt(compatibility, case_id, implementation_id, kind, target_kind):
                        active_cpp_migration_exemptions.add((case_id, implementation_id))
                    else:
                        structural_issues.append(f"{case_id}/{implementation_id}: current kind {kind!r} differs from target_kind cpp without an exact C++ migration exemption")
            elif migration is not None:
                structural_issues.append(f"{case_id}/{implementation_id}: migration metadata requires target_kind")
            if implementation_status in {"Not Implemented", "Not Applicable"}:
                if script or implementation.get("command") is not None:
                    structural_issues.append(f"{case_id}/{implementation_id}: unavailable implementation must not declare an executable")
                reason = implementation.get("reason")
                if not isinstance(reason, str) or not reason.strip():
                    structural_issues.append(f"{case_id}/{implementation_id}: unavailable implementation requires a reason")
                record = {"case_id": case_id, "implementation_id": implementation_id,
                          "kind": kind, "status": implementation_status, "reason": reason}
                if implementation_status == "Not Applicable":
                    not_applicable.append(record)
                    result_status = "NOT_APPLICABLE"
                else:
                    unimplemented.append(record)
                    result_status = "NOT_IMPLEMENTED"
                implementation_results.append({"id": implementation_id, "kind": kind, "status": result_status,
                                                "classification": "LEGACY" if implementation_is_legacy(compatibility, case_id, implementation) else "STRICT_NEW",
                                                "runner": None, "layout": "NOT_APPLICABLE", "native_dispatch": "NOT_APPLICABLE"})
                continue
            # Runner and kind are independent. A native CLI can execute
            # a Hybrid implementation when the process also performs
            # substantive Python work (for example, via embedded Python).
            is_native_cli = (
                kind == "native_cpp_cli"
                or implementation.get("runner") == "native_cli"
            )
            if is_native_cli:
                command = implementation.get("command")
                if script is not None:
                    structural_issues.append(
                        f"{case_id}/{implementation_id}: native C++ CLI must not declare a runner script"
                    )
                valid_command = (
                    isinstance(command, str)
                    and bool(command)
                    and all(character.islower() or character.isdigit() or character == "-" for character in command)
                )
                cli_source = _repo_file(root, "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp")
                native_dispatch = "CONNECTED" if (
                    valid_command and cli_source is not None
                    and f'"{command}"' in cli_source.read_text(encoding="utf-8", errors="replace")
                ) else "UNCONFIRMED"
                if not valid_command:
                    structural_issues.append(
                        f"{case_id}/{implementation_id}: native C++ CLI requires a valid command"
                    )
                elif native_dispatch != "CONNECTED":
                    structural_issues.append(
                        f"{case_id}/{implementation_id}: native C++ CLI command {command!r} "
                        "is not registered in OneFLOW_Geometry_CLI.cpp"
                    )
                native_build_status = (
                    "REGISTERED_SHARED_KERNEL"
                    if kernel["status"] == "CONNECTED"
                    else "SHARED_KERNEL_REGISTRATION_INCOMPLETE"
                )
                implementation_results.append({
                    "id": implementation_id, "kind": kind,
                    "status": "IMPLEMENTED_STATICALLY_CONNECTED"
                    if native_dispatch == "CONNECTED" else "IMPLEMENTED_RUNNER_ONLY",
                    "classification": "LEGACY" if implementation_is_legacy(
                        compatibility, case_id, implementation
                    ) else "STRICT_NEW",
                    "runner": "native_cli", "command": command, "layout": "NATIVE_CLI",
                    "native_dispatch": native_dispatch,
                    "native_build_status": native_build_status,
                })
                continue
            runner = _repo_file(root, script)
            if runner is None:
                structural_issues.append(f"{case_id}/{implementation_id}: declared runner is missing or escapes repository: {script!r}")
                implementation_results.append({"id": implementation_id, "kind": kind, "status": "RUNNER_MISSING",
                                                "classification": "LEGACY" if implementation_is_legacy(compatibility, case_id, implementation) else "STRICT_NEW",
                                                "runner": script, "layout": "INVALID", "native_dispatch": "NOT_CHECKED"})
                continue
            normalized_script = str(script).replace("\\", "/")
            layout = _runner_layout(root, case, implementation, normalized_script, runner)
            case_components = {
                part.lower().replace("-", "_")
                for part in Path(str(case.get("directory", ""))).parts
            }
            declared_geometry = implementation.get("geometry")
            if isinstance(declared_geometry, str) and declared_geometry.strip():
                geometry_component = declared_geometry.strip().lower().replace("-", "_")
                if geometry_component not in case_components and not is_exempt(
                    compatibility, case_id, implementation_id, "CASE_ROUTE_DECLARATION",
                    kind=kind, script=normalized_script
                ):
                    structural_issues.append(
                        f"{case_id}/{implementation_id}: declared geometry {declared_geometry!r} "
                        "does not match the Case directory"
                    )
            declared_method = implementation.get("generation_method") or implementation.get("route")
            if isinstance(declared_method, str) and declared_method.strip():
                method_component = declared_method.strip().lower().replace("-", "_")
                if method_component not in case_components and not is_exempt(
                    compatibility, case_id, implementation_id, "CASE_ROUTE_DECLARATION",
                    kind=kind, script=normalized_script
                ):
                    structural_issues.append(
                        f"{case_id}/{implementation_id}: declared generation method/route "
                        f"{declared_method!r} does not match the Case directory"
                    )
            if layout == "MISMATCH" and not is_exempt(compatibility, case_id, implementation_id, "RUNNER_LAYOUT", kind=kind, script=normalized_script):
                structural_issues.append(f"{case_id}/{implementation_id}: runner does not match runner_directory: {script}")
            source = runner.read_text(encoding="utf-8", errors="replace")
            native_dispatch = "NOT_REQUIRED"
            native_build_status = "NOT_REQUIRED"
            if kind in {"cpp", "hybrid"}:
                call_chain = _imported_python_sources(root, runner)
                runtime_compile = _uses_per_case_compiler(call_chain)
                native_dispatch = "CONNECTED" if (
                    runtime_compile or any(
                        marker in text for text in call_chain for marker in NATIVE_DISPATCH_MARKERS
                    )
                ) else "UNCONFIRMED"
                if native_dispatch == "UNCONFIRMED" and not is_exempt(compatibility, case_id, implementation_id, "CPP_NATIVE_DISPATCH", kind=kind, script=normalized_script):
                    structural_issues.append(f"{case_id}/{implementation_id}: C++ runner has no recognizable native dispatch to a C++ geometry entry")
                elif runtime_compile:
                    native_build_status = "COMPILED_AT_RUNTIME"
                    build_registration_gaps.append({
                        "case_id": case_id,
                        "implementation_id": implementation_id,
                        "reason": "The native adapter compiles a case-specific C++ source at runtime instead of using a registered shared CMake target.",
                    })
                else:
                    native_build_status = "REGISTERED_SHARED_KERNEL" if kernel["status"] == "CONNECTED" else "SHARED_KERNEL_REGISTRATION_INCOMPLETE"
            implementation_results.append({
                "id": implementation_id, "kind": kind,
                "target_kind": target_kind,
                "migration_status": migration.get("status") if isinstance(migration, dict) else None,
                "status": "IMPLEMENTED_STATICALLY_CONNECTED" if kind == "python" or native_dispatch == "CONNECTED" else "IMPLEMENTED_RUNNER_ONLY",
                "classification": "LEGACY" if implementation_is_legacy(compatibility, case_id, implementation) else "STRICT_NEW",
                "runner": normalized_script, "layout": layout,
                "native_dispatch": native_dispatch, "native_build_status": native_build_status,
            })
        inventory.append({
            "case_id": case_id, "directory": directory.replace("\\", "/"),
            "classification": case_classification,
            "directory_exists": directory_exists, "expected_kinds": expected_kinds,
            "declared_kinds": sorted(kind for kind in declared_kinds if kind in {"python", "hybrid", "cpp"}),
            "missing_declarations": missing_kinds, "implementations": implementation_results,
        })
    if kernel["status"] != "CONNECTED":
        structural_issues.extend(
            [f"native kernel source missing: {item}" for item in kernel["missing_files"]]
            + [f"CMake build registration missing: {item}" for item in kernel["missing_build_registrations"]]
            + [f"native CLI algorithm dispatch missing: {item}" for item in kernel["missing_cli_algorithm_dispatch"]]
        )
    return {
        "schema": "oneflow.geometry-implementation-audit", "version": 1,
        "scope": GEOMETRY_CASE_PREFIX, "audit_type": "static",
        "compatibility_policy": {
            "baseline_ref": compatibility.get("baseline_ref"),
            "allowlist_missing": compatibility.get("allowlist_missing", False),
            "allowlist_entries": len(compatibility.get("entries", [])),
            "active_exemptions": sum(len(item.get("exemptions", [])) for item in compatibility.get("entries", [])),
            "fixture_cases": sum(item.get("classification") == "FIXTURE" for item in inventory),
            "legacy_cases": sum(item.get("classification") == "LEGACY" for item in inventory),
            "strict_new_cases": sum(item.get("classification") == "STRICT_NEW" for item in inventory),
            "legacy_implementations": sum(impl.get("classification") == "LEGACY" for item in inventory for impl in item.get("implementations", [])),
            "strict_new_implementations": sum(impl.get("classification") == "STRICT_NEW" for item in inventory for impl in item.get("implementations", [])),
        },
        "summary": {
            "cases_scanned": len(inventory),
            "fixture_cases": sum(item.get("classification") == "FIXTURE" for item in inventory),
            "catalog_records_without_execution": skipped,
            "formal_missing_declarations": len(formal_omissions), "explicitly_unimplemented": len(unimplemented), "not_applicable": len(not_applicable),
            "structural_issue_count": len(set(structural_issues)), "native_build_registration_gaps": len(build_registration_gaps), "native_kernel_status": kernel["status"],
            "unregistered_geometry_directories": len(unregistered_directories),
            "status": "FAIL" if structural_issues else ("INCOMPLETE" if formal_omissions or unimplemented or build_registration_gaps or unregistered_directories else "PASS"),
        },
        "cases": inventory, "formal_omissions": formal_omissions, "unimplemented": unimplemented, "not_applicable": not_applicable,
        "native_kernel": kernel, "build_registration_gaps": build_registration_gaps,
        "unregistered_geometry_directories": unregistered_directories,
        "structural_issues": sorted(set(structural_issues)),
        "interpretation": {
            "formal_omission": "A discovered implementation kind has no catalog declaration.",
            "implementation_kind": "The catalog kind is the declared route category; target_kind identifies its migration destination and workspace. Actual CORE languages and completion are verified from implementation event records.",
            "fixture": "Fixture classification is a scope label only; declared runners and their paths remain subject to normal structural validation. It does not disable functional tests.",
            "migration": "Only an explicitly listed current-kind to cpp target mismatch is temporarily accepted; Python and Hybrid continue to be audited as their current kinds.",
            "not_implemented": "The catalog explicitly declares the implementation unavailable; this is not a missing declaration.",
            "implemented_static_connection": "The runner exists and native adapter is statically recognizable; runtime correctness is not implied.",
            "runtime_validation": "Only a successful case execution and its evidence can establish runtime validation.",
        },
    }

def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository-root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--format", choices=("text", "json"), default="text")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--strict", action="store_true", help="fail when declarations or implementations are incomplete")
    args = parser.parse_args(argv)
    try:
        report = audit_geometry_implementations(args.repository_root)
    except ValueError as error:
        parser.exit(2, f"Geometry implementation audit failed: {error}\n")
    if args.format == "json":
        rendered = json.dumps(report, indent=2, ensure_ascii=False) + "\n"
    else:
        summary = report["summary"]
        lines = [
            "OneFLOW Geometry Implementation Audit", f"Status: {summary['status']}",
            f"Cases scanned: {summary['cases_scanned']}",
            f"Fixture cases: {summary['fixture_cases']}",
            f"Formal missing declarations: {summary['formal_missing_declarations']}",
            f"Explicitly not implemented: {summary['explicitly_unimplemented']}",
            f"Structural issues: {summary['structural_issue_count']}",
            f"Native build-registration gaps: {summary['native_build_registration_gaps']}",
            f"Unregistered geometry directories: {summary['unregistered_geometry_directories']}",
            f"Native kernel: {summary['native_kernel_status']}",
            f"Legacy cases: {report['compatibility_policy']['legacy_cases']}",
            f"Strict new cases: {report['compatibility_policy']['strict_new_cases']}",
            f"Allowlist entries / configured exemptions: {report['compatibility_policy']['allowlist_entries']} / {report['compatibility_policy']['active_exemptions']}",
        ]
        lines.extend(f"  MISSING DECLARATION: {item['case_id']} [{item['kind']}]" for item in report["formal_omissions"])
        lines.extend(f"  NOT IMPLEMENTED: {item['case_id']} [{item['kind']}]" for item in report["unimplemented"])
        lines.extend(f"  NOT APPLICABLE: {item['case_id']} [{item['kind']}]" for item in report["not_applicable"])
        lines.extend(
            f"  BUILD NOT REGISTERED: {item['case_id']}/{item['implementation_id']}: {item['reason']}"
            for item in report["build_registration_gaps"]
        )
        lines.extend(
            f"  UNREGISTERED GEOMETRY DIRECTORY: {item}"
            for item in report["unregistered_geometry_directories"]
        )
        lines.extend(f"  FAIL: {item}" for item in report["structural_issues"])
        rendered = "\n".join(lines) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered, encoding="utf-8")
    else:
        sys.stdout.write(rendered)
    incomplete = report["summary"]["status"] == "INCOMPLETE"
    failed = report["summary"]["status"] == "FAIL"
    return 1 if failed or (args.strict and incomplete) else 0

if __name__ == "__main__":
    raise SystemExit(main())
