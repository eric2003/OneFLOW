"""Load and validate case definitions from the repository catalog."""

from __future__ import annotations

import json
from pathlib import Path

from tools.mesh_cases import load_catalog, validate_case

from .models import CaseDefinition, CaseImplementation
from .implementation_selection import resolve_case_implementation
from .executable_discovery import discover_geometry_executable


def _case_dimension(entry: dict, case_directory: Path) -> int | None:
    """Resolve a Case's spatial dimension from metadata or its inputs."""
    value = entry.get("dimension")
    if value in (2, 3):
        return value
    layout_path = case_directory / "script" / "layout.json"
    if layout_path.is_file():
        try:
            layout = json.loads(layout_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            layout = {}
        value = layout.get("mesh_dimension") if isinstance(layout, dict) else None
        if value in (2, 3):
            return value
    profile_value = entry.get("profile")
    if profile_value:
        try:
            profile = json.loads((case_directory / profile_value).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            profile = {}
        parameters = profile.get("parameters", {}) if isinstance(profile, dict) else {}
        runtime = parameters.get("runtime", {}) if isinstance(parameters, dict) else {}
        value = runtime.get("dimension") if isinstance(runtime, dict) else None
        if value in (2, 3):
            return value
    directory_parts = {part.lower() for part in Path(entry["directory"]).parts}
    if "2d" in directory_parts:
        return 2
    if "3d" in directory_parts:
        return 3
    return None


def load_cases(repository_root: Path) -> list[CaseDefinition]:
    """Resolve registered cases and reject invalid catalog/profile entries."""

    root = repository_root.expanduser().resolve()
    catalog_path = root / "grid" / "case_catalog.json"
    catalog = load_catalog(catalog_path)
    cases: list[CaseDefinition] = []
    errors: list[str] = []

    for entry in catalog["cases"]:
        errors.extend(validate_case(root, entry))
        case_directory = (root / entry["directory"]).resolve()
        profile_value = entry.get("profile")
        layout_value = entry.get("layout")
        execution = entry.get("execution") or {}
        execution_kind = str(execution.get("kind") or "oneflow")
        runtime_config = (
            (case_directory / entry["runtimeConfig"]).resolve()
            if execution_kind == "oneflow" and entry.get("runtimeConfig") else None
        )
        script_value = execution.get("script")
        execution_script = (
            (root / script_value).resolve()
            if execution_kind == "python" and isinstance(script_value, str)
            else None
        )
        raw_implementations = execution.get("implementations", [])
        if not isinstance(raw_implementations, list):
            raw_implementations = []
        implementations = tuple(
            CaseImplementation(
                implementation_id=str(item["id"]),
                kind=str(item["kind"]),
                runner_script=(
                    (root / item["script"]).resolve()
                    if isinstance(item.get("script"), str) else None
                ),
                compiler_standard=item.get("compiler_standard"),
                command=item.get("command"),
                mesh_size=item.get("mesh_size"),
                cut_inset_diameter_factor=item.get("cut_inset_diameter_factor"),
                runner=str(item.get("runner") or "script"),
            )
            for item in raw_implementations
            if isinstance(item, dict)
            and isinstance(item.get("id"), str)
            and isinstance(item.get("kind"), str)
            and (
                isinstance(item.get("script"), str)
                or (
                    item.get("runner") == "native_cli"
                    and isinstance(item.get("kind"), str)
                    and isinstance(item.get("command"), str)
                )
            )
        )
        # A Case with exactly one registered producer can select it
        # automatically. Multiple producers must remain an explicit choice:
        # neither catalog order nor a legacy "default" flag may silently
        # select Python or C++.
        default_implementation = (
            next(iter(implementations)).implementation_id
            if len(implementations) == 1 else None
        )
        directory_parts = Path(entry["directory"]).parts
        workspace_relative_directory = (
            Path(*directory_parts[1:])
            if directory_parts and directory_parts[0] == "grid"
            else None
        )
        cases.append(
            CaseDefinition(
                case_id=entry["id"],
                title=entry.get("title", entry["id"]),
                case_directory=case_directory,
                runtime_config=runtime_config if execution_kind == "oneflow" else None,
                profile=(case_directory / profile_value).resolve() if profile_value else None,
                layout=(case_directory / layout_value).resolve() if layout_value else None,
                group=str(entry.get("group") or "General"),
                execution_kind=execution_kind,
                execution_script=execution_script,
                workspace_relative_directory=workspace_relative_directory,
                dimension=_case_dimension(entry, case_directory),
                requires_gmsh=bool(execution.get("requires_gmsh", False)),
                implementations=implementations,
                default_implementation=default_implementation,
            )
        )

    if errors:
        details = "\n".join(f"- {error}" for error in errors)
        raise ValueError(f"Case catalog validation failed:\n{details}")
    return cases



def build_python_case_command(
    case: CaseDefinition,
    case_directory: Path,
    *,
    python_executable: str,
    gmsh_executable: str | None = None,
) -> tuple[str, ...]:
    """Build a catalog-driven Python Case command and its declared tool inputs."""
    if case.execution_kind != "python" or case.execution_script is None:
        raise ValueError(f"{case.case_id}: Python execution script is missing.")
    arguments = [
        python_executable, str(case.execution_script),
        "--case-directory", str(case_directory),
    ]
    if case.requires_gmsh:
        if not gmsh_executable:
            raise ValueError(
                f"{case.case_id}: Gmsh is required. Install Gmsh, add it to PATH, "
                "or set GMSH_EXECUTABLE."
            )
        arguments.extend(("--gmsh", gmsh_executable))
    return tuple(arguments)

def select_cases_by_execution_kind(
    cases: list[CaseDefinition], execution_kind: str,
) -> list[CaseDefinition]:
    """Return only cases belonging to one Development Tests execution mode."""
    if execution_kind not in {"oneflow", "python"}:
        raise ValueError(f"Unsupported development case execution kind: {execution_kind!r}")
    return [case for case in cases if case.execution_kind == execution_kind]


def select_cases_for_selection_dialog(
    cases: list[CaseDefinition],
    *,
    run_native: bool,
    run_python: bool,
) -> list[CaseDefinition]:
    """Return cases visible in the selector for the enabled execution modes.

    With neither run option enabled, retain the default native selector so
    users can configure C++ cases before enabling their execution.
    """
    kinds = {"oneflow"}
    if run_native and run_python:
        kinds.add("python")
    elif run_python:
        kinds = {"python"}
    return [case for case in cases if case.execution_kind in kinds]


def select_cases_for_execution(
    cases: list[CaseDefinition],
    *,
    run_native: bool,
    run_python: bool,
) -> list[CaseDefinition]:
    """Return the selected native and/or Python cases requested for execution."""
    kinds = set()
    if run_native:
        kinds.add("oneflow")
    if run_python:
        kinds.add("python")
    return [case for case in cases if case.execution_kind in kinds]


def build_case_command(
    case: CaseDefinition,
    case_directory: Path,
    *,
    python_executable: str,
    gmsh_executable: str | None = None,
    implementation_id: str | None = None,
) -> tuple[str, ...]:
    """Build the selected implementation's runner command for one staged Case."""
    selection = resolve_case_implementation(
        case.case_id, case.implementations, implementation_id
    )
    if selection.implementation is not None:
        implementation = selection.implementation
        if case.requires_gmsh and not gmsh_executable:
            raise ValueError(
                f"{case.case_id}: Gmsh is required. Install Gmsh, add it to PATH, "
                "or set GMSH_EXECUTABLE."
            )
        if implementation.runner == "native_cli":
            if not implementation.command:
                raise ValueError(
                    f"{case.case_id}: native C++ CLI command is missing."
                )
            repository_root = next(
                (
                    parent for parent in case.case_directory.parents
                    if (parent / "grid").is_dir() and (parent / "codes").is_dir()
                ),
                None,
            )
            if repository_root is None:
                raise ValueError(
                    f"{case.case_id}: cannot resolve the OneFLOW repository root."
                )
            arguments = [
                str(discover_geometry_executable(repository_root)),
                implementation.command,
                "--case-directory", str(case_directory),
            ]
            if case.requires_gmsh:
                if not gmsh_executable:
                    raise ValueError(
                        f"{case.case_id}: Gmsh is required. Install Gmsh, add it to PATH, "
                        "or set GMSH_EXECUTABLE."
                    )
                arguments.extend(("--gmsh", str(gmsh_executable)))
            if implementation.mesh_size is not None:
                arguments.extend(("--mesh-size", str(implementation.mesh_size)))
            if implementation.cut_inset_diameter_factor is not None:
                arguments.extend((
                    "--cut-inset-diameter-factor",
                    str(implementation.cut_inset_diameter_factor),
                ))
            return tuple(arguments)
        if implementation.runner_script is None:
            raise ValueError(
                f"{case.case_id}: implementation runner script is missing."
            )
        arguments = [
            python_executable, str(implementation.runner_script),
            "--case-directory", str(case_directory),
        ]
        if case.requires_gmsh:
            if not gmsh_executable:
                raise ValueError(
                    f"{case.case_id}: Gmsh is required. Install Gmsh, add it to PATH, "
                    "or set GMSH_EXECUTABLE."
                )
            arguments.extend(("--gmsh", str(gmsh_executable)))
        return tuple(arguments)
    return build_python_case_command(
        case, case_directory, python_executable=python_executable,
        gmsh_executable=gmsh_executable,
    )
