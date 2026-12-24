"""Dedicated end-to-end mesh-to-CFD smoke validation."""

from __future__ import annotations

import argparse
import hashlib
from datetime import datetime, timezone
import json
import os
import re
import shutil
import sys
import uuid
from pathlib import Path
from typing import Any

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

from oneflow_python_runtime import python_subprocess_environment

from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.run_report import build_run_report, format_run_summary, stage_result, write_run_report
from tools.oneflow_gui.user_data_paths import UserDataPaths
from tools.oneflow_gui.executable_discovery import discover_geometry_executable
from tools.oneflow_gui.mesh_stage_registry import discover_mesh_stage_cases
from tools.oneflow_gui.workflow_graph_runner import run_case_graph
from tools.oneflow_gui.workflow_plan import build_case_graph_plan
from tools.oneflow_gui.workflow_process import ProcessResult, run_process
from tools.oneflow_gui.workflow_runtime_overrides import apply_runtime_overrides
from tools.case_lifecycle import validate_lifecycle_contract
from tools.oneflow_gui.implementation_selection import resolve_case_implementation
from tools.oneflow_gui.path_utils import paths_equal

_CFD_TEMPLATES = (
    {"id": "laminar_flat_plate", "title": "Laminar Flat Plate",
     "directory": "test/cfd/plateuns2dslau2"},
)

DEFAULT_PIPE_TEE_OPERATING_MODE = "main_left_branch_inlets"
PIPE_TEE_OPERATING_MODES = (
    "main_left_branch_inlets", "main_inlets", "branch_inlet",
)


def _catalog(root: Path) -> dict:
    value = json.loads((root / "grid/case_catalog.json").read_text(encoding="utf-8"))
    if value.get("schema") != "oneflow.case-catalog":
        raise ValueError("Unsupported OneFLOW Case catalog.")
    return value


def _normalize_implementation_event_directory(case_directory: Path) -> Path:
    """Keep every route event stream in the case's single events/ directory.

    Older adapters may still emit native diagnostic JSONL files beside meshes
    in results/. Move only direct event records and the implementation log;
    mesh/report artifacts, nested evidence, and unrelated files are untouched.
    """
    case_directory = Path(case_directory)
    events_directory = case_directory / "events"
    events_directory.mkdir(parents=True, exist_ok=True)
    for source_directory in (case_directory / "results", case_directory / "input", case_directory):
        if not source_directory.is_dir():
            continue
        for source in source_directory.iterdir():
            if not source.is_file() or not (
                source.name == "implementation_execution.log"
                or source.name.endswith(".events.jsonl")
            ):
                continue
            destination = events_directory / source.name
            if destination.exists():
                with destination.open("a", encoding="utf-8", newline="\n") as output:
                    output.write(source.read_text(encoding="utf-8"))
                source.unlink()
            else:
                source.replace(destination)
    return events_directory


def _mesh_validation_entries(catalog: dict) -> list[dict]:
    """Return executable mesh Cases plus explicit validation-only mesh inputs."""
    cases = catalog.get("cases", [])
    inputs = catalog.get("mesh_validation_inputs", [])
    if not isinstance(cases, list) or not isinstance(inputs, list):
        raise ValueError("Case catalog mesh validation entries must be lists.")
    return [*cases, *inputs]


def mesh_case_implementation_options(
    repository_root: Path, mesh_case_id: str,
) -> tuple[tuple[str, str, bool], ...]:
    """Return catalog-declared geometry producer choices for one mesh Case."""
    catalog = _catalog(Path(repository_root).resolve())
    entry = next(
        (item for item in _mesh_validation_entries(catalog)
         if item.get("id") == mesh_case_id),
        None,
    )
    if entry is None:
        raise ValueError(f"Unknown mesh-generation Case: {mesh_case_id!r}")
    implementations = (entry.get("execution") or {}).get("implementations", [])
    if not isinstance(implementations, list):
        raise ValueError(
            f"Mesh Case {mesh_case_id!r} execution.implementations must be a list."
        )
    options = []
    for item in implementations:
        if not isinstance(item, dict):
            raise ValueError(f"Mesh Case {mesh_case_id!r} has an invalid implementation entry.")
        identifier = item.get("id")
        implementation_kind = item.get("kind", "python")
        runner = item.get("runner", "script")
        script = item.get("script")
        command = item.get("command")
        status = item.get("status", "Implemented")
        if not isinstance(identifier, str) or not identifier.strip():
            raise ValueError(f"Mesh Case {mesh_case_id!r} has an implementation without an id.")
        if status not in {
            "Not Implemented", "Implemented", "Not Verified", "Blocked",
            "Ready", "Not Applicable",
        }:
            raise ValueError(
                f"Mesh Case {mesh_case_id!r} implementation {identifier!r} "
                f"has unsupported status {status!r}."
            )
        if implementation_kind not in {"python", "hybrid", "cpp"}:
            raise ValueError(
                f"Mesh Case {mesh_case_id!r} implementation {identifier!r} "
                f"has unsupported kind {implementation_kind!r}."
            )
        if status in {"Not Implemented", "Not Applicable"}:
            if script is not None or command is not None:
                raise ValueError(
                    f"Mesh Case {mesh_case_id!r} implementation {identifier!r} "
                    "is not executable but declares an executable entry point."
                )
        elif runner == "native_cli":
            if not isinstance(command, str) or not command.strip():
                raise ValueError(
                    f"Mesh Case {mesh_case_id!r} implementation {identifier!r} "
                    "must declare a native CLI command."
                )
        elif runner != "script":
            raise ValueError(
                f"Mesh Case {mesh_case_id!r} implementation {identifier!r} "
                f"has unsupported runner {runner!r}."
            )
        elif not isinstance(script, str) or not script.strip():
            raise ValueError(
                f"Mesh Case {mesh_case_id!r} implementation {identifier!r} "
                "must declare a script for the script runner."
            )
        label = item.get("label") or identifier.replace("_", " ").title()
        if implementation_kind == "hybrid" and str(label).strip().lower() == "hybrid":
            label = "C++ & Python"
        if status not in {"Implemented", "Ready"} and status.lower() not in str(label).lower():
            label = f"{label} ({status})"
        options.append((identifier, str(label), bool(item.get("default", False))))
    defaults = [item for item in options if item[2]]
    if len(defaults) > 1:
        raise ValueError(f"Mesh Case {mesh_case_id!r} declares multiple default implementations.")
    return tuple(options)



def mesh_case_runtime_arguments(
    repository_root: Path, mesh_case_id: str, values: dict[str, Any],
) -> tuple[str, ...]:
    """Build optional runner arguments from catalog-declared runtime options."""
    catalog = _catalog(Path(repository_root).resolve())
    entry = next(
        (item for item in _mesh_validation_entries(catalog)
         if item.get("id") == mesh_case_id),
        None,
    )
    if entry is None:
        raise ValueError(f"Unknown mesh-generation Case: {mesh_case_id!r}")
    runtime_arguments = (entry.get("execution") or {}).get("runtime_arguments", [])
    if not isinstance(runtime_arguments, list):
        raise ValueError(
            f"Mesh Case {mesh_case_id!r} execution.runtime_arguments must be a list."
        )
    arguments: list[str] = []
    for option in runtime_arguments:
        if not isinstance(option, dict):
            raise ValueError(f"Mesh Case {mesh_case_id!r} has an invalid runtime argument.")
        value_key, flag = option.get("value_key"), option.get("flag")
        if not isinstance(value_key, str) or not value_key.strip():
            raise ValueError(f"Mesh Case {mesh_case_id!r} runtime argument has no value_key.")
        if not isinstance(flag, str) or not flag.startswith("--"):
            raise ValueError(
                f"Mesh Case {mesh_case_id!r} runtime argument {value_key!r} has an invalid flag."
            )
        if value_key not in values or values[value_key] is None:
            continue
        value = values[value_key]
        choices = option.get("choices")
        if choices is not None:
            if not isinstance(choices, list) or value not in choices:
                raise ValueError(
                    f"Mesh Case {mesh_case_id!r} runtime option {value_key!r} "
                    f"does not accept {value!r}."
                )
        if isinstance(value, bool) or not isinstance(value, (str, int, float)):
            raise ValueError(
                f"Mesh Case {mesh_case_id!r} runtime option {value_key!r} must be scalar."
            )
        arguments.extend((flag, str(value)))
    return tuple(arguments)


def mesh_case_implementation_language(
    repository_root: Path, mesh_case_id: str,
) -> str:
    """Return the declared language for a legacy single-producer mesh Case."""
    catalog = _catalog(Path(repository_root).resolve())
    entry = next(
        (item for item in _mesh_validation_entries(catalog)
         if item.get("id") == mesh_case_id),
        None,
    )
    if entry is None:
        raise ValueError(f"Unknown mesh-generation Case: {mesh_case_id!r}")
    title = str(entry.get("title", "")).lower()
    if "(hybrid)" in title or "hybrid" in title:
        return "Hybrid"
    execution = entry.get("execution") or {}
    kind = str(execution.get("kind", "")).lower()
    if kind == "python":
        return "Python"
    if kind == "hybrid":
        return "C++ & Python"
    if kind in {"oneflow", "cpp", "native_cpp"}:
        return "C++"
    if "(python)" in title or "python reference" in title:
        return "Python"
    return "C++"


def _resolve_mesh_execution(
    mesh_entry: dict, implementation_id: str | None = None,
) -> dict:
    """Resolve a catalog producer variant while keeping downstream stages untouched."""
    execution = dict(mesh_entry.get("execution") or {})
    variants = execution.get("implementations", [])
    if not isinstance(variants, list):
        raise ValueError(
            f"Case {mesh_entry.get('id')!r} execution.implementations must be a list."
        )
    selection = resolve_case_implementation(
        str(mesh_entry.get("id", "<unknown>")), variants, implementation_id
    )
    if selection.implementation is None:
        return execution
    selected = selection.implementation
    execution["_resolved_implementation_id"] = selection.implementation_id
    if selected.get("runner") == "native_cli":
        # Do not leak the Case's default Python runner into the selected
        # native process record.
        execution.pop("script", None)
        execution.pop("implementation", None)
        execution.update({
            "kind": selected.get("kind", "cpp"),
            "runner": "native_cli",
            "native_command": selected.get("command"),
            "native_mesh_size": selected.get("mesh_size", 3.0),
            "native_cut_inset_diameter_factor": selected.get(
                "cut_inset_diameter_factor"
            ),
        })
        return execution
    script = selected.get("script")
    # Keep the declared implementation kind; runner describes launch method,
    # not which languages the implementation contains.
    execution.update({"kind": selected.get("kind", "python"), "script": script})
    if "geometry" in selected:
        execution["geometry"] = selected["geometry"]
    if "implementation" in selected:
        execution["implementation"] = selected["implementation"]
    if "geometry_executable_argument" in selected:
        execution["geometry_executable_argument"] = selected["geometry_executable_argument"]
    return execution


def _mesh_geometry_contract(entry: dict) -> dict:
    """Return validated, source-independent geometry identity from the Case catalog."""
    keys = (
        "benchmark_family", "geometry_variant", "geometry_source",
        "volume_mesh_method",
    )
    optional_keys = ("operating_mode", "workspace_variant")
    contract = {key: entry[key] for key in (*keys, *optional_keys) if key in entry}
    required_contract = {key: contract[key] for key in keys if key in contract}
    if not required_contract:
        return {}
    if set(required_contract) != set(keys):
        missing = sorted(set(keys) - set(required_contract))
        raise ValueError(
            f"Mesh Case {entry.get('id')!r} has incomplete geometry metadata: {missing}"
        )
    for key, value in contract.items():
        if (
            not isinstance(value, str)
            or not value
            or not value[0].isalnum()
            or any(not (character.islower() or character.isdigit() or character == "_")
                   for character in value)
        ):
            raise ValueError(
                f"Mesh Case {entry.get('id')!r} has an invalid {key}: {value!r}"
            )
    ports = entry.get("port_identities")
    if ports is not None:
        if (
            not isinstance(ports, list)
            or not ports
            or not all(
                isinstance(port, str) and port.strip()
                for port in ports
            )
            or len(ports) != len(set(ports))
        ):
            raise ValueError(
                f"Invalid mesh Case port identity contract: {ports!r}"
            )
        contract["port_identities"] = list(ports)
    return contract


def mesh_case_groups(
    repository_root: Path,
) -> tuple[tuple[str, tuple[tuple[str, str], ...]], ...]:
    """Group mesh producers and existing-mesh profiles by spatial dimension."""
    entries = _mesh_validation_entries(_catalog(Path(repository_root).resolve()))
    grouped: dict[int | None, list[tuple[str, str]]] = {2: [], 3: [], None: []}
    for item in entries:
        if item.get("group") != "STL to Gmsh":
            continue
        if item.get("mesh_validation", True) is False:
            continue
        if (item.get("execution") or {}).get("kind", "oneflow") not in {"oneflow", "python", "existing_mesh"}:
            continue
        dimension = item.get("dimension")
        if dimension not in (2, 3):
            dimension = None
        title = str(item.get("title", item["id"]))
        if title.startswith("STL to Gmsh: "):
            title = title[len("STL to Gmsh: "):]
        title = title.replace("(Python Reference)", "(Python)")
        implementations = (item.get("execution") or {}).get("implementations", [])
        if len(implementations) <= 1 and (
            (item.get("execution") or {}).get("kind") == "python"
            and not title.endswith("(Python)")
            and not title.endswith("(Native C++)")
        ):
            title += " (Python)"
        grouped[dimension].append((str(item["id"]), title))
    labels = ((2, "2D"), (3, "3D"), (None, "Unclassified"))
    result = tuple(
        (label, tuple(grouped[dimension]))
        for dimension, label in labels
        if grouped[dimension]
    )
    if not result:
        raise ValueError("No supported STL-to-Gmsh or existing-mesh entries are registered.")
    return result



def mesh_case_group_categories(
    repository_root: Path,
) -> tuple[tuple[str, tuple[tuple[str, tuple[tuple[str, str], ...]], ...]], ...]:
    """Separate generated STL-to-Gmsh Cases from pre-existing MSH inputs."""
    catalog = _catalog(Path(repository_root).resolve())
    entries = {
        str(item["id"]): item
        for item in _mesh_validation_entries(catalog)
        if isinstance(item, dict) and "id" in item
    }
    result = []
    for dimension, choices in mesh_case_groups(repository_root):
        generated = []
        existing = []
        for choice in choices:
            entry = entries.get(choice[0], {})
            kind = (entry.get("execution") or {}).get("kind", "oneflow")
            (existing if kind == "existing_mesh" else generated).append(choice)
        categories = []
        if generated:
            categories.append(("STL to Gmsh", tuple(generated)))
        if existing:
            categories.append(("Existing Gmsh Mesh", tuple(existing)))
        result.append((dimension, tuple(categories)))
    return tuple(result)

def progressive_mesh_case_summaries(
    repository_root: Path,
) -> tuple[dict, ...]:
    """Describe registered progressive cases not yet promoted to executable MSH Cases."""
    root = Path(repository_root).resolve()
    catalog_ids = {
        str(item["id"])
        for item in _mesh_validation_entries(_catalog(root))
        if isinstance(item, dict) and "id" in item
    }
    summaries = []
    for definition in discover_mesh_stage_cases(root):
        if definition["id"] in catalog_ids:
            continue
        stages = definition.get("stages", [])
        states = {stage.get("id"): stage.get("status", "NOT_IMPLEMENTED") for stage in stages}
        if states.get("stl") != "READY":
            continue
        summaries.append({
            "id": definition["id"],
            "title": definition.get("title", definition["id"]),
            "description": definition.get("description", ""),
            "stages": tuple(
                (stage.get("label", stage["id"]), stage.get("status", "NOT_IMPLEMENTED"))
                for stage in stages
            ),
        })
    return tuple(summaries)


def mesh_case_choices(repository_root: Path) -> tuple[tuple[str, str], ...]:
    """List supported STL-to-Gmsh producers and existing-mesh inputs."""
    entries = _mesh_validation_entries(_catalog(Path(repository_root).resolve()))
    choices = tuple(
        (str(item["id"]), str(item.get("title", item["id"])))
        for item in entries
        if item.get("group") == "STL to Gmsh"
        and item.get("mesh_validation", True) is not False
        and (item.get("execution") or {}).get("kind", "oneflow") in {"oneflow", "python", "existing_mesh"}
    )
    if not choices:
        raise ValueError("No supported STL-to-Gmsh Cases are registered.")
    return choices


def existing_mesh_case_paths(
    repository_root: Path, mesh_case_id: str,
) -> tuple[Path, Path] | None:
    """Resolve a catalogued MSH from a fixed or geometry-matched user project."""
    catalog = _catalog(Path(repository_root).resolve())
    mesh = next((item for item in _mesh_validation_entries(catalog) if item.get("id") == mesh_case_id), None)
    if mesh is None:
        raise ValueError(f"Unknown mesh-generation Case: {mesh_case_id!r}")
    execution = mesh.get("execution") or {}
    if execution.get("kind") != "existing_mesh":
        return None

    project_name = execution.get("project_directory")
    mesh_value = execution.get("mesh_file")
    if not isinstance(project_name, str) or not isinstance(mesh_value, str):
        raise ValueError(f"Existing-mesh Case {mesh_case_id!r} must declare its project and mesh path.")
    project_relative = Path(project_name)
    mesh_relative = Path(mesh_value)
    if (
        project_relative.is_absolute() or not project_relative.parts
        or ".." in project_relative.parts
        or mesh_relative.is_absolute() or not mesh_relative.parts
        or ".." in mesh_relative.parts
        or mesh_relative.suffix.lower() != ".msh"
    ):
        raise ValueError(f"Existing-mesh paths for {mesh_case_id!r} must be safe relative .msh paths.")

    workspace = UserDataPaths.discover().mesh_generation.resolve()

    # Geometry Library projects may receive a numeric suffix when a project
    # with the default name already exists. Resolve the newest completed
    # project for the declared geometry rather than assuming the first folder
    # name forever. Only project manifests and mesh paths contained in the
    # user-owned mesh workspace are considered.
    geometry = execution.get("geometry")
    if isinstance(geometry, str) and geometry:
        candidates = []
        if workspace.is_dir():
            for candidate in workspace.iterdir():
                if not candidate.is_dir():
                    continue
                manifest_path = candidate / "project.json"
                if not manifest_path.is_file():
                    continue
                try:
                    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
                    if (
                        not isinstance(manifest, dict)
                        or manifest.get("schema") != "oneflow.mesh-project"
                        or manifest.get("version") != 1
                    ):
                        continue
                    relative_mesh = Path(str(manifest.get("output_mesh", "")))
                    if (
                        manifest.get("geometry") != geometry
                        or relative_mesh.is_absolute()
                        or not relative_mesh.parts
                        or ".." in relative_mesh.parts
                        or relative_mesh.suffix.lower() != ".msh"
                    ):
                        continue
                    candidate_root = candidate.resolve()
                    candidate_mesh = (candidate_root / relative_mesh).resolve()
                    candidate_root.relative_to(workspace)
                    candidate_mesh.relative_to(candidate_root)
                    if candidate_mesh.is_file():
                        candidates.append((
                            max(
                                manifest_path.stat().st_mtime,
                                candidate_mesh.stat().st_mtime,
                            ),
                            candidate_mesh,
                            candidate_root,
                        ))
                except (OSError, ValueError, TypeError, json.JSONDecodeError):
                    continue
        if candidates:
            _, selected_mesh, selected_project = max(
                candidates, key=lambda item: (item[0], str(item[2]))
            )
            return selected_mesh, selected_project

    project_directory = (workspace / project_relative).resolve()
    mesh_path = (project_directory / mesh_relative).resolve()
    try:
        project_directory.relative_to(workspace)
        mesh_path.relative_to(project_directory)
    except ValueError as error:
        raise ValueError(f"Existing-mesh paths for {mesh_case_id!r} escape the mesh workspace.") from error
    return mesh_path, project_directory


def cfd_template_choices() -> tuple[tuple[str, str], ...]:
    """List available CFD consumer templates."""
    return tuple((item["id"], item["title"]) for item in _CFD_TEMPLATES)


def _setting(path: Path, name: str) -> str:
    text = path.read_text(encoding="utf-8")
    match = re.search(
        rf'^\s*string\s+{re.escape(name)}\s*=\s*"([^"]+)"\s*;',
        text, re.MULTILINE,
    )
    if match is None:
        raise ValueError(f"Missing string setting {name!r} in {path}.")
    value = Path(match.group(1))
    if value.is_absolute() or ".." in value.parts:
        raise ValueError(f"Setting {name!r} must be a Case-relative path.")
    return value.as_posix()


_LIFECYCLE_WORKFLOW_STAGES = {
    "geometry": "stl_to_gmsh",
    "surface_discretization": "stl_to_gmsh",
    "volume_discretization": "stl_to_gmsh",
    "format_conversion": "gmsh_to_cgns",
    "oneflow_ingestion": "cgns_to_oneflow",
    "cfd_smoke": "oneflow_cfd_solve",
}




def mesh_case_requires_oneflow_executable(
    repository_root: Path, mesh_case_id: str,
    implementation_id: str | None = None,
) -> bool:
    """Whether the Case's currently declared workflow invokes OneFLOW."""
    root = Path(repository_root).resolve()
    catalog = _catalog(root)
    entry = next(
        (item for item in _mesh_validation_entries(catalog) if item.get("id") == mesh_case_id),
        None,
    )
    if entry is None:
        raise ValueError(f"Unknown mesh-generation Case: {mesh_case_id!r}")
    variants = (entry.get("execution") or {}).get("implementations", [])
    if implementation_id is None and isinstance(variants, list) and len(variants) > 1:
        variant_ids = [
            item.get("id") for item in variants
            if isinstance(item, dict) and isinstance(item.get("id"), str)
        ]
        if len(variant_ids) != len(variants):
            raise ValueError(
                f"Case {mesh_case_id!r} has an implementation without a valid ID."
            )
        # This is a capability query, not an implementation choice. Evaluate
        # every variant explicitly and only collapse the result when all agree.
        requirements = {
            mesh_case_requires_oneflow_executable(root, mesh_case_id, variant_id)
            for variant_id in variant_ids
        }
        if len(requirements) != 1:
            raise ValueError(
                f"Case {mesh_case_id!r} has implementation-dependent OneFLOW "
                "requirements; select an implementation explicitly."
            )
        return requirements.pop()
    steps = build_mesh_validation_cases(
        root, mesh_case_id, "laminar_flat_plate", implementation_id
    )
    execution = _resolve_mesh_execution(entry, implementation_id)
    # Native OneFLOW producers need the executable themselves. Python and
    # existing-MSH producers still need it for the shared Gmsh -> CGNS Grid
    # conversion, even when the lifecycle stops before native-grid ingestion.
    if execution.get("kind") == "oneflow":
        return True
    return any(
        step["id"] in {
            "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"
        }
        for step in steps
    )


def mesh_case_lifecycle_summary(
    repository_root: Path, mesh_case_id: str,
) -> dict | None:
    """Return validated lifecycle milestones for GUI discovery and status display."""
    root = Path(repository_root).resolve()
    catalog = _catalog(root)
    entry = next(
        (item for item in _mesh_validation_entries(catalog) if item.get("id") == mesh_case_id),
        None,
    )
    if entry is None:
        raise ValueError(f"Unknown mesh-generation Case: {mesh_case_id!r}")
    relative = entry.get("lifecycle_contract")
    if relative is None:
        return None
    if not isinstance(relative, str) or not relative:
        raise ValueError("Case lifecycle_contract must be a non-empty relative path.")
    contract_path = Path(relative)
    if contract_path.is_absolute() or ".." in contract_path.parts:
        raise ValueError("Case lifecycle contract path must stay within grid/.")
    contract_file = (root / "grid" / contract_path).resolve()
    try:
        contract_file.relative_to((root / "grid").resolve())
    except ValueError as error:
        raise ValueError("Case lifecycle contract escapes grid/.") from error
    contract = json.loads(contract_file.read_text(encoding="utf-8"))
    errors = validate_lifecycle_contract(
        contract, expected_case_id=mesh_case_id
    )
    if errors:
        raise ValueError(
            f"Invalid lifecycle contract for {mesh_case_id}: " + "; ".join(errors)
        )
    selected = set(contract["verification_stages"])
    stages = []
    for stage in contract["stages"]:
        implementations = stage.get("implementations", [])
        variants = [
            {"id": item["id"], "kind": item["kind"], "status": item["status"]}
            for item in implementations if isinstance(item, dict)
        ]
        stages.append({
            "id": stage["id"],
            "type": stage["type"],
            "implementation_status": stage["implementation_status"],
            "verification_status": stage["verification_status"],
            "in_current_scope": stage["id"] in selected,
            "implementations": variants,
        })
    return {
        "contract_version": contract["contract_version"],
        "verification_scope": contract["verification_scope"],
        "verification_stages": list(contract["verification_stages"]),
        "stages": stages,
    }


def _lifecycle_workflow_limit(
    repository_root: Path, mesh_entry: dict,
) -> int | None:
    """Return the final executable workflow step for the declared milestone."""
    relative = mesh_entry.get("lifecycle_contract")
    if relative is None:
        return None
    if not isinstance(relative, str) or not relative:
        raise ValueError("Case lifecycle_contract must be a non-empty relative path.")
    contract_path = Path(relative)
    if contract_path.is_absolute() or ".." in contract_path.parts:
        raise ValueError("Case lifecycle contract path must stay within grid/.")
    contract_file = (repository_root / "grid" / contract_path).resolve()
    try:
        contract_file.relative_to((repository_root / "grid").resolve())
    except ValueError as error:
        raise ValueError("Case lifecycle contract escapes grid/.") from error
    contract = json.loads(contract_file.read_text(encoding="utf-8"))
    errors = validate_lifecycle_contract(
        contract, expected_case_id=str(mesh_entry.get("id", ""))
    )
    if errors:
        raise ValueError(
            f"Invalid lifecycle contract for {mesh_entry.get('id')}: "
            + "; ".join(errors)
        )
    stages = {stage["id"]: stage for stage in contract["stages"]}
    selected = contract["verification_stages"]
    workflow_order = (
        "stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow",
        "oneflow_cfd_solve",
    )
    required_step = 0
    for stage_id in selected:
        stage_type = stages[stage_id]["type"]
        workflow_stage = _LIFECYCLE_WORKFLOW_STAGES.get(stage_type)
        if workflow_stage is None:
            raise ValueError(
                f"Lifecycle stage {stage_id!r} ({stage_type}) has no executable "
                "Mesh-to-CFD workflow adapter yet."
            )
        required_step = max(required_step, workflow_order.index(workflow_stage))
    return required_step


def build_mesh_validation_cases(
    repository_root: Path, mesh_case_id: str, cfd_template_id: str,
    implementation_id: str | None = None,
) -> list[dict]:
    """Build the current STL -> Gmsh -> CGNS -> OneFLOW -> CFD route."""
    root = Path(repository_root).resolve()
    catalog = _catalog(root)
    mesh = next((x for x in _mesh_validation_entries(catalog) if x.get("id") == mesh_case_id), None)
    if mesh is None:
        raise ValueError(f"Unknown mesh-generation Case: {mesh_case_id!r}")
    execution = _resolve_mesh_execution(mesh, implementation_id)
    implementation = execution.get("kind", "oneflow")
    if (
        mesh.get("group") != "STL to Gmsh"
        or implementation not in {"oneflow", "python", "hybrid", "cpp", "existing_mesh"}
    ):
        raise ValueError(
            f"Case {mesh_case_id!r} is not a supported Mesh-to-CFD validation entry."
        )
    validation_scope = mesh.get("mesh_validation", True)
    if validation_scope is False:
        raise ValueError(
            f"Case {mesh_case_id!r} is not enabled for Mesh-to-CFD validation."
        )
    if validation_scope not in (True, "cfd_smoke"):
        raise ValueError(
            f"Unsupported Mesh-to-CFD validation scope for {mesh_case_id!r}: "
            f"{validation_scope!r}"
        )
    template = next((x for x in _CFD_TEMPLATES if x["id"] == cfd_template_id), None)
    if template is None:
        raise ValueError(f"Unknown CFD template: {cfd_template_id!r}")

    mesh_directory = str(mesh["directory"])
    mesh_dir = root / mesh_directory
    # Multi-implementation Cases keep their executable templates in sibling
    # language directories (cpp/, hybrid/, python/). Stage only the selected
    # implementation; copying the shared parent would leak every sibling into
    # the runtime workspace and produce paths such as cpp/stl_to_gmsh/hybrid.
    resolved_implementation_id = execution.get("_resolved_implementation_id")
    implementation_variants = (mesh.get("execution") or {}).get("implementations", [])
    # Multi-implementation Cases keep each language's runtime template in a
    # sibling directory. Stage only the selected variant for Python as well as
    # Hybrid/C++; single-implementation Python Cases retain their legacy layout.
    if resolved_implementation_id and len(implementation_variants) > 1:
        selected_variant = next(
            (
                item for item in implementation_variants
                if item.get("id") == resolved_implementation_id
            ),
            None,
        )
        workspace_component = (
            (
                selected_variant.get("workspace_component")
                or selected_variant.get("target_kind")
                or resolved_implementation_id
            )
            if selected_variant is not None else None
        )
        if isinstance(workspace_component, str) and workspace_component:
            # Some legacy single-implementation entries already point directly
            # at their language directory. Do not append the same component twice.
            if mesh_dir.name != workspace_component:
                variant_directory = mesh_dir / workspace_component
            else:
                variant_directory = mesh_dir
            shared_manifest = mesh_dir / "expected.json"
            if variant_directory.is_dir() and (
                (variant_directory / "expected.json").is_file()
                or shared_manifest.is_file()
            ):
                # Stage only the selected implementation. A route-level manifest
                # may be shared without copying it into each language directory.
                mesh_dir = variant_directory
                mesh_directory = mesh_dir.relative_to(root).as_posix()
    if implementation == "oneflow":
        msh = _setting(mesh_dir / "script/grid.txt", "targetGridFileName")
    else:
        expected_path = mesh_dir / "expected.json"
        if not expected_path.is_file():
            shared_expected_path = mesh_dir.parent / "expected.json"
            if shared_expected_path.is_file():
                expected_path = shared_expected_path
        if not expected_path.is_file():
            # Older/local catalogs may point at a geometry-family directory
            # while the executable Python Case lives in a nested workflow
            # directory. Prefer the Case script's directory when it owns the
            # expected artifact manifest; do not copy manifests upward.
            script_value = execution.get("script")
            if isinstance(script_value, str) and script_value:
                script_relative = Path(script_value)
                if (
                    not script_relative.is_absolute()
                    and ".." not in script_relative.parts
                    and script_relative.suffix.lower() == ".py"
                ):
                    script_path = root / script_relative
                    script_expected = script_path.parent / "expected.json"
                    if script_path.is_file() and script_expected.is_file():
                        mesh_dir = script_path.parent
                        mesh_directory = mesh_dir.relative_to(root).as_posix()
                        expected_path = script_expected
        if not expected_path.is_file():
            raise FileNotFoundError(
                f"Mesh Case {mesh_case_id!r} has no expected.json manifest "
                f"in its Case directory or Python script directory: {expected_path}"
            )
        expected = json.loads(expected_path.read_text(encoding="utf-8"))
        mesh_name = expected.get("artifact", {}).get("mesh_file")
        if (
            not isinstance(mesh_name, str)
            or not mesh_name.endswith(".msh")
            or Path(mesh_name).name != mesh_name
            or "\\" in mesh_name
        ):
            raise ValueError(
                f"Mesh Case {mesh_case_id!r} must declare artifact.mesh_file "
                "as a simple .msh filename."
            )
        msh = f"results/{mesh_name}"
    stem = Path(msh).stem
    cgns, native = f"results/{stem}.cgns", f"results/{stem}.oneflow.grid"
    bc_region_map = f"results/{stem}_bcRegionMap.txt"
    grid_info = f"results/{stem}.info.json"
    mesh_id, cgns_id, native_id = "gmsh_mesh", "cgns_mesh", "oneflow_grid"
    cfd_config = root / template["directory"] / "script/cfd.txt"
    steps = [
        {"id": "stl_to_gmsh", "directory": mesh_directory,
         "runtime_directory": "stl_to_gmsh",
         "outputs": (
             [{"id": mesh_id, "path": msh, "parameter_file": "script/grid.txt",
               "setting": "targetGridFileName"}]
             if implementation == "oneflow"
             else [{"id": mesh_id, "path": msh}]
         ),
         "validation": {"kind": "gmsh_msh4", "path": msh}},
        {"id": "gmsh_to_cgns", "directory": "grid/conversion/gmsh_to_cgns",
         "runtime_directory": "gmsh_to_cgns",
         "depends_on": ["stl_to_gmsh"],
         "inputs": [{"artifact": mesh_id, "setting": "sourceGridFileName",
                     "parameter_file": "script/grid.txt"}],
         "outputs": [{"id": cgns_id, "path": cgns,
                      "parameter_file": "script/grid.txt",
                      "setting": "targetGridFileName"}]},
        {"id": "cgns_to_oneflow",
         "directory": "grid/conversion/cgns_to_oneflow",
         "runtime_directory": "cgns_to_oneflow",
         "depends_on": ["gmsh_to_cgns"],
         "inputs": [{"artifact": cgns_id, "setting": "sourceGridFileName",
                     "parameter_file": "script/grid.txt"}],
         "outputs": [
             {"id": native_id, "path": native,
              "parameter_file": "script/grid.txt",
              "setting": "targetGridFileName"},
             {"id": "bc_region_map", "path": bc_region_map,
              "parameter_file": "script/grid.txt",
              "setting": "bcRegionMapFile"},
             {"id": "grid_info", "path": grid_info,
              "parameter_file": "script/grid.txt",
              "setting": "gridInfoFileName"},
         ]},
        {"id": "oneflow_cfd_solve",
         "directory": template["directory"],
         "runtime_directory": "oneflow_cfd_solve",
         "depends_on": ["cgns_to_oneflow"],
         "inputs": [
             {"artifact": native_id, "setting": "gridFileName",
              "parameter_file": "script/cfd.txt"},
             {"artifact": "bc_region_map", "setting": "bcRegionMapFile",
              "parameter_file": "script/cfd.txt"},
         ],
         "outputs": [
             {"id": "residual", "path": _setting(cfd_config, "resFile")},
             {"id": "restart", "path": _setting(cfd_config, "flowFile")},
             {"id": "visual", "path": _setting(cfd_config, "visualFile")},
         ]},
    ]
    workflow_limit = _lifecycle_workflow_limit(root, mesh)
    if workflow_limit is not None:
        steps = steps[:workflow_limit + 1]
    return steps


def _external(path: Path) -> Path:
    resolved = path.expanduser().resolve()
    try:
        resolved.relative_to(REPOSITORY_ROOT)
    except ValueError:
        return resolved
    raise ValueError(f"Run data must stay outside the source repository: {resolved}")


def mesh_validation_workspace(
    repository_root: Path, mesh_case_id: str, operating_mode: str | None = None,
    implementation_id: str | None = None,
) -> Path:
    """Return a Case-owned workspace keyed by geometry family, source and method."""
    root = Path(repository_root).resolve()
    entry = next(
        (item for item in _mesh_validation_entries(_catalog(root)) if item.get("id") == mesh_case_id),
        None,
    )
    if entry is None:
        raise ValueError(f"Unknown mesh-generation Case: {mesh_case_id!r}")
    implementations = (entry.get("execution") or {}).get("implementations", [])
    implementation_component = None
    if not isinstance(implementations, list):
        raise ValueError(
            f"Mesh Case {mesh_case_id!r} execution.implementations must be a list."
        )
    selection = None
    # A shared workspace lookup is not an execution choice. For multi-variant
    # Cases, return the common parent until the caller supplies an ID.
    if implementations and (implementation_id is not None or len(implementations) == 1):
        selection = resolve_case_implementation(
            mesh_case_id, implementations, implementation_id,
            require_executable=False,
        )
    elif implementation_id is not None:
        resolve_case_implementation(
            mesh_case_id, implementations, implementation_id,
            require_executable=False,
        )
    selected = selection.implementation if selection is not None else None
    if selected is not None:
        selected_id = selection.implementation_id
        workspace_component = (
            selected.get("workspace_component")
            or selected.get("target_kind")
            or selected_id
        )
        if (
            not isinstance(workspace_component, str)
            or not workspace_component
            or not workspace_component[0].isalnum()
            or any(
                not (character.islower() or character.isdigit() or character == "_")
                for character in workspace_component
            )
        ):
            raise ValueError(
                f"Invalid geometry implementation workspace component: "
                f"{workspace_component!r}"
            )
        if (
            len(implementations) > 1
            or "workspace_component" in selected
            or "target_kind" in selected
        ):
            implementation_component = workspace_component
    elif implementation_id is not None:
        raise ValueError(
            f"Case {mesh_case_id!r} does not declare geometry implementations."
        )
    case_directory = Path(entry["directory"])
    if (
        case_directory.is_absolute()
        or ".." in case_directory.parts
        or len(case_directory.parts) < 2
        or case_directory.parts[0] != "grid"
    ):
        raise ValueError(
            f"Mesh validation Case must be located below grid/: {case_directory}"
        )

    geometry = _mesh_geometry_contract(entry)
    execution = entry.get("execution") or {}
    if (
        implementation_component is None
        and geometry.get("benchmark_family") == "pipe_tee"
        and geometry.get("geometry_variant") == "circular_duct"
        and execution.get("kind") == "python"
        and len(implementations) <= 1
    ):
        # Single-implementation Circular Duct routes still need an explicit
        # language component so Python evidence cannot collide with C++ runs.
        implementation_component = "python"
    if (
        operating_mode is not None
        and geometry.get("benchmark_family") != "pipe_tee"
        and operating_mode != geometry.get("operating_mode")
    ):
        raise ValueError("Operating mode selection is only supported by a T-junction Case.")
    base = UserDataPaths.discover().mesh_validation
    if geometry:
        # A validation experiment may share the same physical geometry source
        # while intentionally using a distinct algorithm/configuration variant.
        # Keep its runtime evidence isolated without falsifying geometry_source.
        workspace_variant = geometry.get("workspace_variant", geometry["geometry_source"])
        identity_workspace = (
            base / geometry["benchmark_family"]
            / geometry["geometry_variant"]
            / workspace_variant
            / geometry["volume_mesh_method"]
        )
        selected_mode = operating_mode or geometry.get("operating_mode")
        if geometry["benchmark_family"] == "pipe_tee":
            # T-junctions retain their established default operating mode.
            selected_mode = selected_mode or DEFAULT_PIPE_TEE_OPERATING_MODE
            if selected_mode not in PIPE_TEE_OPERATING_MODES:
                raise ValueError(f"Unsupported T-junction operating mode: {selected_mode!r}")
        if selected_mode is not None:
            if (
                not isinstance(selected_mode, str)
                or not selected_mode
                or not selected_mode[0].isalnum()
                or any(
                    not (character.islower() or character.isdigit() or character == "_")
                    for character in selected_mode
                )
            ):
                raise ValueError(f"Invalid mesh operating mode: {selected_mode!r}")
            # The operating mode is always the final directory component.
            workspace = identity_workspace / selected_mode
            return workspace / implementation_component if implementation_component else workspace
        if operating_mode is not None:
            raise ValueError(
                f"Operating mode {operating_mode!r} cannot be applied to "
                f"mesh Case {mesh_case_id!r} without a geometry identity."
            )
        # Keep older geometry contracts isolated until they declare a mode.

    if operating_mode is not None:
        raise ValueError("Operating mode selection is only supported by a T-junction Case.")

    # Preserve collision protection for older catalog entries that have not
    # adopted the explicit geometry identity contract yet.
    relative_case = Path(*case_directory.parts[1:])
    current_parts = relative_case.parts
    overlapping = False
    for other in _mesh_validation_entries(_catalog(root)):
        if other.get("id") == mesh_case_id:
            continue
        other_directory = Path(str(other.get("directory", "")))
        if (
            other_directory.is_absolute()
            or ".." in other_directory.parts
            or len(other_directory.parts) < 2
            or other_directory.parts[0] != "grid"
        ):
            continue
        other_parts = Path(*other_directory.parts[1:]).parts
        if (
            current_parts[:len(other_parts)] == other_parts
            or other_parts[:len(current_parts)] == current_parts
        ):
            overlapping = True
            break
    workspace = base / relative_case
    if overlapping:
        workspace = workspace / f"case-{mesh_case_id}"
    return workspace / implementation_component if implementation_component else workspace


def project_mesh_validation_workspace(project_directory: Path) -> Path:
    """Return the stable validation directory belonging to one generated mesh project."""
    project_root = _external(project_directory)
    return project_root / "validation"


def reset_mesh_validation_workspace(path: Path) -> Path:
    """Clear and recreate one validation workspace without touching its mesh project."""
    workspace = _external(path)
    if workspace.is_symlink():
        raise ValueError(f"Mesh validation workspace must not be a symbolic link: {workspace}")
    if workspace.exists():
        shutil.rmtree(workspace)
    workspace.mkdir(parents=True, exist_ok=False)
    return workspace


def create_mesh_validation_run_workspace(path: Path, run_id: str | None = None) -> Path:
    """Create an isolated, timestamped run directory without deleting history."""
    requested_workspace = Path(path).expanduser()
    if requested_workspace.is_symlink():
        raise ValueError(
            f"Mesh validation workspace must not be a symbolic link: {requested_workspace}"
        )
    workspace = _external(requested_workspace)
    workspace.mkdir(parents=True, exist_ok=True)
    identifier = (run_id or uuid.uuid4().hex).replace("-", "")
    if not identifier or not re.fullmatch(r"[A-Za-z0-9]+", identifier):
        raise ValueError("Mesh validation run ID must contain only letters and digits.")
    timestamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_directory = workspace / f"run-{timestamp}-{identifier[:8]}"
    run_directory.mkdir(parents=False, exist_ok=False)
    return run_directory

def _promote_latest_mesh_validation_run(path: Path) -> Path:
    """Flatten the latest legacy run folder into the project validation root."""
    requested = Path(path).expanduser()
    if requested.is_symlink():
        raise ValueError(f"Mesh validation workspace must not be a symbolic link: {requested}")
    workspace = _external(requested)
    if not workspace.is_dir():
        return reset_mesh_validation_workspace(workspace)
    run_directories = [
        child for child in workspace.iterdir()
        if child.is_dir() and not child.is_symlink() and child.name.startswith("run-")
    ]
    other_entries = [child for child in workspace.iterdir() if child not in run_directories]
    if not run_directories or other_entries:
        return reset_mesh_validation_workspace(workspace)
    latest = max(run_directories, key=lambda child: child.stat().st_mtime)
    for artifact in latest.iterdir():
        destination = workspace / artifact.name
        if destination.exists() or destination.is_symlink():
            raise ValueError(
                f"Cannot flatten legacy validation run; destination already exists: {destination}"
            )
        shutil.move(str(artifact), str(destination))
    for old_run in run_directories:
        shutil.rmtree(old_run)
    return workspace


def prepare_mesh_validation_run_workspace(
    path: Path, *, preserve_history: bool = False, run_id: str | None = None,
) -> Path:
    """Prepare the stable case workspace; keep the latest run directly at its root."""
    # Validation outputs are already isolated by mesh-case directory. A second
    # timestamped directory adds no useful separation and complicates artifact
    # discovery, so GUI runs and explicit stage roots share the same layout.
    del preserve_history, run_id
    return _promote_latest_mesh_validation_run(path)


def list_mesh_validation_runs(workspace: Path) -> list[dict]:
    """List durable run folders recursively; reports and metadata are authoritative."""
    root = Path(workspace).expanduser().resolve()
    if not root.is_dir():
        return []
    candidates: set[Path] = set()
    if (root / "mesh-validation-report.json").is_file() or (root / "mesh-validation-run.json").is_file():
        candidates.add(root)
    for filename in ("mesh-validation-report.json", "mesh-validation-run.json"):
        for marker in root.rglob(filename):
            if marker.is_file() and not marker.is_symlink():
                candidates.add(marker.parent)
    for stage_log in root.rglob("mesh-validation.log"):
        if stage_log.is_file() and not stage_log.is_symlink():
            run_directory = stage_log.parent.parent.parent
            try:
                run_directory.relative_to(root)
            except ValueError:
                continue
            candidates.add(run_directory)
    records = []
    for directory in candidates:
        report, metadata = {}, {}
        report_path = directory / "mesh-validation-report.json"
        metadata_path = directory / "mesh-validation-run.json"
        for path, target in ((report_path, report), (metadata_path, metadata)):
            try:
                value = json.loads(path.read_text(encoding="utf-8"))
                if isinstance(value, dict):
                    target.update(value)
            except (OSError, json.JSONDecodeError):
                pass
        started = report.get("started_at") or report.get("started_at_utc") or metadata.get("started_at_utc")
        if not started:
            try:
                started = datetime.fromtimestamp(
                    directory.stat().st_mtime, timezone.utc
                ).isoformat(timespec="seconds")
            except OSError:
                started = "unknown"
        recoverable = bool(metadata) or any(
            (directory / stage / "results" / "mesh-validation.log").is_file()
            for stage in _RECOVERABLE_STAGE_IDS
        )
        status = str(report.get("status") or ("RECOVERABLE" if recoverable else "UNKNOWN")).upper()
        records.append({
            "directory": str(directory),
            "mesh_case_id": str(report.get("mesh_case_id") or metadata.get("mesh_case_id") or "unknown"),
            "started_at": str(started),
            "status": status,
            "report_available": report_path.is_file(),
        })
    return sorted(records, key=lambda item: item["started_at"], reverse=True)


def _sha256_file(path: Path) -> str:
    """Hash a file incrementally so large CFD artifacts do not exhaust memory."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _artifact_category(relative_path: Path) -> str:
    """Classify a persisted run file for the result browser."""
    path = Path(relative_path)
    name = path.name.lower()
    suffix = path.suffix.lower()
    parts = {part.lower() for part in path.parts}
    if suffix in {".log", ".out", ".err"} or "logs" in parts:
        return "Logs"
    if "oneflow_cfd_solve" in parts or suffix in {".dat", ".plt", ".res", ".restart", ".flow"}:
        return "CFD Results"
    if suffix in {".stl", ".step", ".stp", ".iges", ".igs", ".brep", ".geo"}:
        return "Geometry"
    if suffix in {".msh", ".cgns"} or name.endswith(".oneflow.grid"):
        return "Volume Mesh"
    if suffix in {".json", ".txt", ".csv", ".yaml", ".yml"}:
        return "Reports"
    return "Other"


def _collect_run_artifacts(run_root: Path, report_path: Path | None = None) -> list[dict]:
    """Inventory real run files using portable paths and content checksums.

    The report is deliberately excluded because it contains this inventory.
    Symlinks and transient atomic-write files are not followed or recorded.
    """
    root = Path(run_root).expanduser().resolve()
    excluded_report = Path(report_path).expanduser().resolve() if report_path is not None else None
    records = []
    if not root.is_dir():
        return records
    for candidate in sorted(root.rglob("*"), key=lambda item: item.as_posix().casefold()):
        try:
            if candidate.is_symlink() or not candidate.is_file():
                continue
            resolved = candidate.resolve()
            if excluded_report is not None and resolved == excluded_report:
                continue
            relative = candidate.relative_to(root)
            if candidate.name.startswith(".") and candidate.name.endswith(".tmp"):
                continue
            digest = _sha256_file(candidate)
            records.append({
                "path": relative.as_posix(),
                "name": candidate.name,
                "stage": relative.parts[0] if len(relative.parts) > 1 else "run",
                "category": _artifact_category(relative),
                "size_bytes": candidate.stat().st_size,
                "sha256": digest,
            })
        except (OSError, ValueError):
            # A file disappearing during inventory is not a recorded artifact.
            continue
    return records


def _artifact_file_state(relative_path: str, base_directory: Path | None) -> tuple[str, Path | None]:
    """Resolve a manifest path safely and report its current availability."""
    if base_directory is None:
        return "Unresolved", None
    relative = Path(relative_path)
    if relative.is_absolute() or ".." in relative.parts:
        return "Unsafe path", None
    try:
        root = Path(base_directory).expanduser().resolve()
        candidate = (root / relative).resolve()
        candidate.relative_to(root)
        return ("Available" if candidate.is_file() else "Missing", candidate)
    except (OSError, ValueError):
        return "Unsafe path", None


_RECOVERABLE_STAGE_IDS = (
    "stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve",
)


def recover_mesh_validation_run(run_directory: Path) -> dict:
    """Rebuild a cautious result view from durable stage logs and run artifacts.

    This is evidence recovery, not a replay of the original workflow. A stage
    is marked PASS/FAIL only when its own durable log contains the terminal
    status line emitted by the stage runner.
    """
    root = Path(run_directory).expanduser().resolve()
    if not root.is_dir():
        raise NotADirectoryError(f"Mesh validation run directory not found: {root}")

    metadata_path = root / "mesh-validation-run.json"
    run_metadata = {}
    metadata_status = "missing"
    if metadata_path.is_file():
        try:
            candidate_metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
            if (
                isinstance(candidate_metadata, dict)
                and candidate_metadata.get("schema") == "oneflow.mesh-validation-run"
                and candidate_metadata.get("version") == 1
            ):
                run_metadata = candidate_metadata
                metadata_status = "readable"
            else:
                metadata_status = "unsupported"
        except (OSError, json.JSONDecodeError):
            metadata_status = "unreadable"

    stage_names = {
        "stl_to_gmsh": "mesh_generation",
        "gmsh_to_cgns": "gmsh_to_cgns",
        "cgns_to_oneflow": "cgns_to_oneflow",
        "oneflow_cfd_solve": "cfd_smoke",
    }
    stages: dict[str, dict] = {}
    recovered_steps = []
    stage_logs: list[tuple[str, Path, str]] = []
    console_path = root / "mesh-validation-console.log"
    try:
        console_text = console_path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        console_text = ""
    for case_id in _RECOVERABLE_STAGE_IDS:
        log_path = root / case_id / "results" / "mesh-validation.log"
        stage_name = stage_names[case_id]
        log_text = ""
        if log_path.is_file():
            try:
                log_text = log_path.read_text(encoding="utf-8", errors="replace")
                stage_logs.append((case_id, log_path, log_text))
            except OSError:
                pass
        status_pattern = rf"^\[{re.escape(case_id)}\] (succeeded|failed|cancelled|skipped):\s*(.*)$"
        matches = list(re.finditer(status_pattern, log_text, re.MULTILINE))
        if not matches:
            # Older runs persisted the wrapper outcome only in the durable
            # worker console log, not in each stage's own log.
            matches = list(re.finditer(status_pattern, console_text, re.MULTILINE))
        if not matches:
            status = "NOT_CHECKED"
            message = (
                "Stage log exists, but has no terminal status record."
                if log_text else
                "No durable stage or console status record was found."
            )
            recovered_steps.append({
                "case_id": case_id, "status": "unknown", "message": message,
            })
        else:
            match = matches[-1]
            outcome, message = match.group(1), match.group(2).strip()
            status = {
                "succeeded": "PASS", "failed": "FAIL",
                "cancelled": "NOT_RUN", "skipped": "NOT_RUN",
            }[outcome]
            recovered_steps.append({
                "case_id": case_id, "status": outcome, "message": message,
            })
        stages[stage_name] = stage_result(status, message)

    # The existing-MSH input path uses a synthetic command marker. Preserve
    # that distinction when its stage log is available.
    producer_log = next((entry[2] for entry in stage_logs if entry[0] == "stl_to_gmsh"), "")
    first_line = producer_log.splitlines()[0] if producer_log.splitlines() else ""
    is_existing_mesh = run_metadata.get("mesh_input_mode") == "existing_mesh"
    if first_line.startswith("$ "):
        try:
            command = json.loads(first_line[2:])
        except (TypeError, json.JSONDecodeError):
            command = None
        is_existing_mesh = is_existing_mesh or (
            isinstance(command, list) and bool(command)
            and command[0] == "<copy-existing-mesh>"
        )
    if is_existing_mesh:
        stages["existing_msh_input"] = stages.pop("mesh_generation")

    stages["mesh_quality"] = stage_result(
        "NOT_CHECKED", "Recovery does not rerun mesh-quality acceptance checks."
    )
    stages["cfd_accuracy"] = stage_result(
        "NOT_CHECKED", "A recovered run cannot establish CFD physical accuracy."
    )

    metrics: dict = {}
    mesh_summary = None
    validation_path = root / "stl_to_gmsh" / "results" / "mesh-validation.json"
    if validation_path.is_file():
        try:
            candidate = json.loads(validation_path.read_text(encoding="utf-8"))
            if isinstance(candidate, dict):
                mesh_summary = candidate
                metrics = {
                    key: candidate[key] for key in (
                        "nodes", "elements", "tetrahedron_elements",
                    )
                    if isinstance(candidate.get(key), (int, float))
                }
                quality = candidate.get("tetrahedron_quality")
                if isinstance(quality, dict):
                    for source_key, metric_key in (
                        ("minimum_quality", "tetrahedron_mean_ratio_minimum"),
                        ("mean_quality", "tetrahedron_mean_ratio_mean"),
                        ("minimum_volume", "tetrahedron_minimum_volume"),
                        ("total_volume", "tetrahedron_total_volume"),
                    ):
                        value = quality.get(source_key)
                        if isinstance(value, (int, float)):
                            metrics[metric_key] = value
                    for percentile, value in quality.get("quality_percentiles", {}).items():
                        if isinstance(value, (int, float)):
                            metrics[f"tetrahedron_mean_ratio_{percentile}"] = value
                    for threshold, count in quality.get("quality_below_threshold_counts", {}).items():
                        if isinstance(count, int):
                            suffix = threshold.replace(".", "_")
                            metrics[f"tetrahedron_mean_ratio_below_{suffix}_count"] = count
                groups = candidate.get("physical_groups")
                if isinstance(groups, list):
                    metrics["physical_group_count"] = len(groups)
        except (OSError, json.JSONDecodeError):
            mesh_summary = {"recovery_warning": "Mesh validation evidence is unreadable."}

    verified_lineage = []
    lineage_warnings = []
    suffix = ".geometry-lineage.json"
    for sidecar in sorted(root.rglob("*" + suffix)):
        artifact = sidecar.with_name(sidecar.name[:-len(suffix)])
        try:
            record = _read_geometry_artifact_lineage(artifact)
            verified_lineage.append({
                "artifact": artifact.relative_to(root).as_posix(),
                "role": record["artifact"].get("role", "unknown"),
                "parent_artifact": record.get("parent_artifact"),
                "geometry_lineage": record["geometry_lineage"],
            })
        except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as error:
            lineage_warnings.append(
                f"{sidecar.relative_to(root).as_posix()}: {error}"
            )

    geometry_lineage = (
        dict(verified_lineage[0]["geometry_lineage"]) if verified_lineage else {
            "provenance": {
                "kind": "unknown",
                "notes": "No checksum-verified geometry lineage sidecar was recovered.",
            }
        }
    )
    if verified_lineage:
        geometry_lineage["recovered_artifacts"] = verified_lineage

    artifacts = {
        "run_directory": str(root),
        "files": _collect_run_artifacts(root, root / "mesh-validation-report.json"),
    }
    if console_path.is_file():
        artifacts["console_log"] = console_path.name
    for metadata_key, artifact_key in (
        ("source_mesh_file", "source_mesh"),
        ("source_stl_file", "source_stl"),
    ):
        source_value = run_metadata.get(metadata_key)
        if isinstance(source_value, str) and source_value:
            artifacts[artifact_key] = source_value

    warnings = [
        "The original run report was not available; the original overall exit code and completion time cannot be reconstructed.",
        "Only terminal stage records in durable stage or console logs are treated as PASS, FAIL, or NOT_RUN.",
    ]
    warnings.extend(lineage_warnings)
    if metadata_status in {"unsupported", "unreadable"}:
        warnings.append("The run metadata file exists but could not be read as a supported record.")
    elif metadata_status == "missing":
        warnings.append("No run metadata was available; the original Case ID and launch settings cannot be reconstructed.")
    return {
        "schema": "oneflow.run-report",
        "version": 1,
        "workflow": "Mesh-to-CFD Validation (recovered evidence)",
        "status": "recovered",
        "exit_code": None,
        "stages": stages,
        "metrics": metrics,
        "artifacts": artifacts,
        "run_directory": str(root),
        "run_id": run_metadata.get("run_id"),
        "mesh_case_id": run_metadata.get("mesh_case_id"),
        "mesh_implementation": run_metadata.get("mesh_implementation"),
        "mesh_input_mode": run_metadata.get("mesh_input_mode"),
        "source_mesh_file": run_metadata.get("source_mesh_file"),
        "source_stl_file": run_metadata.get("source_stl_file"),
        "cfd_template_id": run_metadata.get("cfd_template_id"),
        "max_steps": run_metadata.get("max_steps"),
        "started_at_utc": run_metadata.get("started_at_utc"),
        "steps": recovered_steps,
        "mesh_summary": mesh_summary,
        "geometry_lineage": geometry_lineage,
        "recovery": {
            "mode": "evidence_reconstruction",
            "recovered_at_utc": datetime.now(timezone.utc).isoformat(),
            "warnings": warnings,
            "verified_geometry_sidecars": len(verified_lineage),
            "run_metadata_status": metadata_status,
        },
    }


def _format_mesh_validation_stage_log(
    case_id: str, command: list[str], output: list[str], status: str, message: str,
) -> str:
    """Serialize command output and the authoritative terminal stage outcome."""
    lines = ["$ " + json.dumps(command, ensure_ascii=True), *output,
             f"[{case_id}] {status}: {message}"]
    return "\n".join(lines) + "\n"


def _persist_graph_stage_outcomes(result, plan, run_root: Path) -> None:
    """Persist final graph outcomes after dependency and output checks finish."""
    steps_by_id = {step.case_id: step for step in plan.steps}
    for outcome in result.cases:
        step = steps_by_id.get(outcome.case_id)
        if step is None:
            continue
        runtime_directory = step.runtime_directory or Path("cases") / step.case_id
        log_path = Path(run_root) / runtime_directory / "results" / "mesh-validation.log"
        command: list[str] = []
        output: list[str] = []
        if log_path.is_file():
            try:
                lines = log_path.read_text(encoding="utf-8", errors="replace").splitlines()
            except OSError:
                lines = []
            if lines and lines[0].startswith("$ "):
                try:
                    parsed_command = json.loads(lines[0][2:])
                    if isinstance(parsed_command, list) and all(
                        isinstance(value, str) for value in parsed_command
                    ):
                        command = parsed_command
                except json.JSONDecodeError:
                    pass
                output = lines[1:]
            else:
                output = lines
            if output and re.match(
                rf"^\[{re.escape(outcome.case_id)}\] (succeeded|failed|cancelled|skipped):",
                output[-1],
            ):
                output.pop()
        if outcome.return_code is not None:
            output.append(f"Process return code: {outcome.return_code}")
        if outcome.output_errors:
            output.append(
                "Process output errors: "
                + json.dumps(outcome.output_errors, ensure_ascii=True)
            )
        if outcome.cleanup is not None:
            output.append(
                "Process cleanup: "
                + json.dumps(outcome.cleanup.to_dict(), ensure_ascii=True)
            )
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(
            _format_mesh_validation_stage_log(
                outcome.case_id, command, output, outcome.status, outcome.message
            ),
            encoding="utf-8", newline="\n",
        )


def _graph_step_records(result) -> list[dict[str, object]]:
    """Serialize final graph outcomes and their structured process evidence."""
    return [
        {
            "case_id": item.case_id,
            "status": item.status,
            "message": item.message,
            "return_code": item.return_code,
            "cleanup": item.cleanup.to_dict() if item.cleanup is not None else None,
            "output_errors": list(item.output_errors),
        }
        for item in result.cases
    ]


def run_report_stage_rows(report: dict) -> tuple[tuple[str, str, str], ...]:
    """Return display-ready stage rows from a shared run report."""
    stages = report.get("stages", {})
    if not isinstance(stages, dict):
        raise ValueError("Run report stages must be an object.")
    return tuple(
        (
            str(name),
            str(result.get("status", "UNKNOWN")),
            str(result.get("message", "")),
        )
        for name, result in stages.items()
        if isinstance(result, dict)
    )


def native_mesh_validation_rows(report: dict) -> tuple[dict, ...]:
    """Read native C++ validator evidence referenced by a shared run report."""
    artifacts = report.get("artifacts") or {}
    if not isinstance(artifacts, dict):
        return ()
    manifest = artifacts.get("files", [])
    if not isinstance(manifest, list):
        return ({
            "kind": "diagnostic", "status": "INVALID",
            "path": "<artifact manifest>",
            "message": "Run report artifacts.files must be a list.",
        },)
    run_directory = artifacts.get("run_directory") or report.get("run_directory")
    if not isinstance(run_directory, str) or not run_directory.strip():
        return ()
    try:
        root = Path(run_directory).expanduser().resolve()
    except (OSError, RuntimeError, ValueError) as error:
        return ({
            "kind": "diagnostic", "status": "INVALID",
            "path": "<run directory>", "message": f"Invalid run directory: {error}",
        },)

    rows = []
    candidates = []
    for entry in manifest:
        if not isinstance(entry, dict):
            continue
        relative_value = entry.get("path")
        if not isinstance(relative_value, str) or not relative_value:
            continue
        relative = Path(relative_value)
        if relative.suffix.lower() == ".json":
            candidates.append(relative_value)

    for relative_value in sorted(set(candidates)):
        relative = Path(relative_value)
        try:
            if relative.is_absolute() or not relative.parts or ".." in relative.parts:
                raise ValueError("Artifact path must be a safe relative path.")
            candidate = (root / relative).resolve()
            candidate.relative_to(root)
            if not candidate.is_file():
                if relative.name.endswith((".msh.report.json", ".report.json")):
                    rows.append({
                        "kind": "diagnostic", "status": "MISSING",
                        "path": relative.as_posix(),
                        "message": "Native mesh report is listed in the artifact manifest but is missing.",
                    })
                continue
            try:
                document = json.loads(candidate.read_text(encoding="utf-8"))
            except (OSError, UnicodeError, json.JSONDecodeError) as error:
                if relative.name.endswith((".msh.report.json", ".report.json")):
                    rows.append({
                        "kind": "diagnostic", "status": "INVALID",
                        "path": relative.as_posix(),
                        "message": f"Cannot read native mesh report: {error}",
                    })
                continue
            if not isinstance(document, dict):
                if relative.name.endswith((".msh.report.json", ".report.json")):
                    rows.append({
                        "kind": "diagnostic", "status": "INVALID",
                        "path": relative.as_posix(),
                        "message": "Native mesh report must contain a JSON object.",
                    })
                continue
            if document.get("schema") != "oneflow.native-volume-mesh-report":
                if relative.name.endswith((".msh.report.json", ".report.json")):
                    rows.append({
                        "kind": "diagnostic", "status": "INVALID",
                        "path": relative.as_posix(),
                        "message": f"Unsupported native mesh report schema: {document.get('schema')!r}.",
                    })
                continue
            if document.get("version") != 1:
                rows.append({
                    "kind": "diagnostic", "status": "INVALID",
                    "path": relative.as_posix(),
                    "message": f"Unsupported native mesh report version: {document.get('version')!r}.",
                })
                continue
            validations = document.get("validations", [])
            if not isinstance(validations, list):
                rows.append({
                    "kind": "diagnostic", "status": "INVALID",
                    "path": relative.as_posix(),
                    "message": "Native mesh report validations must be a list.",
                })
                continue
            if not validations:
                rows.append({
                    "kind": "report", "status": "NO_VALIDATIONS",
                    "path": relative.as_posix(),
                    "message": (
                        f"Native pipeline failed before producing validator records: {document.get('error')}"
                        if str(document.get("status", "")).lower() == "failed" and document.get("error")
                        else "Native report contains no completed validator records."
                    ),
                })
                continue
            for index, validation in enumerate(validations):
                if not isinstance(validation, dict):
                    rows.append({
                        "kind": "diagnostic", "status": "INVALID",
                        "path": relative.as_posix(),
                        "message": f"Validation record [{index}] must be an object.",
                    })
                    continue
                validator_id = validation.get("validator_id")
                status = validation.get("status")
                message = validation.get("message", "")
                evidence = validation.get("evidence")
                errors = []
                if not isinstance(validator_id, str) or not validator_id.strip():
                    errors.append("validator_id must be a non-empty string")
                if not isinstance(status, str) or status not in {"PASS", "WARN", "FAIL"}:
                    errors.append("status must be PASS, WARN, or FAIL")
                if not isinstance(message, str):
                    errors.append("message must be a string")
                if not isinstance(evidence, dict):
                    errors.append("evidence must be a JSON object")
                if errors:
                    rows.append({
                        "kind": "diagnostic", "status": "INVALID",
                        "path": relative.as_posix(),
                        "message": f"Validation record [{index}] is invalid: " + "; ".join(errors),
                    })
                    continue
                rows.append({
                    "kind": "validation", "status": status,
                    "path": relative.as_posix(), "validator_id": validator_id,
                    "message": message, "evidence": evidence,
                })
        except (OSError, RuntimeError, ValueError) as error:
            rows.append({
                "kind": "diagnostic", "status": "INVALID",
                "path": relative_value,
                "message": f"Rejected native report artifact path: {error}",
            })
    return tuple(rows)


def geometry_lineage_rows(report: dict) -> tuple[tuple[str, str, str], ...]:
    """Return readable geometry-source and mesh-derivation rows from a run report."""
    lineage = report.get("geometry_lineage") or {}
    if not isinstance(lineage, dict):
        return ()
    provenance = lineage.get("provenance") or {}
    kind = str(provenance.get("kind", "unknown")).upper()
    notes = str(provenance.get("notes", ""))
    rows = [("Geometry provenance", kind, notes or "No verified source record is available.")]
    asset_id = lineage.get("asset_id")
    if asset_id:
        rows.append(("Geometry asset", "IDENTIFIED", str(asset_id)))
    if lineage.get("manifest_status"):
        rows.append(("Geometry manifest", "UNTRUSTED", str(lineage["manifest_status"])))
    source = lineage.get("source_representation") or {}
    if source:
        rows.append(("Source surface", "RECORDED",
                     f"{source.get('format', 'unknown')} | {source.get('path', 'unknown')} | SHA-256: {source.get('sha256', 'unknown')}"))
    generator = lineage.get("generator")
    if isinstance(generator, dict):
        if generator:
            name = str(generator.get("name", "unknown"))
            version = str(generator.get("version", "")).strip()
            source_sha256 = generator.get("source_sha256")
            details = " ".join(part for part in (name, version) if part)
            if source_sha256:
                details += f" | source SHA-256: {source_sha256}"
            rows.append(("Geometry generator", "RECORDED", details))
    elif isinstance(generator, str) and generator.strip():
        # Older and lightweight manifests may store the generator as a name.
        rows.append(("Geometry generator", "RECORDED", generator.strip()))
    elif generator is not None:
        rows.append(("Geometry generator", "UNRECOGNIZED", str(generator)))
    mesh = lineage.get("derived_mesh") or {}
    if mesh:
        rows.append(("Derived volume mesh", "RECORDED",
                     f"{mesh.get('format', 'unknown')} | {mesh.get('path', 'unknown')} | SHA-256: {mesh.get('sha256', 'unknown')}"))
    for artifact in lineage.get("downstream_artifacts", []):
        rows.append((
            str(artifact.get("role", "Derived artifact")),
            "RECORDED",
            f"{artifact.get('format', 'unknown')} | {artifact.get('path', 'unknown')} | SHA-256: {artifact.get('sha256', 'unknown')}",
        ))
    return tuple(rows)


def _geometry_lineage(
    mesh_entry: dict, source_stl: Path | None, mesh_file: Path | None,
    repository_root: Path, downstream_artifacts: list[dict] | None = None,
) -> dict:
    """Capture only verifiable source metadata and hashes for this validation run."""
    provenance = mesh_entry.get("geometry_provenance") or {
        "kind": "unknown",
        "notes": "No verified geometry provenance is registered for this source Case.",
    }
    lineage = {"provenance": provenance}
    geometry_contract = _mesh_geometry_contract(mesh_entry)
    if geometry_contract:
        lineage["benchmark_identity"] = geometry_contract
    manifest = None
    if source_stl is not None and source_stl.is_file():
        source_stl = source_stl.resolve()
        digest = _sha256_file(source_stl)
        try:
            source_label = source_stl.relative_to(repository_root.resolve()).as_posix()
        except ValueError:
            source_label = str(source_stl)
        stl_record = {
            "format": "STL", "path": source_label, "sha256": digest,
        }
        if geometry_contract.get("geometry_source") == "occ_native":
            lineage["auxiliary_surface_export"] = stl_record
        else:
            lineage["source_representation"] = stl_record
        manifest_path = source_stl.with_suffix(".geometry.json")
        if manifest_path.is_file():
            try:
                candidate = json.loads(manifest_path.read_text(encoding="utf-8"))
                if (
                    isinstance(candidate, dict)
                    and candidate.get("schema") in {
                        "oneflow.stl-geometry-manifest",
                        "oneflow.generated-geometry",
                    }
                    and candidate.get("stl_sha256") == digest
                ):
                    manifest = candidate
                else:
                    lineage["manifest_status"] = "invalid_or_checksum_mismatch"
            except (OSError, json.JSONDecodeError):
                lineage["manifest_status"] = "unreadable"
    if manifest is not None:
        lineage["asset_id"] = manifest.get("asset_id")
        lineage["geometry"] = manifest.get("geometry")
        lineage["definition_sha256"] = manifest.get("definition_sha256")
        lineage["generator"] = manifest.get("generator", {})
        lineage["provenance"] = {
            "kind": "generated",
            "notes": "Verified companion geometry manifest matches the source STL checksum.",
        }
    if mesh_file is not None and mesh_file.is_file():
        mesh_file = mesh_file.resolve()
        try:
            mesh_label = mesh_file.relative_to(repository_root.resolve()).as_posix()
        except ValueError:
            mesh_label = str(mesh_file)
        lineage["derived_mesh"] = {
            "format": "Gmsh MSH", "path": mesh_label,
            "sha256": _sha256_file(mesh_file),
            "parent": (
                "occ_native_geometry"
                if geometry_contract.get("geometry_source") == "occ_native"
                else "source_representation"
            ),
        }
    downstream = []
    for item in downstream_artifacts or []:
        path = Path(item["path"]).expanduser().resolve()
        if not path.is_file():
            continue
        try:
            label = path.relative_to(repository_root.resolve()).as_posix()
        except ValueError:
            label = str(path)
        downstream.append({
            "role": str(item.get("role", "derived artifact")),
            "format": str(item.get("format", "unknown")),
            "path": label,
            "sha256": _sha256_file(path),
            "parent": item.get("parent", "derived_mesh"),
        })
    if downstream:
        lineage["downstream_artifacts"] = downstream
    return lineage




def _geometry_artifact_lineage_path(artifact_path: Path) -> Path:
    """Return the companion lineage path without changing the artifact itself."""
    return artifact_path.with_name(artifact_path.name + ".geometry-lineage.json")


def _write_geometry_artifact_lineage(
    artifact_path: Path, role: str, geometry_lineage: dict,
    parent_artifact: dict | None = None,
) -> Path:
    """Persist a checksum-bound lineage record beside a generated artifact."""
    artifact = Path(artifact_path).expanduser().resolve()
    if not artifact.is_file():
        raise FileNotFoundError(f"Cannot attach geometry lineage to missing artifact: {artifact}")
    record = {
        "schema": "oneflow.geometry-artifact-lineage",
        "version": 1,
        "artifact": {
            "role": str(role),
            "file_name": artifact.name,
            "format": artifact.suffix.lstrip(".").upper() or "unknown",
            "sha256": _sha256_file(artifact),
        },
        "geometry_lineage": geometry_lineage,
        "parent_artifact": parent_artifact,
    }
    sidecar = _geometry_artifact_lineage_path(artifact)
    sidecar.write_text(
        json.dumps(record, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8", newline="\n",
    )
    return sidecar


def _read_geometry_artifact_lineage(artifact_path: Path) -> dict:
    """Read lineage only when the companion record matches the artifact bytes."""
    artifact = Path(artifact_path).expanduser().resolve()
    sidecar = _geometry_artifact_lineage_path(artifact)
    record = json.loads(sidecar.read_text(encoding="utf-8"))
    if not isinstance(record, dict) or record.get("schema") != "oneflow.geometry-artifact-lineage":
        raise ValueError(f"Unsupported geometry lineage sidecar: {sidecar}")
    metadata = record.get("artifact")
    if not isinstance(metadata, dict):
        raise ValueError(f"Geometry lineage sidecar has no artifact record: {sidecar}")
    actual = _sha256_file(artifact)
    if metadata.get("file_name") != artifact.name:
        raise ValueError(f"Geometry lineage filename mismatch for artifact: {artifact}")
    if metadata.get("sha256") != actual:
        raise ValueError(f"Geometry lineage checksum mismatch for artifact: {artifact}")
    lineage = record.get("geometry_lineage")
    if not isinstance(lineage, dict):
        raise ValueError(f"Geometry lineage sidecar has no geometry lineage: {sidecar}")
    return record


def _mesh_validation_stage_results(result, *, existing_mesh: bool = False) -> dict[str, dict]:
    """Map workflow graph outcomes onto shared run-report states."""
    stage_names = {
        "stl_to_gmsh": "existing_msh_input" if existing_mesh else "mesh_generation",
        "gmsh_to_cgns": "gmsh_to_cgns",
        "cgns_to_oneflow": "cgns_to_oneflow",
        "oneflow_cfd_solve": "cfd_smoke",
    }
    stages: dict[str, dict] = {}
    for case in result.cases:
        name = stage_names.get(case.case_id)
        if name is None:
            continue
        status = {
            "succeeded": "PASS", "failed": "FAIL",
            "skipped": "NOT_RUN", "cancelled": "NOT_RUN",
        }.get(case.status)
        if status is None:
            raise ValueError(f"Unsupported workflow result for {case.case_id}: {case.status!r}")
        stages[name] = stage_result(status, case.message)
    for name in stage_names.values():
        stages.setdefault(name, stage_result("NOT_RUN", "Stage was not reached."))
    stages["mesh_quality"] = stage_result(
        "NOT_CHECKED", "No mesh-quality acceptance thresholds are applied yet.")
    stages["cfd_accuracy"] = stage_result(
        "NOT_CHECKED", "A runtime smoke test does not establish physical accuracy.")
    return stages


def _pipe_tee_required_physical_groups(operating_mode: str) -> list[dict]:
    """Return the exact port and volume groups required for a T-junction mode."""
    boundaries = {
        "main_left_branch_inlets": (
            "main_left_inflow", "branch_inflow", "main_right_outflow",
        ),
        "main_inlets": ("main_left_inflow", "main_right_inflow", "branch_outflow"),
        "branch_inlet": ("main_left_outflow", "main_right_outflow", "branch_inflow"),
    }
    try:
        names = boundaries[operating_mode]
    except KeyError as error:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode!r}") from error
    return [
        {"name": "wall", "dimension": 2},
        *({"name": name, "dimension": 2} for name in names),
        {"name": "fluid_domain", "dimension": 3},
    ]


def _mesh_case_command(
    repository_root: Path,
    mesh_entry: dict,
    oneflow_executable: Path,
    gmsh_executable: Path,
    case_directory: Path,
    operating_mode: str | None = None,
    implementation_id: str | None = None,
) -> list[str]:
    """Build the selected mesh producer command without coupling to its language."""
    execution = _resolve_mesh_execution(mesh_entry, implementation_id)
    kind = execution.get("kind", "oneflow")
    if execution.get("runner") == "native_cli":
        root = repository_root.resolve()
        command_name = execution.get("command", execution.get("native_command"))
        if (
            not isinstance(command_name, str)
            or not command_name
            or any(not (character.islower() or character.isdigit() or character == "-")
                   for character in command_name)
        ):
            raise ValueError("Native C++ CLI implementation must declare a valid command.")
        geometry_executable = discover_geometry_executable(root)
        command = [
            str(geometry_executable), command_name,
            "--case-directory", str(case_directory),
            "--gmsh", str(gmsh_executable),
        ]
        geometry = _mesh_geometry_contract(mesh_entry)
        if geometry.get("benchmark_family") == "pipe_tee":
            selected_mode = operating_mode or DEFAULT_PIPE_TEE_OPERATING_MODE
            if selected_mode not in PIPE_TEE_OPERATING_MODES:
                raise ValueError(f"Unsupported T-junction operating mode: {selected_mode!r}")
            command.extend(["--operating-mode", selected_mode])
        elif operating_mode is not None:
            raise ValueError("Operating mode selection is only supported by a T-junction Case.")
        mesh_size = execution.get("mesh_size", execution.get("native_mesh_size", 3.0))
        if (
            isinstance(mesh_size, bool) or not isinstance(mesh_size, (int, float))
            or mesh_size <= 0
        ):
            raise ValueError("Native C++ CLI mesh size must be positive.")
        command.extend(["--mesh-size", str(mesh_size)])
        cut_inset = execution.get("cut_inset_diameter_factor", execution.get("native_cut_inset_diameter_factor"))
        if cut_inset is not None:
            if (
                isinstance(cut_inset, bool) or not isinstance(cut_inset, (int, float))
                or cut_inset < 0
            ):
                raise ValueError("Native C++ CLI cut inset factor must be non-negative.")
            command.extend(["--cut-inset-diameter-factor", str(cut_inset)])
        return command
    if kind == "oneflow":
        return [str(oneflow_executable), "r", str(case_directory)]
    if kind not in {"python", "hybrid", "cpp"}:
        raise ValueError(f"Unsupported mesh producer implementation: {kind!r}")
    script_value = execution.get("script")
    if not isinstance(script_value, str) or not script_value.strip():
        raise ValueError("Python mesh producer must declare execution.script.")
    root = repository_root.resolve()
    script_path = (root / script_value).resolve()
    try:
        script_path.relative_to(root)
    except ValueError as error:
        raise ValueError("Python mesh producer script must stay inside the repository.") from error
    command = [
        sys.executable, str(script_path), "--case-directory",
        str(case_directory), "--gmsh", str(gmsh_executable),
    ]
    native_implementation = execution.get("implementation")
    if native_implementation is not None:
        if native_implementation not in {"python", "cpp"}:
            raise ValueError("Native geometry implementation must be 'python' or 'cpp'.")
        command.extend(["--implementation", native_implementation])
    native_geometry = execution.get("geometry")
    if native_geometry is not None:
        if not isinstance(native_geometry, str) or not native_geometry.strip():
            raise ValueError("Native geometry selection must be a non-empty string.")
        command.extend(["--geometry", native_geometry])
    geometry_executable_argument = execution.get("geometry_executable_argument")
    if geometry_executable_argument is not None:
        if not isinstance(geometry_executable_argument, str) or not geometry_executable_argument.startswith("--"):
            raise ValueError("Native geometry executable argument must be a CLI option.")
        geometry_executable = discover_geometry_executable(root)
        command.extend([geometry_executable_argument, str(geometry_executable)])
    geometry = _mesh_geometry_contract(mesh_entry)
    if geometry.get("benchmark_family") == "pipe_tee":
        selected_mode = operating_mode or DEFAULT_PIPE_TEE_OPERATING_MODE
        if selected_mode not in PIPE_TEE_OPERATING_MODES:
            raise ValueError(f"Unsupported T-junction operating mode: {selected_mode!r}")
        command.extend(["--operating-mode", selected_mode])
    elif operating_mode is not None:
        raise ValueError("Operating mode selection is only supported by a T-junction Case.")
    output_argument = execution.get("output_directory_argument")
    if output_argument:
        if not isinstance(output_argument, str) or not output_argument.startswith("--"):
            raise ValueError("Python mesh producer output_directory_argument must be a CLI option.")
        command.extend([output_argument, str(case_directory)])
    return command


def _effective_required_physical_groups(mesh_entry: dict, project_data: dict) -> list[dict]:
    """Resolve route-specific MSH groups without confusing port identity with STL regions."""
    geometry = _mesh_geometry_contract(mesh_entry)
    # All T-junction STL-reimport routes use aggregate wall/inflow/outflow Physical Groups.
    # OCC-native meshes retain their explicit port Physical Groups; the project
    # manifest may still describe the accompanying exported STL using generic
    # regions, but that manifest must never rewrite the native MSH contract.
    if (
        geometry.get("benchmark_family") == "pipe_tee"
        and geometry.get("geometry_variant") == "square_duct"
    ):
        declared = mesh_entry.get("required_physical_groups")
        return list(declared) if declared else _pipe_tee_required_physical_groups(
            DEFAULT_PIPE_TEE_OPERATING_MODE
        )
    if (
        geometry.get("benchmark_family") == "pipe_tee"
        and geometry.get("geometry_source") in {"occ_to_stl", "manual_stl", "generic_planar_cut"}
        and set(project_data.get("boundary_regions") or []) == {"wall", "inflow", "outflow"}
    ):
        subregions = set(project_data.get("boundary_subregions") or [])
        valid_subregion_sets = (
            # Legacy project manifests used aggregate port labels before the
            # operating-mode names were normalized. Accept them for reading.
            {"main_inflow", "branch_inflow", "main_outflow"},
            # Main-left and branch inlets, with the main-right outlet.
            {"main_left_inflow", "branch_inflow", "main_right_outflow"},
            # Symmetric main-duct inlets and branch outlet.
            {"main_left_inflow", "main_right_inflow", "branch_outflow"},
            # Branch inlet and symmetric main-duct outlets.
            {"branch_inflow", "main_left_outflow", "main_right_outflow"},
        )
        if subregions not in valid_subregion_sets:
            raise ValueError(
                "T-junction STL project must preserve all three named port subregions."
            )
        # STL-derived meshes expose the three aggregate surface Physical Groups.
        # The checksum-bound region manifest preserves the individual port
        # identities as subregions; they are not separate MSH Physical Groups.
        return [
            {"name": "wall", "dimension": 2},
            {"name": "inflow", "dimension": 2},
            {"name": "outflow", "dimension": 2},
            {"name": "fluid_domain", "dimension": 3},
        ]
    declared = mesh_entry.get("required_physical_groups")
    if declared:
        return list(declared)
    return _project_required_physical_groups(project_data)


def _project_required_physical_groups(project_data: dict) -> list[dict]:
    """Translate checksum-verified project boundary-region names into MSH requirements."""
    regions = project_data.get("boundary_regions")
    if regions is None:
        return []
    if (
        not isinstance(regions, list)
        or not regions
        or any(not isinstance(name, str) or not name.strip() for name in regions)
        or len(set(regions)) != len(regions)
    ):
        raise ValueError("Project boundary_regions must be a non-empty list of unique names.")
    if any(name not in {"wall", "inflow", "outflow"} for name in regions):
        raise ValueError("Project boundary_regions contains an unsupported STL region name.")
    return [
        *({"name": name, "dimension": 2} for name in regions),
        {"name": "fluid_domain", "dimension": 3},
    ]


def _validate_required_physical_groups(mesh_info: dict, mesh_entry: dict) -> None:
    """Reject an MSH that omits declared boundary or volume Physical Groups."""
    required = mesh_entry.get("required_physical_groups", [])
    if not required:
        return
    available = {
        (int(group.get("dimension", -1)), str(group.get("name", "")))
        for group in mesh_info.get("physical_groups", [])
        if isinstance(group, dict)
    }
    missing = []
    for group in required:
        if (
            not isinstance(group, dict)
            or not isinstance(group.get("name"), str)
            or group.get("dimension") not in (1, 2, 3)
        ):
            raise ValueError("Case required_physical_groups contains an invalid declaration.")
        key = (int(group["dimension"]), group["name"])
        if key not in available:
            missing.append(f"{group['name']} (dimension {group['dimension']})")
    if missing:
        raise ValueError(
            "MSH is missing required Physical Groups: " + ", ".join(missing)
        )


def _read_native_cpp_mesh_report(mesh_path: Path) -> tuple[dict, dict, Path]:
    """Read the native C++ volume-mesh report without reparsing its MSH in Python."""
    mesh_path = Path(os.path.abspath(Path(mesh_path).expanduser()))
    report_path = mesh_path.with_suffix(".report.json")
    if not report_path.is_file():
        raise FileNotFoundError(f"Native C++ volume-mesh report is missing: {report_path}")
    report = json.loads(report_path.read_text(encoding="utf-8"))
    if (
        not isinstance(report, dict)
        or report.get("schema") != "oneflow.native-volume-mesh-report"
        or report.get("version") != 1
        or report.get("status") != "success"
        or report.get("validated") is not True
    ):
        raise ValueError(f"Native C++ volume-mesh report does not confirm a validated MSH: {report_path}")
    reported_mesh = report.get("mesh_file")
    if (
        not isinstance(reported_mesh, str)
        or not paths_equal(Path(reported_mesh).expanduser(), mesh_path)
    ):
        raise ValueError(f"Native C++ volume-mesh report does not identify the current MSH: {report_path}")

    metrics = report.get("mesh_metrics")
    topology = report.get("tetrahedral_topology")
    groups = report.get("physical_groups")
    geometry_validation = report.get("geometry_validation")
    if not isinstance(metrics, dict) or not isinstance(topology, dict):
        raise ValueError("Native C++ volume-mesh report is missing mesh metrics or topology.")
    if not isinstance(groups, list) or not groups:
        raise ValueError("Native C++ volume-mesh report contains no Physical Groups.")
    metric_validation = metrics.get("validation") or {}
    for check in ("unique_source_tags", "node_references", "finite_coordinates", "connectivity_arity"):
        if metric_validation.get(check) != "PASS":
            raise ValueError(
                f"Native C++ MSH validation did not pass {check}: {metric_validation.get(check)!r}"
            )

    triangle_geometry = metrics.get("tri_3_geometry") or {}
    try:
        nodes = int(metrics.get("node_count", 0))
        elements = int(metrics.get("element_count", 0))
        physical_group_count = int(metrics.get("physical_group_count", 0))
        triangle_count = int(triangle_geometry.get("count", 0))
        degenerate_triangles = int(triangle_geometry.get("degenerate_count", -1))
        tetrahedra = int(topology.get("tetrahedron_count", 0))
        surface_triangles = int(topology.get("surface_triangle_count", 0))
        checked_tetrahedra = int(
            geometry_validation.get("checked_tetrahedra", 0)
            if isinstance(geometry_validation, dict) else 0
        )
    except (TypeError, ValueError) as error:
        raise ValueError("Native C++ volume-mesh report contains invalid mesh counts.") from error
    if min(nodes, elements, physical_group_count, triangle_count, tetrahedra, surface_triangles) <= 0:
        raise ValueError("Native C++ volume-mesh report contains an empty mesh or topology.")
    if degenerate_triangles != 0:
        raise ValueError(f"Native C++ MSH report contains {degenerate_triangles} degenerate TRI_3 elements.")
    if physical_group_count != len(groups):
        raise ValueError("Native C++ volume-mesh report Physical Group count does not match its records.")
    for group in groups:
        if not isinstance(group, dict) or not isinstance(group.get("name"), str):
            raise ValueError("Native C++ volume-mesh report contains an invalid Physical Group.")
        try:
            group_elements = int(group.get("element_count", 0))
        except (TypeError, ValueError) as error:
            raise ValueError("Native C++ Physical Group has an invalid element count.") from error
        if group_elements <= 0:
            raise ValueError(f"Native C++ Physical Group is empty: {group.get('name')!r}")

    if (
        not isinstance(geometry_validation, dict)
        or geometry_validation.get("status") != "PASS"
        or checked_tetrahedra <= 0
    ):
        raise ValueError("Native C++ T-junction Boolean-union containment validation did not pass.")
    validators = report.get("validations") or []
    if not any(
        isinstance(item, dict)
        and item.get("validator_id") == "geometry.circular_t_junction.boolean_union_containment"
        and item.get("status") == "PASS"
        for item in validators
    ):
        raise ValueError("Native C++ report is missing the passing T-junction containment validator record.")

    mesh_info = {
        "nodes": nodes,
        "elements": elements,
        "tetrahedron_elements": tetrahedra,
        "tetrahedral_topology": topology,
        "tetrahedron_quality": report.get("tetrahedron_quality", {}),
        "physical_groups": groups,
        "triangle_elements": triangle_count,
    }
    return mesh_info, report, report_path


def _inspect_mesh_validation_output(
    mesh_path: Path, mesh_entry: dict, mesh_implementation: str,
) -> tuple[dict, dict | None, Path | None]:
    """Use native C++ evidence only for the OECD C++ routes; keep other readers unchanged."""
    if (
        mesh_implementation == "cpp"
        and mesh_entry.get("geometry_variant") == "oecd_nea_vattenfall"
    ):
        mesh_info, native_report, report_path = _read_native_cpp_mesh_report(mesh_path)
    else:
        mesh_info = inspect_msh4(mesh_path)
        native_report = None
        report_path = None
    _validate_required_physical_groups(mesh_info, mesh_entry)
    return mesh_info, native_report, report_path


def _mesh_implementation_name(
    mesh_execution: dict, *, existing_mesh: bool = False,
) -> str:
    """Preserve the selected Python/Hybrid/C++ identity despite script adapters."""
    if existing_mesh:
        return "existing_mesh"
    implementation_id = str(mesh_execution.get("_resolved_implementation_id") or "")
    if implementation_id == "hybrid":
        return "hybrid"
    if (
        "cpp" in implementation_id
        or mesh_execution.get("kind") == "cpp"
        or mesh_execution.get("runner") == "native_cli"
    ):
        return "cpp"
    if implementation_id == "hybrid" or mesh_execution.get("kind") == "hybrid":
        return "hybrid"
    if "python" in implementation_id or mesh_execution.get("kind") == "python":
        return "python"
    return str(mesh_execution.get("kind") or "oneflow")


def _copy_existing_mesh(source: Path, destination: Path) -> None:
    """Copy a user-selected MSH file into an isolated workflow stage."""
    source = source.expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError(f"Existing Gmsh mesh not found: {source}")
    if source.suffix.lower() != ".msh":
        raise ValueError(f"Existing mesh must use the .msh extension: {source}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    if source == destination.resolve():
        raise ValueError("Existing mesh source and staged destination must differ.")
    shutil.copy2(source, destination)

    # Native volume-mesh validation is written beside the MSH. Preserve either
    # the explicit <stem>.report.json name used by geometry runners or the
    # default <mesh>.report.json sidecar when staging an existing mesh.
    report_pairs = (
        (source.with_suffix(".report.json"), destination.with_suffix(".report.json")),
        (Path(f"{source}.report.json"), Path(f"{destination}.report.json")),
    )
    for source_report, destination_report in report_pairs:
        if not source_report.is_file():
            continue
        if source_report.resolve() == destination_report.resolve():
            continue
        shutil.copy2(source_report, destination_report)


def _downstream_lineage_artifacts(steps: list[dict], run_root: Path) -> list[dict]:
    """Resolve CGNS and native-grid outputs for the final geometry lineage report."""
    artifacts = []
    for step in steps:
        if step.get("id") not in {"gmsh_to_cgns", "cgns_to_oneflow"}:
            continue
        for output in step.get("outputs", []):
            artifact_id = output.get("id")
            if artifact_id not in {"cgns_mesh", "oneflow_grid"}:
                continue
            artifacts.append({
                "role": "CGNS volume mesh" if artifact_id == "cgns_mesh" else "OneFLOW native grid",
                "format": "CGNS" if artifact_id == "cgns_mesh" else "OneFLOW native grid",
                "path": run_root / step["runtime_directory"] / output["path"],
                "parent": "derived_mesh" if artifact_id == "cgns_mesh" else "cgns_mesh",
            })
    return artifacts


def run_mesh_validation(
    oneflow: Path, gmsh: str, mesh_case_id: str,
    cfd_template_id: str = "laminar_flat_plate", max_steps: int = 2,
    stage_root: Path | None = None, mesh_file: Path | None = None,
    project_directory: Path | None = None,
    operating_mode: str | None = None,
    implementation_id: str | None = None,
) -> int:
    """Run a selected mesh producer or validate an existing MSH, then consume it."""
    executable = oneflow.expanduser().resolve()
    source_mesh = mesh_file.expanduser().resolve() if mesh_file is not None else None
    if max_steps < 1:
        raise ValueError("CFD smoke-test steps must be at least one.")

    catalog = _catalog(REPOSITORY_ROOT)
    mesh_entry = next(
        (item for item in _mesh_validation_entries(catalog) if item.get("id") == mesh_case_id),
        None,
    )
    if mesh_entry is None:
        raise ValueError(f"Unknown mesh-generation Case: {mesh_case_id!r}")
    mesh_execution = _resolve_mesh_execution(mesh_entry, implementation_id)
    geometry_contract = _mesh_geometry_contract(mesh_entry)
    if geometry_contract.get("benchmark_family") == "pipe_tee":
        operating_mode = operating_mode or DEFAULT_PIPE_TEE_OPERATING_MODE
        if operating_mode not in PIPE_TEE_OPERATING_MODES:
            raise ValueError(f"Unsupported T-junction operating mode: {operating_mode!r}")
        if (
            geometry_contract["geometry_source"] == "occ_native"
            or geometry_contract.get("geometry_variant") == "square_duct"
        ):
            required_groups = _pipe_tee_required_physical_groups(operating_mode)
        else:
            required_groups = [
                {"name": "wall", "dimension": 2},
                {"name": "inflow", "dimension": 2},
                {"name": "outflow", "dimension": 2},
                {"name": "fluid_domain", "dimension": 3},
            ]
        mesh_entry = {**mesh_entry, "required_physical_groups": required_groups}
    elif operating_mode is not None:
        raise ValueError("Operating mode selection is only supported by a T-junction Case.")
    if source_mesh is None and mesh_execution.get("kind") == "existing_mesh":
        existing_mesh_paths = existing_mesh_case_paths(REPOSITORY_ROOT, mesh_case_id)
        if existing_mesh_paths is None:
            raise ValueError(f"Existing-mesh Case {mesh_case_id!r} has no mesh path.")
        source_mesh, default_project_directory = existing_mesh_paths
        if project_directory is None:
            project_directory = default_project_directory

    source_stl = None
    if project_directory is not None:
        project_root = Path(project_directory).expanduser().resolve()
        project_manifest = project_root / "project.json"
        if project_manifest.is_file():
            project_data = json.loads(project_manifest.read_text(encoding="utf-8"))
            project_geometry = _mesh_geometry_contract(project_data)
            if project_geometry:
                geometry_contract = project_geometry
                mesh_entry = {**mesh_entry, **project_geometry}
                if geometry_contract.get("benchmark_family") == "pipe_tee":
                    project_required_groups = (
                        _pipe_tee_required_physical_groups(operating_mode)
                        if (
                            geometry_contract["geometry_source"] == "occ_native"
                            or geometry_contract.get("geometry_variant") == "square_duct"
                        )
                        else [
                            {"name": "wall", "dimension": 2},
                            {"name": "inflow", "dimension": 2},
                            {"name": "outflow", "dimension": 2},
                            {"name": "fluid_domain", "dimension": 3},
                        ]
                    )
                    mesh_entry = {
                        **mesh_entry,
                        "required_physical_groups": project_required_groups,
                    }
            project_groups = _effective_required_physical_groups(mesh_entry, project_data)
            if project_groups:
                mesh_entry = {**mesh_entry, "required_physical_groups": project_groups}
            relative_stl = Path(str(project_data.get("input_stl", "")))
            if not relative_stl.is_absolute() and ".." not in relative_stl.parts:
                candidate = (project_root / relative_stl).resolve()
                try:
                    candidate.relative_to(project_root)
                except ValueError:
                    candidate = None
                if candidate is not None and candidate.is_file():
                    source_stl = candidate
    if source_stl is None and source_mesh is None and project_directory is None:
        candidate = REPOSITORY_ROOT / mesh_entry["directory"] / "input" / "model.stl"
        if candidate.is_file():
            source_stl = candidate

    gmsh_path = Path(gmsh).expanduser()
    if source_mesh is None and not gmsh_path.is_file():
        found = shutil.which(gmsh)
        if not found:
            raise FileNotFoundError(f"Gmsh executable not found: {gmsh}")
        gmsh_path = Path(found).resolve()
    mesh_implementation = _mesh_implementation_name(
        mesh_execution, existing_mesh=source_mesh is not None,
    )
    if source_mesh is not None:
        if not source_mesh.is_file():
            raise FileNotFoundError(f"Existing Gmsh mesh not found: {source_mesh}")
        if source_mesh.suffix.lower() != ".msh":
            raise ValueError(f"Existing mesh must use the .msh extension: {source_mesh}")
        inspect_msh4(source_mesh)
    cases = build_mesh_validation_cases(REPOSITORY_ROOT, mesh_case_id, cfd_template_id, implementation_id)
    plan = build_case_graph_plan(cases, REPOSITORY_ROOT)
    lifecycle_metadata = mesh_case_lifecycle_summary(
        REPOSITORY_ROOT, mesh_case_id
    )
    producer_only_python = (
        mesh_implementation == "python"
        and [step["id"] for step in cases] == ["stl_to_gmsh"]
    )
    if not executable.is_file() and not producer_only_python:
        raise FileNotFoundError(f"OneFLOW executable not found: {executable}")
    if stage_root is not None:
        selected_stage_root = stage_root
    elif source_mesh is not None:
        selected_stage_root = project_mesh_validation_workspace(
            project_directory or source_mesh.parent
        )
    else:
        selected_stage_root = mesh_validation_workspace(
            REPOSITORY_ROOT, mesh_case_id, operating_mode, implementation_id
        )
    run_id = uuid.uuid4().hex
    # The mesh-case directory is the run directory. Keep all stage outputs
    # directly beneath it instead of creating another timestamped subdirectory.
    run_root = prepare_mesh_validation_run_workspace(selected_stage_root)
    metadata_path = run_root / "mesh-validation-run.json"
    write_run_report(metadata_path, {
        "schema": "oneflow.mesh-validation-run",
        "version": 1,
        "run_id": run_id,
        "mesh_case_id": mesh_case_id,
        "mesh_implementation": mesh_implementation,
        "geometry_implementation_id": mesh_execution.get(
            "_resolved_implementation_id"
        ),
        "benchmark_family": geometry_contract.get("benchmark_family"),
        "geometry_variant": geometry_contract.get("geometry_variant"),
        "geometry_source": geometry_contract.get("geometry_source"),
        "volume_mesh_method": geometry_contract.get("volume_mesh_method"),
        "port_identities": geometry_contract.get("port_identities"),
        "geometry_stl_filename": mesh_entry.get("geometry_stl_filename"),
        "meshing_route": geometry_contract.get("geometry_source"),
        "mesh_input_mode": "existing_mesh" if source_mesh is not None else "generated_mesh",
        "source_mesh_file": str(source_mesh) if source_mesh is not None else None,
        "source_stl_file": str(source_stl) if source_stl is not None else None,
        "cfd_template_id": cfd_template_id,
        "operating_mode": operating_mode if geometry_contract.get("benchmark_family") == "pipe_tee" else None,
        "max_steps": max_steps,
        "lifecycle": lifecycle_metadata,
        "started_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "stages": [
            {
                "case_id": step.case_id,
                "runtime_directory": (
                    step.runtime_directory or Path("cases") / step.case_id
                ).as_posix(),
            }
            for step in plan.steps
        ],
    })
    mesh_evidence: dict = {}
    progress_completed_stages = 0
    progress_total_stages = len(plan.steps)

    def emit_progress(step, status: str, message: str = "") -> None:
        """Report stage-boundary progress without inventing intra-stage estimates."""
        percent = (
            int(progress_completed_stages * 100 / progress_total_stages)
            if progress_total_stages else 100
        )
        event = {
            "schema": "oneflow.execution-progress",
            "version": 1,
            "workflow": "mesh_validation",
            "case_id": step.case_id,
            "stage_id": step.case_id,
            "stage_directory": str(step.directory),
            "status": status,
            "completed_stages": progress_completed_stages,
            "total_stages": progress_total_stages,
            "overall_percent": percent,
            "message": message,
            "timestamp_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        }
        print("@@ONEFLOW_PROGRESS " + json.dumps(event, ensure_ascii=False), flush=True)

    if gmsh_path.is_file():
        os.environ["PATH"] = str(gmsh_path.parent) + os.pathsep + os.environ.get("PATH", "")
    def execute(step):
        nonlocal source_stl, progress_completed_stages
        emit_progress(step, "running", "Stage started.")
        inherited_cgns_lineage = None
        if step.case_id == "oneflow_cfd_solve":
            # Dimension is part of the mesh Case contract. Do not infer it from
            # an optional layout.json: existing-MSH projects need the same 3D
            # solver setup as generated sphere and spheroid Cases.
            if mesh_entry.get("dimension") == 3:
                apply_runtime_overrides(
                    step.directory / "script/dimension.txt", {"dimension": 3}
                )
            apply_runtime_overrides(step.directory / "script/cfd.txt", {
                "maxSteps": max_steps, "nFieldSave": 1, "nVisualSave": 1,
                "nResSave": 1, "idump": 0,
            })
        if step.case_id == "stl_to_gmsh" and source_mesh is not None:
            command = ["<copy-existing-mesh>", str(source_mesh)]
            try:
                relative_mesh = step.outputs[0].relative_path
                _copy_existing_mesh(source_mesh, step.directory / relative_mesh)
                status, message = "succeeded", f"Staged existing mesh: {source_mesh}"
            except (OSError, ValueError) as error:
                status, message = "failed", str(error)
        elif step.case_id == "stl_to_gmsh":
            command = _mesh_case_command(
                REPOSITORY_ROOT, mesh_entry, executable, gmsh_path,
                step.directory, operating_mode, implementation_id,
            )
            status, message = "", ""
        else:
            command = [str(executable), "r", str(step.directory)]
            status, message = "", ""
        if step.case_id == "cgns_to_oneflow":
            try:
                cgns_input = step.inputs[0].source_path
                inherited_cgns_lineage = _read_geometry_artifact_lineage(cgns_input)
            except (OSError, ValueError, json.JSONDecodeError, IndexError) as error:
                status, message = "failed", f"CGNS geometry lineage verification failed: {error}"

        if step.case_id == "stl_to_gmsh":
            _normalize_implementation_event_directory(step.directory)

        output: list[str] = []
        process_result = None
        def emit(line: str) -> None:
            output.append(line)
            if line.startswith("@@ONEFLOW_PROGRESS "):
                print(line, flush=True)
            else:
                print(f"[{step.case_id}] {line}", flush=True)
        if not status:
            try:
                child_environment = None
                if command and Path(command[0]).resolve() == Path(sys.executable).resolve():
                    child_environment = python_subprocess_environment(REPOSITORY_ROOT)
                process_result = run_process(
                    command, cwd=step.directory, on_output=emit,
                    is_cancelled=lambda: False, env=child_environment,
                )
                status, message = process_result.status, process_result.message
            except OSError as error:
                status, message = "failed", str(error)
            finally:
                if step.case_id == "stl_to_gmsh":
                    _normalize_implementation_event_directory(step.directory)

        if status == "succeeded" and step.case_id == "gmsh_to_cgns":
            try:
                msh_input = step.inputs[0].source_path
                geometry_lineage = _geometry_lineage(
                    mesh_entry, source_stl, msh_input, REPOSITORY_ROOT
                )
                cgns_output = step.directory / next(
                    item.relative_path for item in step.outputs
                    if item.artifact_id == "cgns_mesh"
                )
                sidecar = _write_geometry_artifact_lineage(
                    cgns_output, "CGNS volume mesh", geometry_lineage,
                    {
                        "role": "Gmsh MSH", "file_name": msh_input.name,
                        "path": msh_input.relative_to(run_root).as_posix(),
                        "sha256": _sha256_file(msh_input),
                    },
                )
                print(
                    f"[{step.case_id}] geometry lineage: {sidecar.name}",
                    flush=True,
                )
            except (OSError, ValueError, StopIteration) as error:
                status, message = "failed", f"CGNS geometry lineage persistence failed: {error}"

        if status == "succeeded" and step.case_id == "cgns_to_oneflow":
            try:
                cgns_input = step.inputs[0].source_path
                native_output = step.directory / next(
                    item.relative_path for item in step.outputs
                    if item.artifact_id == "oneflow_grid"
                )
                cgns_artifact = inherited_cgns_lineage["artifact"]
                sidecar = _write_geometry_artifact_lineage(
                    native_output, "OneFLOW native grid",
                    inherited_cgns_lineage["geometry_lineage"],
                    {
                        "role": "CGNS volume mesh",
                        "file_name": cgns_input.name,
                        "path": cgns_input.relative_to(run_root).as_posix(),
                        "sha256": cgns_artifact["sha256"],
                    },
                )
                print(
                    f"[{step.case_id}] geometry lineage: {sidecar.name}",
                    flush=True,
                )
            except (OSError, ValueError, StopIteration, TypeError, KeyError) as error:
                status, message = "failed", f"OneFLOW grid geometry lineage persistence failed: {error}"

        validation = None
        if status == "succeeded" and step.case_id == "stl_to_gmsh":
            try:
                rel = step.outputs[0].relative_path.as_posix()
                mesh_path = step.directory / rel
                mesh_info, native_report, native_report_path = _inspect_mesh_validation_output(
                    mesh_path, mesh_entry, mesh_implementation,
                )
                validation = {
                    "kind": "gmsh_msh4", "path": rel,
                    "implementation": mesh_implementation,
                    "nodes": mesh_info["nodes"], "elements": mesh_info["elements"],
                    "tetrahedron_elements": mesh_info["tetrahedron_elements"],
                    "tetrahedral_topology": mesh_info.get("tetrahedral_topology"),
                    "tetrahedron_quality": mesh_info.get("tetrahedron_quality", {}),
                    "physical_groups": mesh_info["physical_groups"],
                }
                if native_report is not None and native_report_path is not None:
                    validation["native_cpp_validation_report"] = {
                        "path": native_report_path.relative_to(step.directory).as_posix(),
                        "schema": native_report["schema"],
                        "version": native_report["version"],
                        "validated": native_report["validated"],
                        "geometry_validation": native_report["geometry_validation"],
                        "validations": native_report["validations"],
                    }
                mesh_evidence.update(validation)
            except (OSError, ValueError, KeyError, RuntimeError) as error:
                status, message = "failed", f"Gmsh MSH4 validation failed: {error}"

        if (
            status == "succeeded"
            and step.case_id == "stl_to_gmsh"
            and source_stl is None
            and geometry_contract.get("geometry_source") in {"occ_to_stl", "manual_stl", "generic_planar_cut"}
        ):
            stl_name = mesh_entry.get("geometry_stl_filename")
            if isinstance(stl_name, str) and Path(stl_name).name == stl_name:
                generated_stl = step.directory / "input" / stl_name
                if generated_stl.is_file():
                    source_stl = generated_stl.resolve()

        results = step.directory / "results"
        results.mkdir(parents=True, exist_ok=True)
        (results / "mesh-validation.log").write_text(
            _format_mesh_validation_stage_log(
                step.case_id, command, output, status, message
            ),
            encoding="utf-8", newline="\n",
        )
        if validation is not None:
            (results / "mesh-validation.json").write_text(
                json.dumps(validation, indent=2, ensure_ascii=False) + "\n",
                encoding="utf-8", newline="\n",
            )
        if status == "succeeded":
            progress_completed_stages += 1
        emit_progress(step, status, message)
        print(f"[{step.case_id}] {status}: {message}", flush=True)
        if process_result is not None:
            return ProcessResult(
                status, process_result.return_code, message,
                getattr(process_result, "cleanup", None),
                getattr(process_result, "output_errors", ()),
            )
        return status, message

    result = run_case_graph(plan, execute, run_root=run_root)
    _persist_graph_stage_outcomes(result, plan, run_root)
    stages = _mesh_validation_stage_results(
        result, existing_mesh=mesh_implementation == "existing_mesh"
    )
    if source_stl is not None:
        run_metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        run_metadata["source_stl_file"] = str(source_stl)
        write_run_report(metadata_path, run_metadata)
    exit_code = 0 if result.status == "succeeded" else 130 if result.status == "cancelled" else 1
    failed_step = next((item for item in result.cases if item.status == "failed"), None)
    error = None
    if failed_step is not None:
        error = {"type": "WorkflowStageError",
                 "message": f"{failed_step.case_id}: {failed_step.message}"}
    elif result.status == "cancelled":
        error = {"type": "WorkflowCancelled", "message": "The validation run was cancelled."}
    metrics = {
        key: mesh_evidence[key]
        for key in ("nodes", "elements", "tetrahedron_elements")
        if key in mesh_evidence
    }
    tetra_quality = mesh_evidence.get("tetrahedron_quality", {})
    if isinstance(tetra_quality, dict):
        for source_key, metric_key in (
            ("minimum_quality", "tetrahedron_mean_ratio_minimum"),
            ("mean_quality", "tetrahedron_mean_ratio_mean"),
            ("minimum_volume", "tetrahedron_minimum_volume"),
            ("total_volume", "tetrahedron_total_volume"),
        ):
            value = tetra_quality.get(source_key)
            if isinstance(value, (int, float)):
                metrics[metric_key] = value
        for percentile, value in tetra_quality.get("quality_percentiles", {}).items():
            if isinstance(value, (int, float)):
                metrics[f"tetrahedron_mean_ratio_{percentile}"] = value
        for threshold, count in tetra_quality.get("quality_below_threshold_counts", {}).items():
            if isinstance(count, int):
                suffix = threshold.replace(".", "_")
                metrics[f"tetrahedron_mean_ratio_below_{suffix}_count"] = count
    if "physical_groups" in mesh_evidence:
        metrics["physical_group_count"] = len(mesh_evidence["physical_groups"])

    report_path = run_root / "mesh-validation-report.json"
    milestone_only = cases[-1]["id"] != "oneflow_cfd_solve"
    report_title = (
        f"Mesh Workflow Milestone: {lifecycle_metadata['verification_scope']}"
        if milestone_only and lifecycle_metadata
        else "Mesh Workflow Validation" if milestone_only
        else "Mesh-to-CFD Validation"
    )
    report = build_run_report(
        report_title, stages, exit_code, metrics=metrics,
        artifacts={"run_directory": str(run_root), "report": str(report_path),
                   **({"source_mesh": str(source_mesh)} if source_mesh is not None else {})},
        error=error,
    )
    staged_mesh = None
    if mesh_evidence.get("path"):
        candidate = run_root / "stl_to_gmsh" / str(mesh_evidence["path"])
        if candidate.is_file():
            staged_mesh = candidate
    downstream_artifacts = _downstream_lineage_artifacts(cases, run_root)
    lineage = _geometry_lineage(
        mesh_entry, source_stl, staged_mesh, REPOSITORY_ROOT, downstream_artifacts
    )
    report["artifacts"]["files"] = _collect_run_artifacts(run_root, report_path)
    report.update({
        "geometry_lineage": lineage,
        "legacy_schema": "oneflow.mesh-to-cfd-validation",
        "schema_version": 1, "run_id": run_id, "mesh_case_id": mesh_case_id,
        "mesh_implementation": mesh_implementation,
        "benchmark_family": geometry_contract.get("benchmark_family"),
        "geometry_variant": geometry_contract.get("geometry_variant"),
        "geometry_source": geometry_contract.get("geometry_source"),
        "volume_mesh_method": geometry_contract.get("volume_mesh_method"),
        "port_identities": geometry_contract.get("port_identities"),
        "geometry_stl_filename": mesh_entry.get("geometry_stl_filename"),
        "meshing_route": geometry_contract.get("geometry_source"),
        "mesh_input_mode": "existing_mesh" if source_mesh is not None else "generated_mesh",
        "source_mesh_file": str(source_mesh) if source_mesh is not None else None,
        "cfd_template_id": cfd_template_id,
        "operating_mode": operating_mode if geometry_contract.get("benchmark_family") == "pipe_tee" else None,
        "max_steps": max_steps,
        "lifecycle": lifecycle_metadata,
        "run_directory": str(run_root), "steps": _graph_step_records(result),
        "mesh_summary": mesh_evidence or None,
        "note": (
            "This report covers only the declared lifecycle milestone; downstream "
            "conversion and CFD stages are not claimed as complete."
            if milestone_only else
            "This report records execution and ingestion smoke checks only; it does not "
            "establish mesh-quality acceptance or CFD physical accuracy."
        ),
        "finished_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    })
    write_run_report(report_path, report)
    print(format_run_summary(report), flush=True)
    return exit_code


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--oneflow-executable", default=Path("OneFLOW.exe"), type=Path)
    parser.add_argument("--gmsh", default="gmsh")
    parser.add_argument("--mesh-case-id", required=True)
    parser.add_argument("--cfd-template-id", default="laminar_flat_plate")
    parser.add_argument("--implementation-id", help="Catalogued geometry implementation ID.")
    parser.add_argument("--max-steps", type=int, default=2)
    parser.add_argument(
        "--operating-mode",
        choices=PIPE_TEE_OPERATING_MODES,
        default=None,
        help="T-junction inlet-port assignment.",
    )
    parser.add_argument(
        "--stage-root", type=Path,
        help="Dedicated output directory; cleared before this validation run. "
             "Without it, GUI-managed workspaces retain timestamped run history.",
    )
    parser.add_argument("--mesh-file", type=Path,
                        help="Validate an existing MSH4 file without rerunning its producer.")
    parser.add_argument("--project-directory", type=Path,
                        help="Mesh project root; validation stages are written directly below its validation/ directory.")
    args = parser.parse_args()
    try:
        return run_mesh_validation(args.oneflow_executable, args.gmsh,
                                   args.mesh_case_id, args.cfd_template_id,
                                   args.max_steps, args.stage_root,
                                   args.mesh_file, args.project_directory,
                                   args.operating_mode, args.implementation_id)
    except (OSError, ValueError, KeyError, TypeError, RuntimeError, json.JSONDecodeError) as error:
        parser.exit(2, f"Mesh-to-CFD Validation failed: {error}\n")


if __name__ == "__main__":
    raise SystemExit(main())
