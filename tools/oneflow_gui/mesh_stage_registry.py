"""Discovery and validation for configuration-registered mesh stage cases."""
from __future__ import annotations

import json
import re
from pathlib import Path

from .user_data_paths import UserDataPaths

_CASE_ID = re.compile(r"^[a-z0-9]+(?:_[a-z0-9]+)*$")
_ALLOWED_STAGE_STATES = {
    "NOT_IMPLEMENTED", "READY", "IN_PROGRESS", "PASS", "WARNING", "REVIEW"
}


def load_mesh_stage_case(path: Path, repository_root: Path) -> dict:
    """Load one stage definition and validate its identity and progressive contract."""
    path = Path(path).resolve()
    root = Path(repository_root).resolve()
    if root not in path.parents:
        raise ValueError(f"Mesh stage definition is outside repository: {path}")
    definition = json.loads(path.read_text(encoding="utf-8"))
    case_id = definition.get("id", "")
    if not _CASE_ID.fullmatch(case_id):
        raise ValueError(f"Invalid mesh stage case id: {case_id!r}")
    stages = definition.get("stages")
    if not isinstance(stages, list) or not stages:
        raise ValueError(f"Mesh stage case {case_id!r} must declare stages.")
    seen = set()
    for stage in stages:
        stage_id = stage.get("id")
        if not isinstance(stage_id, str) or not _CASE_ID.fullmatch(stage_id) or stage_id in seen:
            raise ValueError(f"Invalid or duplicate stage id in {case_id!r}: {stage_id!r}")
        seen.add(stage_id)
        status = stage.get("status", "NOT_IMPLEMENTED")
        if status not in _ALLOWED_STAGE_STATES:
            raise ValueError(f"Unsupported stage status {status!r} in {case_id!r}.")
    generator = definition.get("generator")
    if generator:
        script = (root / generator["script"]).resolve()
        if root not in script.parents or not script.is_file():
            raise ValueError(f"Generator script is missing or outside repository: {script}")
    definition["_definition_path"] = path
    return definition


def discover_mesh_stage_cases(repository_root: Path) -> tuple[dict, ...]:
    """Discover stage cases by the stable stage.json naming convention."""
    root = Path(repository_root).resolve()
    cases = [
        load_mesh_stage_case(path, root)
        for path in sorted((root / "grid" / "stl_to_gmsh").glob("**/stage.json"))
    ]
    ids = [case["id"] for case in cases]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate mesh stage case ids were discovered.")
    return tuple(cases)


def build_stage_generator_command(
    definition: dict, repository_root: Path, output_root: Path | None = None
) -> tuple[Path, tuple[str, ...], Path]:
    """Resolve a registered generator into an executable, arguments and output path."""
    generator = definition.get("generator")
    if not generator:
        raise ValueError(f"Mesh case {definition.get('id')!r} has no generator.")
    root = Path(repository_root).resolve()
    script = (root / generator["script"]).resolve()
    if root not in script.parents or not script.is_file():
        raise ValueError(f"Generator script is missing or outside repository: {script}")
    destination = (
        Path(output_root)
        if output_root is not None
        else UserDataPaths.discover().mesh_generation
    )
    output = destination / definition["id"] / generator["output"]
    arguments = [str(script), "--output", str(output)]
    config_value = generator.get("config")
    if config_value is not None:
        if not isinstance(config_value, str) or not config_value.strip():
            raise ValueError("Mesh generator config must be a non-empty repository-relative path.")
        config_path = (root / config_value).resolve()
        if root not in config_path.parents or not config_path.is_file():
            raise ValueError(f"Mesh generator config is missing or outside repository: {config_path}")
        arguments.extend(("--config", str(config_path)))
    else:
        for name, value in generator.get("parameters", {}).items():
            arguments.extend((f"--{name.replace('_', '-')}", str(value)))
        arguments.extend(("--units", generator.get("units", "m")))
    return script, tuple(arguments), output
