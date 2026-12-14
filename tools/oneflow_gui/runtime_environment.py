"""Shared OneFLOW runtime probing and workflow-scoped dependency assessment."""

from __future__ import annotations

import json
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping


def query_runtime_environment(executable: str | Path, *, timeout: float = 15.0) -> dict[str, Any]:
    """Launch OneFLOW and validate its versioned JSON response."""
    path = Path(executable).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"OneFLOW executable does not exist: {path}")
    try:
        result = subprocess.run(
            [str(path), "--environment", "--format", "json"],
            cwd=path.parent, capture_output=True, text=True, encoding="utf-8",
            errors="replace", timeout=timeout, check=False,
        )
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(
            f"OneFLOW environment query exceeded {timeout:g} seconds: {error}"
        ) from error
    if result.returncode != 0:
        detail = result.stderr.strip() or result.stdout.strip()
        raise RuntimeError(
            f"OneFLOW environment query failed with exit code {result.returncode}: {detail}"
        )
    try:
        document = json.loads(result.stdout)
    except json.JSONDecodeError as error:
        raise ValueError("OneFLOW returned invalid environment JSON.") from error
    if not isinstance(document, dict) or document.get("schema_version") != 1:
        raise ValueError("Unsupported OneFLOW environment information schema.")
    if not isinstance(document.get("oneflow"), dict):
        raise ValueError("OneFLOW environment JSON has no oneflow object.")
    if not isinstance(document.get("build"), dict):
        raise ValueError("OneFLOW environment JSON has no build object.")
    dependencies = document.get("dependencies")
    if not isinstance(dependencies, list):
        raise ValueError("OneFLOW environment JSON has no dependencies list.")
    for index, dependency in enumerate(dependencies):
        if not isinstance(dependency, dict):
            raise ValueError(f"OneFLOW dependency entry {index} is not an object.")
        if not isinstance(dependency.get("name"), str) or not dependency["name"].strip():
            raise ValueError(f"OneFLOW dependency entry {index} has no valid name.")
        if not isinstance(dependency.get("status"), str) or not dependency["status"].strip():
            raise ValueError(f"OneFLOW dependency entry {index} has no valid status.")
    return document


@dataclass(frozen=True, slots=True)
class RuntimeCapabilityAssessment:
    """Evidence-based result for one capability's declared dependencies."""

    capability: str
    status: str
    required_unavailable: tuple[str, ...] = ()
    required_unknown: tuple[str, ...] = ()
    optional_unavailable: tuple[str, ...] = ()
    optional_unknown: tuple[str, ...] = ()


def assess_runtime_capability(
    document: Mapping[str, Any], *, capability: str,
    required_dependencies: Iterable[str] = (),
    optional_dependencies: Iterable[str] = (),
) -> RuntimeCapabilityAssessment:
    """Assess workflow-declared dependencies without over-interpreting probes.

    'available' is positive evidence; 'disabled' is explicit negative build
    evidence. 'not_detected' and 'query_failed' remain unknown, not absent.
    Optional gaps degrade readiness; missing required dependencies block it.
    Empty declarations are not assessed rather than assumed ready.
    """
    required = tuple(dict.fromkeys(
        name.strip() for name in required_dependencies if name.strip()
    ))
    optional = tuple(dict.fromkeys(
        name.strip() for name in optional_dependencies if name.strip()
    ))
    overlap = {name.casefold() for name in required} & {name.casefold() for name in optional}
    if overlap:
        raise ValueError("A dependency cannot be both required and optional.")
    dependencies = document.get("dependencies")
    if not isinstance(dependencies, list):
        raise ValueError("Runtime environment document has no dependencies list.")
    by_name = {
        item["name"].strip().casefold(): item
        for item in dependencies
        if isinstance(item, Mapping) and isinstance(item.get("name"), str)
    }

    def state(name: str) -> str:
        entry = by_name.get(name.casefold())
        if entry is None:
            return "unknown"
        status = str(entry.get("status", "")).casefold()
        if status == "available":
            return "available"
        if status == "disabled":
            return "unavailable"
        return "unknown"

    required_unavailable = tuple(n for n in required if state(n) == "unavailable")
    required_unknown = tuple(n for n in required if state(n) == "unknown")
    optional_unavailable = tuple(n for n in optional if state(n) == "unavailable")
    optional_unknown = tuple(n for n in optional if state(n) == "unknown")
    if not required and not optional:
        status = "not_assessed"
    elif required_unavailable:
        status = "blocked"
    elif required_unknown:
        status = "unknown"
    elif optional_unavailable or optional_unknown:
        status = "degraded"
    else:
        status = "ready"
    return RuntimeCapabilityAssessment(
        capability=capability, status=status,
        required_unavailable=required_unavailable,
        required_unknown=required_unknown,
        optional_unavailable=optional_unavailable,
        optional_unknown=optional_unknown,
    )
