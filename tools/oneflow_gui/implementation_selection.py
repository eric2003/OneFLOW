"""Shared, deterministic resolution of catalog-declared Case implementations.

A sole implementation is unambiguous and may be selected automatically.
Cases with multiple implementations always require an explicit implementation ID.
Catalog ordering and legacy default flags are never selection policies.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any


@dataclass(frozen=True, slots=True)
class CaseImplementationSelection:
    """The validated implementation chosen for one Case."""

    implementation_id: str | None
    implementation: Any | None
    explicit: bool


def _field(item: Any, name: str, default: Any = None) -> Any:
    if isinstance(item, Mapping):
        return item.get(name, default)
    return getattr(item, name, default)


def resolve_case_implementation(
    case_id: str,
    implementations: Sequence[Any],
    implementation_id: str | None = None,
    *,
    require_executable: bool = True,
) -> CaseImplementationSelection:
    """Resolve one implementation without order- or default-based fallbacks."""
    if not implementations:
        if implementation_id is not None:
            raise ValueError(
                f"Case {case_id!r} does not declare geometry implementations."
            )
        return CaseImplementationSelection(None, None, False)

    identifiers: list[str] = []
    for item in implementations:
        identifier = _field(item, "id", _field(item, "implementation_id"))
        if not isinstance(identifier, str) or not identifier.strip():
            raise ValueError(
                f"Case {case_id!r} has an implementation without a valid ID."
            )
        if identifier in identifiers:
            raise ValueError(
                f"Case {case_id!r} declares duplicate implementation ID {identifier!r}."
            )
        identifiers.append(identifier)

    explicit = implementation_id is not None
    if implementation_id is None:
        if len(implementations) != 1:
            raise ValueError(
                f"Case {case_id!r} provides multiple implementations; "
                "select one explicitly by implementation ID."
            )
        selected = implementations[0]
        selected_id = identifiers[0]
    else:
        try:
            index = identifiers.index(implementation_id)
        except ValueError as error:
            raise ValueError(
                f"Case {case_id!r} has no implementation {implementation_id!r}."
            ) from error
        selected = implementations[index]
        selected_id = implementation_id

    if require_executable:
        kind = _field(selected, "kind")
        if kind not in {"python", "hybrid", "cpp"}:
            raise ValueError(
                f"Case {case_id!r} implementation {selected_id!r} "
                f"uses unsupported kind {kind!r}; expected python, hybrid, or cpp."
            )
        status = _field(selected, "status", "Implemented")
        if status in {"Not Implemented", "Blocked", "Not Applicable"}:
            raise ValueError(
                f"Case {case_id!r} implementation {selected_id!r} "
                f"has status {status!r} and cannot be executed."
            )
        runner = _field(selected, "runner", "script")
        if runner == "native_cli":
            if kind != "cpp":
                raise ValueError(
                    f"Case {case_id!r} implementation {selected_id!r} "
                    "must use kind='cpp' with runner='native_cli'."
                )
            command = _field(selected, "command")
            if (
                not isinstance(command, str)
                or not command.strip()
                or any(not (character.islower() or character.isdigit() or character == "-")
                       for character in command)
            ):
                raise ValueError(
                    f"Case {case_id!r} implementation {selected_id!r} "
                    "must declare a valid native CLI command."
                )
        elif runner == "script":
            script = _field(selected, "script", _field(selected, "runner_script"))
            if script is None or not str(script).strip():
                raise ValueError(
                    f"Case {case_id!r} implementation {selected_id!r} "
                    "must declare an executable script."
                )
        else:
            raise ValueError(
                f"Case {case_id!r} implementation {selected_id!r} "
                f"uses unsupported runner {runner!r}."
            )
    return CaseImplementationSelection(selected_id, selected, explicit)
