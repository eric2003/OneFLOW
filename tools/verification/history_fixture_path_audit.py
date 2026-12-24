"""Audit historical STL fixture references against the canonical fixture tree."""

from __future__ import annotations

import json
import re
from pathlib import Path


_TEXT_SUFFIXES = {
    ".bat", ".c", ".cc", ".cmake", ".cpp", ".cxx", ".h", ".hpp", ".hxx", ".ini", ".json",
    ".md", ".ps1", ".py", ".rst", ".sh", ".toml", ".txt", ".xml",
    ".yml", ".yaml",
}
_SCAN_ROOTS = (".github", "docs", "grid", "tests", "tools")


def _fixture_names(repository_root: Path) -> tuple[str, ...]:
    fixture_root = repository_root / "grid" / "stl_to_gmsh" / "3d" / "fixtures"
    if not fixture_root.is_dir():
        return ()
    return tuple(sorted(path.name for path in fixture_root.iterdir() if path.is_dir()))


def find_stale_fixture_references(repository_root: Path) -> list[str]:
    """Find references to pre-fixtures paths for every canonical fixture family.

    Fixture family names come from the checked-in fixture tree; this audit does
    not maintain a second list of Cube, Sphere, or other geometry names.
    """
    root = repository_root.resolve()
    fixture_names = _fixture_names(root)
    if not fixture_names:
        return ["missing canonical STL fixture directory: grid/stl_to_gmsh/3d/fixtures"]

    fixture_pattern = re.compile(
        r"grid/stl_to_gmsh/3d/(?:fixtures/)?(?:"
        + "|".join(re.escape(name) for name in fixture_names)
        + r")(?:/[A-Za-z0-9_.-]+)*"
    )
    # Baseline script strings are immutable implementation identities, not
    # live paths in the current checkout. Keep their historical meaning while
    # auditing all active source, test, GUI, Catalog, documentation and CI paths.
    compatibility_path = root / "tools" / "verification" / "geometry_legacy_allowlist.json"
    try:
        compatibility = json.loads(compatibility_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError):
        compatibility = {}
    historical_script_identities = {
        item["script"]
        for item in compatibility.get("baseline_implementations", [])
        if isinstance(item, dict) and isinstance(item.get("script"), str)
    }
    violations: list[str] = []
    scan_roots = [root / relative for relative in _SCAN_ROOTS if (root / relative).is_dir()]
    candidates = [path for path in root.iterdir() if path.is_file()]
    for scan_root in scan_roots:
        candidates.extend(scan_root.rglob("*"))
    for path in sorted(candidates):
        if not path.is_file() or path.suffix.lower() not in _TEXT_SUFFIXES:
            continue
        try:
            source = path.read_text(encoding="utf-8")
        except (OSError, UnicodeError):
            continue
        normalized = source.replace("\\", "/")
        for line_number, line in enumerate(normalized.splitlines(), start=1):
            for match in fixture_pattern.finditer(line):
                reference = match.group(0).rstrip(".,;:)]}")
                try:
                    relative = path.relative_to(root).as_posix()
                except ValueError:
                    relative = str(path)
                if (
                    relative == "tools/verification/geometry_legacy_allowlist.json"
                    and reference in historical_script_identities
                ):
                    continue
                if "/fixtures/" not in reference:
                    violations.append(
                        f"{relative}:{line_number}: reference uses a pre-fixtures path: {reference}"
                    )
                    continue
                target = (root / reference).resolve()
                try:
                    target.relative_to(root)
                except ValueError:
                    violations.append(
                        f"{relative}:{line_number}: fixture reference escapes the repository: {reference}"
                    )
                    continue
                if not target.exists():
                    violations.append(
                        f"{relative}:{line_number}: referenced fixture path does not exist: {reference}"
                    )

    catalog_path = root / "grid" / "case_catalog.json"
    try:
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        return violations + [f"cannot read grid/case_catalog.json: {error}"]

    fixture_root = root / "grid" / "stl_to_gmsh" / "3d" / "fixtures"
    for entry in catalog.get("cases", []):
        directory = entry.get("directory")
        if not isinstance(directory, str):
            continue
        case_path = (root / directory).resolve()
        try:
            case_path.relative_to(fixture_root.resolve())
        except ValueError:
            continue
        if not case_path.is_dir():
            violations.append(
                f"grid/case_catalog.json: {entry.get('id')}: missing fixture Case directory {directory}"
            )
        execution = entry.get("execution")
        generates_input = isinstance(execution, dict) and execution.get("generates_input") is True
        if entry.get("fixture") is True and not generates_input:
            if not (case_path / "input" / "model.stl").is_file():
                violations.append(
                    f"grid/case_catalog.json: {entry.get('id')}: fixture STL is missing under {directory}"
                )
        provenance = entry.get("geometry_provenance")
        manifest = provenance.get("manifest") if isinstance(provenance, dict) else None
        if isinstance(manifest, str):
            manifest_path = (root / manifest).resolve()
            try:
                manifest_path.relative_to(root)
            except ValueError:
                violations.append(
                    f"grid/case_catalog.json: {entry.get('id')}: geometry manifest escapes the repository: {manifest}"
                )
                continue
            if not manifest_path.is_file():
                violations.append(
                    f"grid/case_catalog.json: {entry.get('id')}: missing geometry manifest {manifest}"
                )
    return violations
