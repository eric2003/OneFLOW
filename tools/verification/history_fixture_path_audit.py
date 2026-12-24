"""Audit historical STL fixture references against the canonical fixture tree."""

from __future__ import annotations

import json
from pathlib import Path


_TEXT_SUFFIXES = {
    ".bat", ".c", ".cmake", ".cpp", ".h", ".hpp", ".ini", ".json",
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

    legacy_prefixes = tuple(
        f"grid/stl_to_gmsh/3d/{name}/" for name in fixture_names
    )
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
                if any(prefix in line for prefix in legacy_prefixes):
                    try:
                        relative = path.relative_to(root).as_posix()
                    except ValueError:
                        relative = str(path)
                    violations.append(
                        f"{relative}:{line_number}: reference uses a pre-fixtures path"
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
        provenance = entry.get("geometry_provenance")
        manifest = provenance.get("manifest") if isinstance(provenance, dict) else None
        if isinstance(manifest, str):
            manifest_path = (root / manifest).resolve()
            if not manifest_path.is_file():
                violations.append(
                    f"grid/case_catalog.json: {entry.get('id')}: missing geometry manifest {manifest}"
                )
    return violations
