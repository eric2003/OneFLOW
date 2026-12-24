"""Detect or remove generated Python cache artifacts from the source checkout."""

from __future__ import annotations

import argparse
import os
import shutil
from pathlib import Path

from tools.oneflow_gui.path_utils import relative_path_within


CACHE_DIRECTORIES = {"__pycache__", ".pytest_cache", ".mypy_cache", ".ruff_cache"}
CACHE_SUFFIXES = {".pyc", ".pyo"}
EXCLUDED_DIRECTORIES = {".git", ".venv", "venv", "build", "out", "cmake-build-debug", "cmake-build-release"}


def find_source_artifacts(repository_root: Path) -> list[Path]:
    root = repository_root.resolve()
    found: list[Path] = []
    for current, directory_names, file_names in os.walk(root):
        directory_names[:] = sorted(
            name for name in directory_names
            if name not in EXCLUDED_DIRECTORIES
        )
        for name in tuple(directory_names):
            if name in CACHE_DIRECTORIES:
                found.append(Path(current) / name)
                directory_names.remove(name)
        for name in file_names:
            path = Path(current) / name
            if path.suffix.lower() in CACHE_SUFFIXES or name == ".coverage":
                found.append(path)
    return sorted(found)


def relative_source_artifact_path(path: Path, repository_root: Path) -> Path:
    """Render a path relative to the checkout using filesystem identity.

    Path.relative_to compares spellings and fails for Windows long/8.3 aliases.
    """
    return relative_path_within(path, repository_root)


def clean_source_artifacts(repository_root: Path) -> list[Path]:
    removed: list[Path] = []
    for path in find_source_artifacts(repository_root):
        if path.is_dir():
            shutil.rmtree(path)
        else:
            path.unlink(missing_ok=True)
        removed.append(path)
    return removed


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--clean", action="store_true", help="remove detected cache artifacts before checking")
    args = parser.parse_args()

    if args.clean:
        removed = clean_source_artifacts(args.root)
        print(f"Removed {len(removed)} Python cache artifact(s).")

    remaining = find_source_artifacts(args.root)
    if remaining:
        print("Python runtime artifacts found in the source tree:")
        for path in remaining:
            print(f"  {relative_source_artifact_path(path, args.root)}")
        return 1
    print("PASS: no Python bytecode or tool-cache artifacts in the source tree.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
