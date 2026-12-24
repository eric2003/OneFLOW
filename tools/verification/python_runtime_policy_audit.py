"""Static policy checks for Python cache isolation at executable boundaries."""

from __future__ import annotations

import argparse
import re
from pathlib import Path


_BOOTSTRAP_PATTERNS = (
    re.compile(r"sys\.dont_write_bytecode\s*=\s*True"),
    re.compile(r"configure_python_runtime\s*\("),
    re.compile(r"(?:from|import)\s+(?:grid|tools)(?:[.\s]|$)"),
)
_SPEC_LOADER = re.compile(r"spec_from_file_location\s*\(")


def find_dynamic_loader_violations(repository_root: Path) -> list[str]:
    """Find executable STL route wrappers that load local files before bootstrap."""
    root = repository_root.resolve()
    source_root = root / "grid" / "stl_to_gmsh"
    if not source_root.is_dir():
        return ["missing grid/stl_to_gmsh source directory"]

    violations: list[str] = []
    for path in sorted(source_root.rglob("*.py")):
        try:
            source = path.read_text(encoding="utf-8")
        except (OSError, UnicodeError) as error:
            violations.append(f"{path.relative_to(root)}: cannot read source: {error}")
            continue

        is_entrypoint = (
            path.name.startswith("run_")
            or path.name == "run_case.py"
            or "__name__ == \"__main__\"" in source
            or source.startswith("#!")
        )
        if not is_entrypoint:
            continue

        loader = _SPEC_LOADER.search(source)
        if loader is None:
            continue
        prefix = source[: loader.start()]
        if not any(pattern.search(prefix) for pattern in _BOOTSTRAP_PATTERNS):
            violations.append(
                f"{path.relative_to(root)}: dynamic local loader runs before "
                "the shared cache bootstrap"
            )
    return violations


def find_repository_policy_violations(repository_root: Path) -> list[str]:
    root = repository_root.resolve()
    violations = find_dynamic_loader_violations(root)

    for relative in ("grid/__init__.py", "tools/__init__.py"):
        path = root / relative
        if not path.is_file() or "configure_python_runtime" not in path.read_text(encoding="utf-8"):
            violations.append(f"{relative}: missing shared Python runtime bootstrap")

    ignore_path = root / ".gitignore"
    ignore_text = ignore_path.read_text(encoding="utf-8") if ignore_path.is_file() else ""
    for required in ("**/__pycache__/", "*.py[cod]", ".pytest_cache/", ".mypy_cache/", ".ruff_cache/"):
        if required not in ignore_text:
            violations.append(f".gitignore: missing cache defense rule {required}")

    workflow_root = root / ".github" / "workflows"
    for workflow in sorted(workflow_root.glob("*.yml")):
        text = workflow.read_text(encoding="utf-8")
        if "compileall" not in text:
            continue
        relative = workflow.relative_to(root)
        if "RUNNER_TEMP" not in text or "GITHUB_ENV" not in text:
            violations.append(
                f"{relative}: compileall must use runner-temporary runtime directories"
            )
        if "PYTHONPYCACHEPREFIX=" not in text or "ONEFLOW_HOME=" not in text:
            violations.append(
                f"{relative}: runner setup must export both ONEFLOW_HOME and "
                "PYTHONPYCACHEPREFIX before Python execution"
            )
        if "${{ github.workspace }}/../oneflow-user-data" in text:
            violations.append(
                f"{relative}: CI runtime data must use RUNNER_TEMP, not a checkout-relative path"
            )
    return violations


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    args = parser.parse_args()
    violations = find_repository_policy_violations(args.root)
    if violations:
        print("Python runtime cache policy violations:")
        for item in violations:
            print(f"  {item}")
        return 1
    print("PASS: Python entry points, package bootstraps, CI compileall and ignore rules are consistent.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
