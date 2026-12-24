"""Static policy checks for Python cache isolation at executable boundaries."""

from __future__ import annotations

import argparse
import re
from pathlib import Path

from tools.oneflow_gui.path_utils import relative_path_within


_BOOTSTRAP_PATTERNS = (
    re.compile(r"sys\.dont_write_bytecode\s*=\s*True"),
    re.compile(r"configure_python_runtime\s*\("),
    # Match the actual root variable name rather than requiring one spelling.
    re.compile(
        r"(?s)if\\s+str\\((?P<root>[A-Za-z_]\\w*)\\)\\s+not\\s+in\\s+sys\\.path\\s*:"
        r"\\s*sys\\.path\\.insert\\(0,\\s*str\\((?P=root)\\)\\)\\s*"
        r"import\\s+grid\\s+# noqa: F401\\b"
    ),
)
_DYNAMIC_LOADER = re.compile(r"(?:spec_from_file_location|runpy\.run_path)\s*\(")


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
            violations.append(f"{relative_path_within(path, root)}: cannot read source: {error}")
            continue

        is_entrypoint = (
            path.name.startswith("run_")
            or path.name == "run_case.py"
            or "__name__ == \"__main__\"" in source
            or source.startswith("#!")
        )
        if not is_entrypoint:
            continue

        loader = _DYNAMIC_LOADER.search(source)
        if loader is None:
            continue
        prefix = source[: loader.start()]
        if not any(pattern.search(prefix) for pattern in _BOOTSTRAP_PATTERNS):
            violations.append(
                f"{relative_path_within(path, root)}: dynamic local loader runs before "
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

    path_identity_contracts = (
        "tools/verification/python_source_artifact_audit.py",
        "tools/verification/geometry_implementation_audit.py",
        "tools/verification/implementation_detection.py",
        "tools/verification/preflight.py",
        "tools/oneflow_gui/test_inventory.py",
    )
    for relative in path_identity_contracts:
        path = root / relative
        if path.is_file() and (
            "relative_path_within" not in path.read_text(encoding="utf-8")
            or ".relative_to(" in path.read_text(encoding="utf-8")
        ):
            violations.append(
                f"{relative}: path boundaries must use relative_path_within, "
                "not lexical Path.relative_to comparisons"
            )

    preflight = root / "tools" / "oneflow_gui" / "preflight.py"
    if preflight.is_file():
        preflight_source = preflight.read_text(encoding="utf-8")
        if "--cache-dir" not in preflight_source or "RUFF_CACHE_DIR" not in preflight_source or "is_path_within" not in preflight_source:
            violations.append("preflight.py: Ruff cache must be directed outside the source checkout")

    workflow_root = root / ".github" / "workflows"
    for workflow in sorted(workflow_root.glob("*.yml")):
        text = workflow.read_text(encoding="utf-8")
        uses_python = any(marker in text for marker in ("setup-python", "python ", "python3 "))
        if not uses_python:
            continue
        relative = relative_path_within(workflow, root)
        if "RUNNER_TEMP" not in text or "GITHUB_ENV" not in text:
            violations.append(
                f"{relative}: Python execution must use runner-temporary runtime directories"
            )
        if "PYTHONPYCACHEPREFIX=" not in text or "ONEFLOW_HOME=" not in text or "RUFF_CACHE_DIR=" not in text:
            violations.append(
                f"{relative}: runner setup must export both ONEFLOW_HOME and "
                "PYTHONPYCACHEPREFIX, and RUFF_CACHE_DIR before Python execution"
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
    print("PASS: Python entry points, package bootstraps, CI runtime directories and ignore rules are consistent.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
