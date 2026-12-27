"""Install the repository-local Git pre-commit compliance hook."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path


def main() -> int:
    repository_root = Path(__file__).resolve().parents[1]
    hook = repository_root / ".githooks" / "pre-commit"
    if not hook.is_file():
        print(f"Git hook is missing: {hook}", file=sys.stderr)
        return 1

    try:
        result = subprocess.run(
            ("git", "rev-parse", "--show-toplevel"),
            cwd=repository_root,
            check=True,
            capture_output=True,
            text=True,
        )
    except (OSError, subprocess.CalledProcessError) as error:
        print(f"Not a valid Git checkout: {error}", file=sys.stderr)
        return 1

    actual_root = Path(result.stdout.strip()).resolve()
    if actual_root != repository_root.resolve():
        print(
            f"Installer root mismatch: expected {repository_root}, got {actual_root}",
            file=sys.stderr,
        )
        return 1

    try:
        subprocess.run(
            ("git", "config", "--local", "core.hooksPath", ".githooks"),
            cwd=repository_root,
            check=True,
        )
    except (OSError, subprocess.CalledProcessError) as error:
        print(f"Could not configure Git hooks: {error}", file=sys.stderr)
        return 1

    print("Installed OneFLOW pre-commit hook (core.hooksPath=.githooks).")
    print("The hook runs the read-only engineering preflight; technical tests remain separate.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
