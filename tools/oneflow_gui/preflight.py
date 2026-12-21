"""Run fast local static and behavioral checks for the Python Workbench/Runtime."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]


def main() -> int:
    """Run the same focused checks used by Python Tooling CI."""
    environment = os.environ.copy()
    environment.setdefault("QT_QPA_PLATFORM", "offscreen")
    environment.setdefault("PYTHONUNBUFFERED", "1")
    environment["PYTHONDONTWRITEBYTECODE"] = "1"

    checks = (
        (
            "Python undefined-name check",
            (sys.executable, "-m", "ruff", "check", "tools/oneflow_gui"),
        ),
        (
            "GUI and Runtime contract tests",
            (sys.executable, "-m", "tools.oneflow_gui.runtime_contracts"),
        ),
    )
    for label, command in checks:
        print(f"==> {label}", flush=True)
        completed = subprocess.run(
            command,
            cwd=REPOSITORY_ROOT,
            env=environment,
            check=False,
        )
        if completed.returncode:
            print(f"Preflight failed: {label}", file=sys.stderr, flush=True)
            return completed.returncode
    print("GUI and Runtime preflight passed.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
