"""Run fast local static and behavioral checks for the Python Workbench/Runtime."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

from tools.oneflow_gui.path_utils import is_path_within


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]


def main() -> int:
    """Run the same focused checks used by Python Tooling CI."""
    environment = os.environ.copy()
    environment.setdefault("QT_QPA_PLATFORM", "offscreen")
    environment.setdefault("PYTHONUNBUFFERED", "1")
    environment["PYTHONDONTWRITEBYTECODE"] = "1"
    oneflow_home = Path(environment.get("ONEFLOW_HOME", Path.home() / ".oneflow")).expanduser()
    ruff_cache = Path(environment.get("RUFF_CACHE_DIR", oneflow_home / "python" / "ruff-cache")).resolve()
    if is_path_within(ruff_cache, REPOSITORY_ROOT):
        raise RuntimeError(f"Ruff cache must be outside the source checkout: {ruff_cache}")
    ruff_cache.mkdir(parents=True, exist_ok=True)
    environment["RUFF_CACHE_DIR"] = str(ruff_cache)

    checks = (
        (
            "Python undefined-name check",
            (sys.executable, "-m", "ruff", "check", "--cache-dir", str(ruff_cache), "tools/oneflow_gui"),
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
