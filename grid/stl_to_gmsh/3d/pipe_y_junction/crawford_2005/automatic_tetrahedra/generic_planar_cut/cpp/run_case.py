#!/usr/bin/env python3
"""Run the Crawford Y-junction route with the native C++ cutting CORE."""
from __future__ import annotations

from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[8]
PYTHON_RUNNER = (
    Path(__file__).resolve().parents[1] / "python"
)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(PYTHON_RUNNER) not in sys.path:
    sys.path.insert(0, str(PYTHON_RUNNER))

from run_case import main  # noqa: E402


if __name__ == "__main__":
    raise SystemExit(main(use_cpp_core=True))
