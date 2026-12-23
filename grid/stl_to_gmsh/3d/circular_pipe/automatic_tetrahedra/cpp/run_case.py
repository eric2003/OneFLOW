#!/usr/bin/env python3
"""Run the circular-pipe route through its native C++ implementation."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROUTE_ROOT = HERE.parent
sys.path.insert(0, str(ROUTE_ROOT))

from run_circular_pipe_cpp_case import main  # noqa: E402


if __name__ == "__main__":
    raise SystemExit(main())
