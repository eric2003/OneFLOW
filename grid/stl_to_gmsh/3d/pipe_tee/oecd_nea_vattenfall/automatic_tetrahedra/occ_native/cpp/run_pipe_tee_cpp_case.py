#!/usr/bin/env python3
"""Compatibility entry point delegating to the shared OECD/NEA C++ runner."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[8]
PARENT = Path(__file__).resolve().parents[2]
for item in (ROOT, PARENT):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

from run_pipe_tee_cpp_case import main, run_case

if __name__ == "__main__":
    raise SystemExit(main())
