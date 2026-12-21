#!/usr/bin/env python3
"""Native C++ implementation of the OECD/NEA-Vattenfall Manual STL alias.

This benchmark-specific route intentionally retains the documented temporary
alias to OCC-to-STL. It does not claim an independent hand-built STL source.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[8]
PARENT = Path(__file__).resolve().parents[2]
for item in (ROOT, PARENT, Path(__file__).resolve().parent):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

from run_pipe_tee_cpp_stl_case import main

if __name__ == "__main__":
    raise SystemExit(main("manual_stl"))
