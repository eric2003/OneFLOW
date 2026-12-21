#!/usr/bin/env python3
"""Route entry point for the OECD/NEA-Vattenfall T-junction."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[8]
PARENT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(PARENT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_pipe_tee_cpp_case import main
if __name__ == "__main__":
    raise SystemExit(main())
