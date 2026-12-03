#!/usr/bin/env python3
"""Entry point for the circular comparison OCC-to-STL route."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[7]
PARENT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(PARENT))
from run_circular_tee_occ_to_stl_case import main
if __name__ == "__main__":
    raise SystemExit(main())
