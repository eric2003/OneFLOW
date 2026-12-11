#!/usr/bin/env python3
"""Python Generic Planar Cut route for the square-duct T-junction."""
from pathlib import Path
import sys
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[7]
PARENT = Path(__file__).resolve().parents[1]
for entry in (ROOT, PARENT):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))
from run_square_tee_generic_planar_cut_case import main
if __name__ == "__main__":
    raise SystemExit(main())
