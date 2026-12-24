from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from oneflow_python_runtime import configure_python_runtime
configure_python_runtime()

SHARED = ROOT / "grid/stl_to_gmsh/3d/straight_duct/rectangular_duct/run_case.py"
spec = importlib.util.spec_from_file_location("rectangular_duct_shared", SHARED)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.25)
    args = parser.parse_args()
    module.run_case(args.case_directory, args.gmsh, args.mesh_size, "generic_planar_cut")


if __name__ == "__main__":
    main()
