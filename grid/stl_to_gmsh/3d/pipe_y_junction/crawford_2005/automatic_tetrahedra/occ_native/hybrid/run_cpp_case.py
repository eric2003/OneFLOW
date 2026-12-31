#!/usr/bin/env python3
"""Hybrid Crawford route: C++ constructs OCC geometry; Python owns mesh-contract validation."""
from __future__ import annotations
import argparse
import importlib.util
import json
import subprocess
from pathlib import Path
import sys

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "grid/case_catalog.json").is_file())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
import grid  # noqa: F401  # initialize the shared Python runtime/cache policy before local loading

CPP_RUNNER = Path(__file__).resolve().parents[2] / "cpp" / "run_cpp_case.py"
SPEC = importlib.util.spec_from_file_location("crawford_cpp_route_runner", CPP_RUNNER)
if SPEC is None or SPEC.loader is None:
    raise ImportError(f"cannot load C++ route runner: {CPP_RUNNER}")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)

def run_case(case_directory: Path, **kwargs):
    meshes = MODULE.run_case(case_directory, **kwargs)
    # Python independently checks persisted reports and benchmark-derived port identities.
    for mesh in meshes:
        report_path = mesh.with_suffix(".report.json")
        report = json.loads(report_path.read_text(encoding="utf-8"))
        if report.get("implementation") != "cpp" or report.get("validated") is not True:
            raise RuntimeError(f"native CORE report is invalid: {report_path}")
        report["implementation"] = "hybrid"
        report["implementation_id"] = "pipe_y_junction.crawford_2005.occ_native.hybrid"
        roles = report.get("port_boundary_roles", {})
        if set(roles) != {"leg_1", "leg_2", "leg_3"}:
            raise RuntimeError(f"Python hybrid contract check failed: {roles}")
        report["hybrid_python_contract_validation"] = True
        report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return meshes

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", default="gmsh")
    parser.add_argument("--mesh-size-mm", type=float, default=5.08)
    parser.add_argument("--flow-configuration", choices=("both", "dividing", "combining"), default="both")
    parser.add_argument("--executable", type=Path)
    args = parser.parse_args()
    try:
        for mesh in run_case(args.case_directory, gmsh=args.gmsh, mesh_size_mm=args.mesh_size_mm,
                             flow_configuration=args.flow_configuration, executable=args.executable):
            print(f"PASS: hybrid Crawford Y-junction mesh: {mesh}", flush=True)
    except (OSError, RuntimeError, ValueError, subprocess.SubprocessError) as error:
        parser.exit(2, f"Crawford Hybrid route failed: {error}\n")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
