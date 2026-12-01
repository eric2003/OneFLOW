#!/usr/bin/env python3
"""Compare whole-wall reparametrization with Gmsh-classified S-bend wall patches."""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh


def _read_report(path: Path) -> dict:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}


def compare(stl: Path, region_manifest: Path, output_directory: Path, gmsh: str,
            mesh_size: float = 0.20, timeout_seconds: float = 600.0) -> dict:
    stl = stl.expanduser().resolve()
    region_manifest = region_manifest.expanduser().resolve()
    output_directory = output_directory.expanduser().resolve()
    if not stl.is_file() or not region_manifest.is_file():
        raise FileNotFoundError("S-bend STL and unified region manifest must exist")
    output_directory.mkdir(parents=True, exist_ok=True)

    whole_wall_mesh = output_directory / "whole_wall" / "s_bend.msh"
    patch_mesh = output_directory / "gmsh_wall_patches" / "s_bend.msh"
    whole_wall_report_path = whole_wall_mesh.with_suffix(".report.json")
    patch_report_path = patch_mesh.with_suffix(".report.json")

    # Route A: the existing region-aware path, retaining the Wall as one
    # semantic region and asking the current CreateTopology/CreateGeometry
    # route to parameterize it as a whole.
    try:
        whole_wall_report = generate_volume_mesh(
            stl, whole_wall_mesh, gmsh, mesh_size, mesh_size,
            gmsh_timeout_seconds=timeout_seconds,
            region_surface_topology="reparametrize",
            surface_organization="unified",
        )
    except Exception as error:
        whole_wall_report = _read_report(whole_wall_report_path)
        whole_wall_report.setdefault("status", "FAIL")
        whole_wall_report.setdefault("error_type", type(error).__name__)
        whole_wall_report.setdefault("error", str(error))

    # Route B: Gmsh itself classifies the closed shell into parametrizable
    # patches. Failure of Route A must not prevent this independent attempt.
    patch_script = Path(__file__).with_name("run_gmsh_patch_experiment.py")
    command = [
        sys.executable, str(patch_script),
        "--stl", str(stl),
        "--region-manifest", str(region_manifest),
        "--output", str(patch_mesh),
        "--mesh-size", str(mesh_size),
        "--timeout-seconds", str(timeout_seconds),
    ]
    try:
        result = subprocess.run(
            command, check=True, capture_output=True, text=True,
            timeout=timeout_seconds + 15.0,
        )
        patch_report = _read_report(patch_report_path)
        patch_report.setdefault("stdout_tail", result.stdout[-12000:])
        patch_report.setdefault("stderr_tail", result.stderr[-12000:])
    except subprocess.TimeoutExpired as error:
        patch_report = _read_report(patch_report_path)
        patch_report.update({
            "status": "FAIL", "failure_stage": "comparison_timeout",
            "error": str(error), "timeout_seconds": timeout_seconds + 15.0,
        })
    except subprocess.CalledProcessError as error:
        patch_report = _read_report(patch_report_path)
        patch_report.update({
            "status": "FAIL", "subprocess_error_type": "CalledProcessError",
            "returncode": error.returncode,
            "stdout_tail": (error.stdout or "")[-12000:],
            "stderr_tail": (error.stderr or "")[-12000:],
        })

    def route_status(report: dict) -> str:
        if report.get("status") == "PASS" or report.get("validated") is True:
            return "PASS"
        return "FAIL"

    comparison = {
        "schema": "oneflow.s-bend-parametrization-comparison",
        "version": 1,
        "input_stl": str(stl),
        "region_manifest": str(region_manifest),
        "mesh_size": mesh_size,
        "gmsh_executable": gmsh,
        "timeout_seconds_per_route": timeout_seconds,
        "routes": {
            "whole_wall_reparametrization": {
                "status": route_status(whole_wall_report),
                "report": whole_wall_report,
                "mesh": str(whole_wall_mesh),
            },
            "gmsh_classified_wall_patches": {
                "status": route_status(patch_report),
                "report": patch_report,
                "mesh": str(patch_mesh),
            },
        },
    }
    comparison_path = output_directory / "comparison.report.json"
    comparison_path.write_text(
        json.dumps(comparison, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps({
        "comparison_report": str(comparison_path),
        "whole_wall_status": comparison["routes"]["whole_wall_reparametrization"]["status"],
        "gmsh_wall_patches_status": comparison["routes"]["gmsh_classified_wall_patches"]["status"],
    }, indent=2))
    # The patch route is the required route; Route A is deliberately
    # non-blocking and may fail as a documented comparison result.
    return comparison


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stl", type=Path, required=True)
    parser.add_argument("--region-manifest", type=Path, required=True)
    parser.add_argument("--output-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.20)
    parser.add_argument("--timeout-seconds", type=float, default=600.0)
    args = parser.parse_args()
    if args.mesh_size <= 0 or args.timeout_seconds <= 0:
        parser.error("mesh size and timeout must be positive")
    report = compare(
        args.stl, args.region_manifest, args.output_directory,
        args.gmsh, args.mesh_size, args.timeout_seconds,
    )
    if report["routes"]["gmsh_classified_wall_patches"]["status"] != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
