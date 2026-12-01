#!/usr/bin/env python3
"""Compare whole-wall and Gmsh-classified S-bend parametrization routes."""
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


def _route_passed(report: dict) -> bool:
    return report.get("status") == "PASS" or report.get("validated") is True


def _failure_stage(report: dict) -> str | None:
    stages = report.get("stages")
    if not isinstance(stages, dict):
        return None
    for name, result in stages.items():
        if isinstance(result, dict) and str(result.get("status", "")).upper() == "FAIL":
            return name
    return None


def _is_parametrization_failure(report: dict) -> bool:
    """Only permit adaptive fallback for explicit Gmsh parametrization failures."""
    if _failure_stage(report) != "gmsh":
        return False
    fragments = [
        report.get("gmsh_stdout_tail"),
        report.get("gmsh_stderr_tail"),
    ]
    error = report.get("error")
    if isinstance(error, dict):
        fragments.append(error.get("message"))
    elif error is not None:
        fragments.append(str(error))
    stage = report.get("stages", {}).get("gmsh", {})
    if isinstance(stage, dict):
        fragments.append(stage.get("message"))
    log = "\n".join(str(item) for item in fragments if item).lower()
    markers = (
        "could not create geometry",
        "failed to create geometry",
        "could not reparametr",
        "failed to reparametr",
        "could not compute parametr",
        "failed to compute parametr",
        "no parametrization",
        "no parameterization",
        "not parametrizable",
        "not parameterizable",
        "cannot be parametrized",
        "cannot be parameterized",
        "unable to parametr",
    )
    return any(marker in log for marker in markers)


def _run_whole_wall(
    stl: Path, output: Path, gmsh: str, mesh_size: float, timeout_seconds: float,
) -> dict:
    report_path = output.with_suffix(".report.json")
    try:
        report = generate_volume_mesh(
            stl, output, gmsh, mesh_size, mesh_size,
            gmsh_timeout_seconds=timeout_seconds,
            region_surface_topology="reparametrize",
            surface_organization="unified",
        )
        return report if isinstance(report, dict) else _read_report(report_path)
    except Exception as error:
        report = _read_report(report_path)
        report.setdefault("status", "FAIL")
        report.setdefault("error_type", type(error).__name__)
        report.setdefault("error", {"message": str(error)})
        return report


def _run_classified_patches(
    stl: Path, region_manifest: Path, output: Path, mesh_size: float,
    timeout_seconds: float,
) -> dict:
    patch_script = Path(__file__).with_name("run_gmsh_patch_experiment.py")
    command = [
        sys.executable, str(patch_script),
        "--stl", str(stl),
        "--region-manifest", str(region_manifest),
        "--output", str(output),
        "--mesh-size", str(mesh_size),
        "--timeout-seconds", str(timeout_seconds),
    ]
    try:
        result = subprocess.run(
            command, check=True, capture_output=True, text=True,
            timeout=timeout_seconds + 15.0,
        )
        report = _read_report(output.with_suffix(".report.json"))
        report.setdefault("stdout_tail", result.stdout[-12000:])
        report.setdefault("stderr_tail", result.stderr[-12000:])
        return report
    except subprocess.TimeoutExpired as error:
        report = _read_report(output.with_suffix(".report.json"))
        report.update({
            "status": "FAIL", "failure_stage": "comparison_timeout",
            "error": str(error), "timeout_seconds": timeout_seconds + 15.0,
        })
        return report
    except (subprocess.CalledProcessError, OSError) as error:
        report = _read_report(output.with_suffix(".report.json"))
        report.update({
            "status": "FAIL", "subprocess_error_type": type(error).__name__,
            "returncode": getattr(error, "returncode", None),
            "stdout_tail": str(getattr(error, "stdout", "") or "")[-12000:],
            "stderr_tail": str(getattr(error, "stderr", "") or "")[-12000:],
            "error": str(error),
        })
        return report


def run_adaptive(
    stl: Path, region_manifest: Path, output_directory: Path, gmsh: str,
    mesh_size: float = 0.20, timeout_seconds: float = 600.0,
) -> dict:
    """Try whole-region parametrization first; classify patches only on that failure."""
    stl = stl.expanduser().resolve()
    region_manifest = region_manifest.expanduser().resolve()
    output_directory = output_directory.expanduser().resolve()
    if not stl.is_file() or not region_manifest.is_file():
        raise FileNotFoundError("S-bend STL and unified region manifest must exist")
    if mesh_size <= 0 or timeout_seconds <= 0:
        raise ValueError("mesh size and timeout must be positive")
    output_directory.mkdir(parents=True, exist_ok=True)

    whole_mesh = output_directory / "whole_wall" / "s_bend.msh"
    patch_mesh = output_directory / "gmsh_wall_patches" / "s_bend.msh"
    whole_report = _run_whole_wall(stl, whole_mesh, gmsh, mesh_size, timeout_seconds)
    result = {
        "schema": "oneflow.s-bend-adaptive-parametrization",
        "version": 1,
        "input_stl": str(stl),
        "region_manifest": str(region_manifest),
        "mesh_size": mesh_size,
        "gmsh_executable": gmsh,
        "timeout_seconds_per_route": timeout_seconds,
        "attempts": [{
            "route": "whole_wall_reparametrization",
            "status": "PASS" if _route_passed(whole_report) else "FAIL",
            "report": whole_report,
            "mesh": str(whole_mesh),
        }],
        "selected_route": None,
        "fallback_reason": None,
        "status": "FAIL",
    }

    if _route_passed(whole_report):
        result.update({
            "status": "PASS",
            "selected_route": "whole_wall_reparametrization",
            "decision": "Whole-region route passed; Gmsh classification was not run.",
        })
    elif _is_parametrization_failure(whole_report):
        result["fallback_reason"] = "Gmsh whole-region parametrization failure"
        patch_report = _run_classified_patches(
            stl, region_manifest, patch_mesh, mesh_size, timeout_seconds,
        )
        patch_passed = _route_passed(patch_report)
        result["attempts"].append({
            "route": "gmsh_classified_wall_patches",
            "status": "PASS" if patch_passed else "FAIL",
            "report": patch_report,
            "mesh": str(patch_mesh),
        })
        if patch_passed:
            result.update({
                "status": "PASS",
                "selected_route": "gmsh_classified_wall_patches",
                "decision": "Whole-region parametrization failed; Gmsh-classified patches passed.",
            })
        else:
            result["decision"] = (
                "Whole-region parametrization failed and the Gmsh-classified fallback also failed."
            )
    else:
        result["decision"] = (
            "Whole-region route failed for a reason not identified as a parametrization failure; "
            "fallback was deliberately not attempted."
        )

    report_path = output_directory / "adaptive.report.json"
    report_path.write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps({
        "adaptive_report": str(report_path),
        "status": result["status"],
        "selected_route": result["selected_route"],
        "attempted_routes": [item["route"] for item in result["attempts"]],
    }, indent=2))
    return result


def compare(
    stl: Path, region_manifest: Path, output_directory: Path, gmsh: str,
    mesh_size: float = 0.20, timeout_seconds: float = 600.0,
) -> dict:
    """Run both routes as an explicit comparison, independent of adaptive selection."""
    stl = stl.expanduser().resolve()
    region_manifest = region_manifest.expanduser().resolve()
    output_directory = output_directory.expanduser().resolve()
    if not stl.is_file() or not region_manifest.is_file():
        raise FileNotFoundError("S-bend STL and unified region manifest must exist")
    output_directory.mkdir(parents=True, exist_ok=True)

    whole_wall_mesh = output_directory / "whole_wall" / "s_bend.msh"
    patch_mesh = output_directory / "gmsh_wall_patches" / "s_bend.msh"
    whole_wall_report = _run_whole_wall(stl, whole_wall_mesh, gmsh, mesh_size, timeout_seconds)
    patch_report = _run_classified_patches(
        stl, region_manifest, patch_mesh, mesh_size, timeout_seconds,
    )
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
                "status": "PASS" if _route_passed(whole_wall_report) else "FAIL",
                "report": whole_wall_report,
                "mesh": str(whole_wall_mesh),
            },
            "gmsh_classified_wall_patches": {
                "status": "PASS" if _route_passed(patch_report) else "FAIL",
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
    return comparison


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stl", type=Path, required=True)
    parser.add_argument("--region-manifest", type=Path, required=True)
    parser.add_argument("--output-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.20)
    parser.add_argument("--timeout-seconds", type=float, default=600.0)
    parser.add_argument(
        "--mode", choices=("compare", "adaptive"), default="adaptive",
        help="compare both routes, or try whole-region first with parametrization-only fallback",
    )
    args = parser.parse_args()
    if args.mesh_size <= 0 or args.timeout_seconds <= 0:
        parser.error("mesh size and timeout must be positive")
    if args.mode == "adaptive":
        report = run_adaptive(
            args.stl, args.region_manifest, args.output_directory,
            args.gmsh, args.mesh_size, args.timeout_seconds,
        )
        if report["status"] != "PASS":
            raise SystemExit(1)
        return
    report = compare(
        args.stl, args.region_manifest, args.output_directory,
        args.gmsh, args.mesh_size, args.timeout_seconds,
    )
    if report["routes"]["gmsh_classified_wall_patches"]["status"] != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
