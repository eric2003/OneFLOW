#!/usr/bin/env python3
"""Generate and validate the OCC Native straight rectangular diffuser mesh."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
GEOMETRY = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/python"
if str(GEOMETRY) not in sys.path:
    sys.path.insert(0, str(GEOMETRY))

from grid.stl_to_gmsh.converter import inspect_msh4
from tools.verification.implementation_events import (
    ImplementationStageEvent,
    refresh_implementation_event_directory,
)
from rectangular_diffuser import build_occ_geo, load_config

EXPECTED_GROUPS = {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")}
DEFAULT_CONFIG = GEOMETRY.parent / "configs" / "generic.json"


def validate_mesh(path: Path) -> dict:
    summary = inspect_msh4(path)
    groups = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
    if groups != EXPECTED_GROUPS:
        raise RuntimeError(f"Physical Groups {sorted(groups)} != {sorted(EXPECTED_GROUPS)}")
    counts = {
        (item["dimension"], item["name"]): item.get("element_count", 0)
        for item in summary["physical_groups"]
    }
    empty = sorted(
        f"{dimension}:{name}" for dimension, name in EXPECTED_GROUPS
        if counts.get((dimension, name), 0) <= 0
    )
    if empty:
        raise RuntimeError(f"Empty Physical Groups: {empty}")
    if summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
        raise RuntimeError("Volume mesh must contain tetrahedra and boundary triangles")
    return summary


def run_case(
    case_directory: Path,
    gmsh: str,
    config_path: Path = DEFAULT_CONFIG,
    mesh_size: float | None = None,
) -> Path:
    case_root = Path(case_directory).expanduser().resolve()
    events_directory = refresh_implementation_event_directory(case_root / "events")
    implementation_id = (
        "stl_to_gmsh.variable_section_duct.rectangular_straight_diffuser.occ_native.python"
    )

    def record_stage(stage_id: str, module: str):
        return ImplementationStageEvent(
            events_directory / f"{stage_id}.events.jsonl",
            stage_id,
            language="python",
            implementation_id=implementation_id,
            module=module,
            mode="PYTHON",
        )

    with record_stage("implementation_preflight", "rectangular_diffuser.occ_native_runner"):
        config_path = Path(config_path).expanduser().resolve()
        config = load_config(config_path)
        configured_size = config.get("discretization", {}).get("mesh_size", 0.15)
        size = configured_size if mesh_size is None else mesh_size
        if isinstance(size, bool) or not isinstance(size, (int, float)) or not math.isfinite(size) or size <= 0:
            raise ValueError("mesh_size must be finite and positive")
        executable = shutil.which(gmsh) or gmsh

        input_dir, results_dir = case_root / "input", case_root / "results"
        input_dir.mkdir(parents=True, exist_ok=True)
        results_dir.mkdir(parents=True, exist_ok=True)
        geo = input_dir / "rectangular_straight_diffuser_occ_native.geo"
        mesh = results_dir / "rectangular_straight_diffuser.msh"
        report_path = results_dir / "rectangular_straight_diffuser.route-report.json"
        mesh.unlink(missing_ok=True)
        report_path.unlink(missing_ok=True)

    with record_stage("occ_geometry_generation", "rectangular_diffuser.build_occ_geo"):
        geo.write_text(build_occ_geo(config, float(size), msh_version=4.1), encoding="utf-8")

    with record_stage("volume_mesh_generation", "gmsh"):
        command = [executable, str(geo), "-3", "-format", "msh4", "-o", str(mesh)]
        try:
            completed = subprocess.run(command, check=True, capture_output=True, text=True)
        except subprocess.CalledProcessError as error:
            detail = error.stderr or error.stdout or str(error)
            raise RuntimeError(f"OCC Native rectangular diffuser meshing failed: {detail[-5000:]}") from error
        if not mesh.is_file() or mesh.stat().st_size == 0:
            raise RuntimeError("Gmsh returned success but did not create a non-empty MSH file")

    with record_stage("mesh_validation", "grid.stl_to_gmsh.converter.inspect_msh4"):
        summary = validate_mesh(mesh)

    report = {
        "schema": "oneflow.rectangular-straight-diffuser.route-validation",
        "version": 1,
        "route": "occ_native",
        "geometry_source": "configuration-driven OpenCASCADE ThruSections; no STL intermediary",
        "configuration_file": str(config_path),
        "configuration_id": config["id"],
        "configuration_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest(),
        "geometry_file": str(geo),
        "mesh_file": str(mesh),
        "gmsh_command": command,
        "gmsh_stdout_tail": completed.stdout[-4000:],
        "gmsh_stderr_tail": completed.stderr[-4000:],
        "mesh_summary": summary,
        "validated": True,
    }
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"PASS: straight rectangular diffuser OCC Native mesh validated: {mesh}", flush=True)
    return mesh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--mesh-size", type=float)
    args = parser.parse_args()
    try:
        run_case(args.case_directory, args.gmsh, args.config, args.mesh_size)
    except (OSError, ValueError, RuntimeError, KeyError, TypeError) as error:
        parser.exit(2, f"OCC Native rectangular diffuser failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
