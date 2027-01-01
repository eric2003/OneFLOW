#!/usr/bin/env python3
"""Run the native C++ Crawford Y-junction OCC geometry and Gmsh volume mesh."""
from __future__ import annotations
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "grid/case_catalog.json").is_file())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable

CASE_ROOT = Path(__file__).resolve().parents[3]
BENCHMARK = CASE_ROOT / "automatic_tetrahedra" / "benchmark.json"

def run_case(case_directory: Path, *, gmsh: str = "gmsh", mesh_size_mm: float = 5.08,
             flow_configuration: str = "both", executable: Path | None = None,
             timeout_seconds: float = 60.0) -> list[Path]:
    if flow_configuration not in {"both", "dividing", "combining"}:
        raise ValueError("flow_configuration must be both, dividing, or combining")
    if mesh_size_mm <= 0:
        raise ValueError("mesh_size_mm must be positive")
    if timeout_seconds <= 0:
        raise ValueError("timeout_seconds must be positive")
    workspace = case_directory.expanduser().resolve()
    if workspace == ROOT or ROOT in workspace.parents:
        raise ValueError("generated files must remain outside the source tree")
    cli = (executable or discover_geometry_executable()).expanduser().resolve()
    if not cli.is_file():
        raise FileNotFoundError(f"OneFLOW_Geometry_CLI not found: {cli}")
    gmsh_exe = shutil.which(gmsh) or gmsh
    inputs, results, events = (workspace / name for name in ("input", "results", "events"))
    for directory in (inputs, results, events):
        directory.mkdir(parents=True, exist_ok=True)
    configs = ("dividing", "combining") if flow_configuration == "both" else (flow_configuration,)
    generated = []
    benchmark = json.loads(BENCHMARK.read_text(encoding="utf-8"))
    for config in configs:
        geo = inputs / f"crawford_y_junction_{config}.geo"
        mesh = results / f"crawford_y_junction_{config}.msh"
        report = results / f"crawford_y_junction_{config}.report.json"
        geo_process = subprocess.run(
            [str(cli), "crawford-y-junction-geometry", "--benchmark", str(BENCHMARK),
             "--flow-configuration", config, "--mesh-size-mm", str(mesh_size_mm),
             "--output", str(geo)], cwd=ROOT, check=True, timeout=timeout_seconds,
            capture_output=True, text=True,
        )
        if not geo.is_file() or geo.stat().st_size == 0:
            raise RuntimeError(f"C++ CORE did not produce a non-empty GEO file: {geo}")
        gmsh_process = subprocess.run(
            [gmsh_exe, str(geo), "-3", "-format", "msh4", "-o", str(mesh)],
            cwd=workspace, check=True, timeout=timeout_seconds, capture_output=True, text=True,
        )
        if not mesh.is_file() or mesh.stat().st_size == 0:
            raise RuntimeError(f"Gmsh did not produce a non-empty MSH file: {mesh}")
        summary = inspect_msh4(mesh)
        if not str(summary.get("format", "")).startswith("4.1"):
            raise RuntimeError(f"expected MSH 4.1, got {summary.get('format')!r}")
        roles = {"leg_3": "inflow", "leg_1": "outflow", "leg_2": "outflow"} if config == "dividing" else {
            "leg_1": "inflow", "leg_2": "inflow", "leg_3": "outflow"}
        expected = {(2, "wall"), (3, "fluid_domain")} | {(2, f"{leg}_{role}") for leg, role in roles.items()}
        actual = {(int(x["dimension"]), str(x["name"])) for x in summary.get("physical_groups", [])}
        counts = {(int(x["dimension"]), str(x["name"])): int(x.get("element_count", 0))
                  for x in summary.get("physical_groups", [])}
        empty = sorted(f"{dimension}:{name}" for dimension, name in expected
                       if counts.get((dimension, name), 0) <= 0)
        if actual != expected or empty:
            raise RuntimeError(
                f"{config} Physical Group contract mismatch: groups={actual}, "
                f"expected={expected}, empty={empty}"
            )
        if int(summary.get("triangle_elements", 0)) <= 0:
            raise RuntimeError(f"{config} mesh has no TRI_3 boundary elements")
        if int(summary.get("tetrahedron_elements", 0)) <= 0:
            raise RuntimeError(f"{config} mesh has no TETRA_4 volume elements")
        payload = {"schema": "oneflow.y-junction.route-validation", "version": 1,
                   "route": "occ_native", "implementation": "cpp",
                   "implementation_id": "pipe_y_junction.crawford_2005.occ_native",
                   "flow_configuration": config, "port_boundary_roles": roles,
                   "benchmark_sha256": hashlib.sha256(BENCHMARK.read_bytes()).hexdigest(),
                   "geometry_file": str(geo), "mesh_file": str(mesh), "mesh_summary": summary,
                   "native_executable": str(cli),
                   "geometry_generator": {"stdout_tail": geo_process.stdout[-4000:],
                                          "stderr_tail": geo_process.stderr[-4000:]},
                   "gmsh": {"executable": gmsh_exe, "stdout_tail": gmsh_process.stdout[-4000:],
                            "stderr_tail": gmsh_process.stderr[-4000:]},
                   "validated": True}
        report.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        generated.append(mesh)
    return generated

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", default="gmsh")
    parser.add_argument("--mesh-size-mm", type=float, default=5.08)
    parser.add_argument("--flow-configuration", choices=("both", "dividing", "combining"), default="both")
    parser.add_argument("--executable", type=Path)
    parser.add_argument("--timeout-seconds", type=float, default=60.0)
    args = parser.parse_args()
    try:
        for mesh in run_case(args.case_directory, gmsh=args.gmsh, mesh_size_mm=args.mesh_size_mm,
                             flow_configuration=args.flow_configuration, executable=args.executable,
                             timeout_seconds=args.timeout_seconds):
            print(f"PASS: native C++ Crawford Y-junction mesh: {mesh}", flush=True)
    except (OSError, RuntimeError, ValueError, subprocess.SubprocessError) as error:
        parser.exit(2, f"Crawford C++ route failed: {error}\n")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
