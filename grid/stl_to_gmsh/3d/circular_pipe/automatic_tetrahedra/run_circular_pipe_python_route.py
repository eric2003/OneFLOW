#!/usr/bin/env python3
"""Independent Python implementations of the four straight circular-pipe routes."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[5]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from grid.stl_to_gmsh.surface_mesh_export import export_msh2_surface_regions
from grid.stl_to_gmsh.converter import inspect_msh4
from tools.verification.implementation_events import (
    ImplementationStageEvent,
    prepare_implementation_event_directory,
)

GENERATOR = ROOT / "grid/stl_to_gmsh/3d/circular_pipe/geometry/python/generate_circular_pipe.py"
VOLUME_MESHER = ROOT / "grid/stl_to_gmsh/generate_volume_mesh.py"
CUTTER_MODULE = "grid.stl_import.cut_surface_cli"
GROUPS = {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")}
ROUTES = ("manual_stl", "occ_native", "occ_to_stl", "generic_planar_cut")


def _run(command: list[str], *, cwd: Path = ROOT) -> None:
    print("Running:", subprocess.list2cmdline(command), flush=True)
    subprocess.run(command, cwd=cwd, check=True)


def _event(events: Path, stage: str, route: str, module: str):
    return ImplementationStageEvent(
        events / f"{stage}.events.jsonl",
        stage,
        language="python",
        implementation_id=f"circular_pipe.{route}",
        module=module,
    )


def _generate_python_stl(path: Path, events: Path, route: str,
                         radius: float, length: float, circumferential: int,
                         axial: int) -> None:
    command = [
        sys.executable, str(GENERATOR), "--output", str(path),
        "--radius", str(radius), "--length", str(length),
        "--circumferential-divisions", str(circumferential),
        "--axial-divisions", str(axial),
    ]
    with _event(events, "source_stl_generation", route, "circular_pipe.python_geometry"):
        _run(command)


def _volume_mesh(stl: Path, mesh: Path, gmsh: str, mesh_size: float,
                 events: Path, route: str) -> dict:
    command = [
        sys.executable, str(VOLUME_MESHER),
        "--stl", str(stl), "--output", str(mesh),
        "--gmsh", gmsh, "--mesh-size", str(mesh_size),
        "--boundary-name", "wall", "--volume-name", "fluid_domain",
    ]
    with _event(events, "volume_mesh_generation", route, "grid.stl_to_gmsh.generate_volume_mesh"):
        _run(command)
    summary = inspect_msh4(mesh)
    actual = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
    if actual != GROUPS:
        raise RuntimeError(f"{route}: Physical Groups {sorted(actual)} != {sorted(GROUPS)}")
    counts = {(item["dimension"], item["name"]): item.get("element_count", 0)
              for item in summary["physical_groups"]}
    empty = sorted(f"{dim}:{name}" for dim, name in GROUPS if counts.get((dim, name), 0) <= 0)
    if empty:
        raise RuntimeError(f"{route}: empty Physical Groups: {empty}")
    if summary["tetrahedron_elements"] <= 0:
        raise RuntimeError(f"{route}: no TETRA_4 volume elements")
    return summary


def _occ_geo(radius: float, length: float, mesh_size: float, msh_version: float) -> str:
    eps = max(1.0e-7, length * 1.0e-8, radius * 1.0e-8)
    return "\n".join((
        'SetFactory("OpenCASCADE");',
        f"Mesh.MeshSizeMin = {mesh_size:.17g};",
        f"Mesh.MeshSizeMax = {mesh_size:.17g};",
        f"Mesh.MshFileVersion = {msh_version:.1f};",
        f"Cylinder(1) = {{0, 0, 0, {length:.17g}, 0, 0, {radius:.17g}}};",
        "fluid[] = Volume{:};",
        "boundary[] = Boundary{ Volume{fluid[]}; };",
        f"inlet[] = Surface In BoundingBox{{{-eps:.17g}, {-radius-eps:.17g}, {-radius-eps:.17g}, {eps:.17g}, {radius+eps:.17g}, {radius+eps:.17g}}};",
        f"outlet[] = Surface In BoundingBox{{{length-eps:.17g}, {-radius-eps:.17g}, {-radius-eps:.17g}, {length+eps:.17g}, {radius+eps:.17g}, {radius+eps:.17g}}};",
        "wall[] = boundary[];",
        "wall[] -= inlet[];",
        "wall[] -= outlet[];",
        'Physical Surface("wall", 1) = {wall[]};',
        'Physical Surface("inflow", 2) = {inlet[]};',
        'Physical Surface("outflow", 3) = {outlet[]};',
        'Physical Volume("fluid_domain", 1) = {fluid[]};',
        "",
    ))


def _run_gmsh(gmsh: str, geo: Path, output: Path, dimension: int, fmt: str) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    command = [gmsh, str(geo), f"-{dimension}", "-format", fmt, "-o", str(output)]
    _run(command, cwd=output.parent)
    if not output.is_file() or output.stat().st_size == 0:
        raise RuntimeError(f"Gmsh did not create {output}")


def _generic_cut(source: Path, input_dir: Path, events: Path, route: str,
                 length: float) -> Path:
    cut_dir = input_dir / "generic_planar_cut"
    if cut_dir.exists():
        shutil.rmtree(cut_dir)
    cut_dir.mkdir(parents=True)
    planes_file = input_dir / "generic_planar_cut_planes.json"
    planes = [
        {
            "name": "inlet", "point": [0.0, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0], "keep_positive": True,
            "subregion": "inlet_port", "parent_region": "inflow",
        },
        {
            "name": "outlet", "point": [length, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0], "keep_positive": False,
            "subregion": "outlet_port", "parent_region": "outflow",
        },
    ]
    planes_file.write_text(json.dumps({
        "schema": "oneflow.generic-multi-plane-cut-request",
        "version": 1, "planes": planes, "tolerance": 1.0e-8,
        "generate_caps": True,
    }, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    command = [
        sys.executable, "-B", "-m", CUTTER_MODULE,
        "--input", str(source), "--output-directory", str(cut_dir),
        "--planes-json", str(planes_file),
        "--events-file", str(events / "surface_cut.events.jsonl"),
        "--implementation-id", f"circular_pipe.{route}",
        "--stage-id", "surface_cut",
    ]
    _run(command)
    report = json.loads((cut_dir / "cut_report.json").read_text(encoding="utf-8"))
    if report.get("closed_surface_is_closed") is not True:
        raise RuntimeError("Generic Planar Cut did not produce a closed surface")
    manifest = json.loads((cut_dir / "region_manifest.json").read_text(encoding="utf-8"))
    if set(manifest.get("regions", {})) != {"wall", "inflow", "outflow"}:
        raise RuntimeError("Generic Planar Cut did not preserve wall/inflow/outflow regions")
    return cut_dir / "closed_surface.stl"


def run_case(case_directory: Path, *, route: str, gmsh: str, mesh_size: float = 0.20,
             radius: float = 0.5, length: float = 3.0,
             circumferential_divisions: int = 48, axial_divisions: int = 24) -> Path:
    if route not in ROUTES:
        raise ValueError(f"Unsupported circular-pipe route: {route}")
    if not gmsh:
        raise ValueError("Gmsh executable must be specified")
    values = (mesh_size, radius, length)
    if not all(math.isfinite(value) and value > 0 for value in values):
        raise ValueError("mesh_size, radius and length must be positive and finite")
    if circumferential_divisions < 8 or axial_divisions < 1:
        raise ValueError("Invalid circular or axial division count")

    case_root = case_directory.expanduser().resolve()
    input_dir, results_dir, events = case_root / "input", case_root / "results", case_root / "events"
    for directory in (input_dir, results_dir):
        directory.mkdir(parents=True, exist_ok=True)
    prepare_implementation_event_directory(events)
    for stale in results_dir.glob("circular_pipe*"):
        if stale.is_file():
            stale.unlink()
    mesh = results_dir / "circular_pipe.msh"

    if route == "occ_native":
        geo = input_dir / "circular_pipe_occ_native.geo"
        with _event(events, "source_geometry_generation", route, "circular_pipe.python_occ_description"):
            geo.write_text(_occ_geo(radius, length, mesh_size, 4.1), encoding="ascii")
        with _event(events, "volume_mesh_generation", route, "gmsh.opencascade"):
            _run_gmsh(gmsh, geo, mesh, 3, "msh4")
        summary = inspect_msh4(mesh)
        actual = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
        if actual != GROUPS:
            raise RuntimeError(f"OCC Native Physical Groups {sorted(actual)} != {sorted(GROUPS)}")
        counts = {(item["dimension"], item["name"]): item.get("element_count", 0)
                  for item in summary["physical_groups"]}
        if any(counts.get(group, 0) <= 0 for group in GROUPS) or summary["tetrahedron_elements"] <= 0:
            raise RuntimeError("OCC Native mesh has empty groups or no tetrahedra")
        return mesh

    if route == "occ_to_stl":
        geo = input_dir / "circular_pipe_occ_to_stl.geo"
        surface_msh = input_dir / "circular_pipe_surface.msh"
        stl = input_dir / "circular_pipe_occ.stl"
        with _event(events, "source_geometry_generation", route, "circular_pipe.python_occ_description"):
            geo.write_text(_occ_geo(radius, length, mesh_size, 2.2), encoding="ascii")
        with _event(events, "surface_mesh_generation", route, "gmsh.opencascade.surface"):
            _run_gmsh(gmsh, geo, surface_msh, 2, "msh2")
            export_msh2_surface_regions(
                surface_msh, stl, ("wall", "inflow", "outflow"),
                header_prefix="OneFLOW circular-pipe OCC surface",
            )
        _volume_mesh(stl, mesh, gmsh, mesh_size, events, route)
        return mesh

    if route == "manual_stl":
        stl = input_dir / "circular_pipe.stl"
        _generate_python_stl(stl, events, route, radius, length,
                             circumferential_divisions, axial_divisions)
    else:
        source = input_dir / "circular_pipe_generic_cut_source.stl"
        _generate_python_stl(source, events, route, radius, length,
                             circumferential_divisions, axial_divisions)
        stl = _generic_cut(source, input_dir, events, route, length)
    _volume_mesh(stl, mesh, gmsh, mesh_size, events, route)
    return mesh


def main(route: str) -> int:
    parser = argparse.ArgumentParser(description=f"Python circular-pipe {route} route")
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--mesh-size", type=float, default=0.20)
    parser.add_argument("--radius", type=float, default=0.5)
    parser.add_argument("--length", type=float, default=3.0)
    parser.add_argument("--circumferential-divisions", type=int, default=48)
    parser.add_argument("--axial-divisions", type=int, default=24)
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory, route=route, gmsh=args.gmsh,
            mesh_size=args.mesh_size, radius=args.radius, length=args.length,
            circumferential_divisions=args.circumferential_divisions,
            axial_divisions=args.axial_divisions,
        )
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"circular_pipe {route} failed: {error}\n")
    print(f"PASS: Python {route} circular-pipe route generated {mesh}")
    return 0
