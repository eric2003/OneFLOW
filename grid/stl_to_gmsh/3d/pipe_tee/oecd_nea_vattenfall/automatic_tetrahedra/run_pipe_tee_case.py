#!/usr/bin/env python3
"""Generate the OECD/NEA-Vattenfall T-junction STL and automatic TETRA_4 mesh."""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[6]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
GENERATOR = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/geometry/python/generate_pipe_tee.py"


OPERATING_MODES = {
    "main_left_branch_inlets": "The left main port and vertical branch are inlets; the right main port is the outlet.",
    "main_inlets": "Both ends of the straight main pipe are inlets; the vertical branch is the outlet.",
    "branch_inlet": "The vertical branch is the inlet; both ends of the straight main pipe are outlets.",
}


def configure_operating_mode(geo: Path, operating_mode: str) -> None:
    """Assign the selected inlet/outlet roles to the three stable port identities."""
    if operating_mode not in OPERATING_MODES:
        raise ValueError(f"Unsupported T-junction operating mode: {operating_mode}")
    source = geo.read_text(encoding="utf-8")
    mode_groups = {
        "main_left_branch_inlets": (
            'Physical Surface("main_left_inflow", 2) = {inlet[]};',
            'Physical Surface("branch_inflow", 3) = {branch_inlet[]};',
            'Physical Surface("main_right_outflow", 4) = {outlet[]};',
        ),
        "main_inlets": (
            'Physical Surface("main_left_inflow", 2) = {inlet[]};',
            'Physical Surface("branch_outflow", 3) = {branch_inlet[]};',
            'Physical Surface("main_right_inflow", 4) = {outlet[]};',
        ),
        "branch_inlet": (
            'Physical Surface("main_left_outflow", 2) = {inlet[]};',
            'Physical Surface("branch_inflow", 3) = {branch_inlet[]};',
            'Physical Surface("main_right_outflow", 4) = {outlet[]};',
        ),
    }
    selected_groups = mode_groups[operating_mode]
    if all(source.count(item) == 1 for item in selected_groups):
        # The native C++ geometry generator already assigns stable port names
        # for the selected operating mode. Preserve that contract unchanged.
        return
    stable_mode_markers = (
        'Physical Surface("main_left_inflow", 2)',
        'Physical Surface("main_right_outflow", 4)',
        'Physical Surface("main_right_inflow", 4)',
        'Physical Surface("branch_outflow", 3)',
        'Physical Surface("main_left_outflow", 2)',
    )
    if any(marker in source for marker in stable_mode_markers):
        raise ValueError("The generated T-junction geometry contains an incomplete or mismatched three-port Physical Group set.")

    old_groups = (
        'Physical Surface("main_inflow", 2) = {inlet[]};',
        'Physical Surface("branch_inflow", 3) = {branch_inlet[]};',
        'Physical Surface("outflow", 4) = {outlet[]};',
    )
    if not all(item in source for item in old_groups):
        raise ValueError("The generated T-junction geometry does not contain the expected legacy or mode-specific three-port Physical Groups.")
    for item in old_groups:
        source = source.replace(item, "")
    if operating_mode == "main_left_branch_inlets":
        groups = """Physical Surface("main_left_inflow", 2) = {inlet[]};
Physical Surface("main_right_outflow", 4) = {outlet[]};
Physical Surface("branch_inflow", 3) = {branch_inlet[]};"""
    elif operating_mode == "main_inlets":
        groups = """Physical Surface("main_left_inflow", 2) = {inlet[]};
Physical Surface("main_right_inflow", 4) = {outlet[]};
Physical Surface("branch_outflow", 5) = {branch_inlet[]};"""
    else:
        groups = """Physical Surface("main_left_outflow", 2) = {inlet[]};
Physical Surface("main_right_outflow", 4) = {outlet[]};
Physical Surface("branch_inflow", 3) = {branch_inlet[]};"""
    anchor = 'Physical Surface("wall", 1) = {wall[]};'
    if anchor not in source:
        raise ValueError("The generated T-junction geometry is missing its wall Physical Group.")
    source = source.replace(anchor, anchor + "\n" + groups)
    geo.write_text(source, encoding="ascii")


def build_geometry_contract(geometry: dict) -> dict:
    """Return the analytic union-of-cylinders containment contract."""
    main_inlet = float(geometry["main_pipe"]["inlet_length"])
    main_outlet = float(geometry["main_pipe"]["outlet_length"])
    branch_length = float(geometry["branch_pipe"]["inlet_length"])
    main_diameter = float(geometry["main_pipe"]["inner_diameter"])
    branch_diameter = float(geometry["branch_pipe"]["inner_diameter"])
    # The exported binary STL stores coordinates as IEEE-754 float32. Allow
    # half an ULP at the largest analytic coordinate, but keep the check
    # orders of magnitude tighter than the mesh size.
    stl_coordinate_scale = max(
        abs(main_inlet), abs(main_outlet), abs(branch_length),
        main_diameter, branch_diameter,
    )
    return {
        "main_diameter": main_diameter,
        "branch_diameter": branch_diameter,
        "main_inlet_length": main_inlet,
        "main_outlet_length": main_outlet,
        "branch_inlet_length": branch_length,
        "containment_tolerance_m": stl_coordinate_scale * (2.0 ** -24),
    }


def mesh_occ_volume(geo: Path, msh: Path, gmsh: str, geometry: dict,
                    operating_mode: str = "main_left_branch_inlets") -> dict:
    """Mesh the original OpenCASCADE BooleanUnion directly, never reconstruct it from STL."""
    configure_operating_mode(geo, operating_mode)
    from grid.stl_to_gmsh.converter import inspect_msh4

    gmsh_executable = shutil.which(gmsh) or gmsh
    msh.parent.mkdir(parents=True, exist_ok=True)
    volume_geo = msh.with_suffix(".geo")
    volume_geo.write_text(
        geo.read_text(encoding="utf-8") + "\nMesh.MshFileVersion = 4.1;\n",
        encoding="utf-8",
    )
    subprocess.run(
        [gmsh_executable, str(volume_geo), "-3", "-format", "msh4", "-o", str(msh)],
        cwd=msh.parent, check=True, capture_output=True, text=True,
    )
    summary = inspect_msh4(msh, geometry_contract=build_geometry_contract(geometry))
    if operating_mode == "main_left_branch_inlets":
        expected_groups = {
            (2, "wall"), (2, "main_left_inflow"), (2, "branch_inflow"),
            (2, "main_right_outflow"), (3, "fluid_domain"),
        }
    elif operating_mode == "main_inlets":
        expected_groups = {
            (2, "wall"), (2, "main_left_inflow"), (2, "main_right_inflow"),
            (2, "branch_outflow"), (3, "fluid_domain")
        }
    else:
        expected_groups = {
            (2, "wall"), (2, "main_left_outflow"), (2, "main_right_outflow"),
            (2, "branch_inflow"), (3, "fluid_domain")
        }
    actual_groups = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
    if actual_groups != expected_groups:
        raise RuntimeError(f"Direct OCC T-junction Physical Groups {sorted(actual_groups)} do not match {sorted(expected_groups)}")
    group_counts = {
        (item["dimension"], item["name"]): item.get("element_count", 0)
        for item in summary["physical_groups"]
    }
    empty_groups = sorted(
        f"{dimension}:{name}" for dimension, name in expected_groups
        if group_counts.get((dimension, name), 0) <= 0
    )
    if empty_groups:
        raise RuntimeError(f"Direct OCC T-junction Physical Groups are empty: {empty_groups}")
    if summary["tetrahedron_elements"] <= 0 or summary["triangle_elements"] <= 0:
        raise RuntimeError("Direct OCC T-junction mesh must contain tetrahedra and boundary triangles.")
    if summary["geometry_validation"]["status"] != "PASS":
        raise RuntimeError("Direct OCC T-junction volume geometry validation did not pass.")
    report_path = msh.with_suffix(".geometry-validation.json")
    report = {
        "schema": "oneflow.pipe-tee-occ-volume-validation",
        "version": 1,
        "geometry": "oecd_nea_vattenfall_t_junction",
        "geometry_script": str(volume_geo),
        "mesh_file": str(msh),
        "mesh_sha256": hashlib.sha256(msh.read_bytes()).hexdigest(),
        "geometry_contract": geometry,
        "mesh_summary": summary,
    }
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    summary["validation_report"] = str(report_path)
    return summary


def run_case(case_directory: Path, *, gmsh: str, volume_mesh_size: float = 0.05,
             source_surface_mesh_size: float | None = None,
             operating_mode: str = "main_left_branch_inlets", meshing_route: str = "direct_occ",
             msh_version: str = "4.1") -> Path:
    if meshing_route not in {"direct_occ", "stl"}:
        raise ValueError(f"Unsupported T-junction meshing route: {meshing_route}")
    if msh_version not in {"2.2", "4.1"}:
        raise ValueError("msh_version must be 2.2 or 4.1")
    case_directory = case_directory.expanduser().resolve()
    events_directory = case_directory / "events"
    events_directory.mkdir(parents=True, exist_ok=True)
    input_dir = case_directory / "input"
    results_dir = case_directory / "results"
    input_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    stl = input_dir / "pipe_tee_oecd_nea_vattenfall.stl"
    msh = results_dir / "pipe_tee_oecd_nea_vattenfall.msh"
    effective_source_surface_mesh_size = (
        volume_mesh_size if meshing_route == "direct_occ" or source_surface_mesh_size is None
        else source_surface_mesh_size
    )
    if effective_source_surface_mesh_size <= 0:
        raise ValueError("source_surface_mesh_size must be positive")
    subprocess.run(
        [
            sys.executable, str(GENERATOR), "--output", str(stl),
            "--gmsh", gmsh, "--source-surface-mesh-size", str(effective_source_surface_mesh_size),
            "--operating-mode", operating_mode, "--msh-version", msh_version,
        ],
        cwd=ROOT, check=True,
    )
    benchmark_path = GENERATOR.parents[2] / "automatic_tetrahedra" / "benchmark.json"
    geometry = json.loads(benchmark_path.read_text(encoding="utf-8"))["geometry"]
    if meshing_route == "stl":
        from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh

        report = generate_volume_mesh(
            stl, msh, gmsh, volume_mesh_size, volume_mesh_size,
            region_surface_topology="classify_reparametrize",
            geometry_contract=build_geometry_contract(geometry),
        )
        if report.get("validated") is not True:
            raise RuntimeError(
                "OECD/NEA-Vattenfall OCC-to-STL volume mesh failed analytic "
                f"containment validation; see {msh.with_suffix('.report.json')}"
            )
    else:
        mesh_occ_volume(stl.with_suffix(".geo"), msh, gmsh, geometry, operating_mode)
    return msh


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--gmsh", required=True)
    parser.add_argument("--volume-mesh-size", type=float, default=0.05)
    parser.add_argument("--source-surface-mesh-size", type=float, default=0.03)
    parser.add_argument("--operating-mode", choices=tuple(OPERATING_MODES), default="main_left_branch_inlets")
    parser.add_argument("--meshing-route", choices=("direct_occ", "stl"), default="direct_occ")
    parser.add_argument("--msh-version", choices=("2.2", "4.1"), default="4.1",
                        help="source surface mesh format; default is MSH 4.1; MSH 2.2 is an explicit backup compatibility mode only")
    args = parser.parse_args()
    try:
        mesh = run_case(
            args.case_directory, gmsh=args.gmsh, volume_mesh_size=args.volume_mesh_size,
            source_surface_mesh_size=args.source_surface_mesh_size,
            operating_mode=args.operating_mode, meshing_route=args.meshing_route,
            msh_version=args.msh_version,
        )
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"T-junction Case failed: {error}\n")
    print(f"PASS: generated {mesh}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
